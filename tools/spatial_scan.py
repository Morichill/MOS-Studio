"""Spatial memory sensitivity, fixed B=700 nJ. CPU reference vs OpenCL.
The shifted arrival times use the same calibration at nominal +20 ps.
"""
from array import array
import argparse
import csv
import math
from pathlib import Path
import time
from wang_scan import BARE, SEED, MIX, DELAYS, ROOT, gpu, classify_thresholds

SHIFTS = tuple(i/100 for i in range(-100,101))
SOURCE=b"""
#pragma OPENCL EXTENSION cl_khr_fp64 : enable
__kernel void scan(__global const double *weights, __global const double *axis,
                   __global uchar *out,int ignored,int ns,int nb,int nm){
  int index=get_global_id(0), k=index;
  int bare_idx=k%nb; k/=nb;
  int seed_idx=k%ns; k/=ns;
  double mix=axis[nb+ns+k%nm]; k/=nm;
  double bare=axis[bare_idx], seed=axis[nb+seed_idx];
  double gain=(bare/seed-weights[0])/weights[1];
  uint mask=0;
  for(int j=0;j<11;j++){
    int i=2+2*(11*k+j);
    double f=weights[i],m=weights[i+1];
    double a=700.0*(1.0-f)/bare,b=700.0*(f+gain*m)/bare;
    if(fmax(a+mix*b,b+mix*a)<1.0)mask|=(1u<<j);
  }
  out[index]=(uchar)((mask==24u)+2*(mask==224u));
}
"""


def integrate(suffix,times):
    with (ROOT/'data'/('overlap33-joint'+suffix+'.csv')).open() as f:
        cells=list(csv.DictReader(f))
    ratio=float(cells[0].get('relative',1))
    weighted=[(float(v['weight']),float(v['density_cm3'])*1.7e-21) for v in cells]
    assert abs(sum(w for w,_ in weighted)-1)<1e-10
    sigma=math.hypot(10,.2)/math.sqrt(8*math.log(2))
    # Uniform quadrature in age. Cache all material contributions independently
    # of the trigger shift. Each 0.01 ps offset moves the Gaussian by one bin.
    h=.01
    ages=(max(0,(i+.5)*h-.4) for i in range(6000))
    weights=[ratio*sum(w/(1+rate*age) for w,rate in weighted) for age in ages]
    bell=[math.exp(-.5*((i+.5)*h/sigma)**2)*h/(sigma*math.sqrt(2*math.pi))
          for i in range(-2100,7200)]
    for t in times:
        k=2100-round(t/h)
        f=.5*math.erfc(-t/(sigma*math.sqrt(2)))
        yield f,sum(a*b for a,b in zip(weights,bell[k:k+len(weights)]))


def parameters():
    anchor=next(integrate('',[20]))
    lookup=dict(zip(range(-1100,1101),integrate('-700',(i/100 for i in range(-1100,1101)))))
    values=array('d',anchor)
    for shift in SHIFTS:
        for t in DELAYS:
            values.extend(lookup[round((t+shift)*100)])
    return values


def reference(values):
    # One interval test per threshold pair, instead of evaluating all 21
    # mixing coefficients for each of the 11 delays.
    stride=len(BARE)*len(SEED)
    out=bytearray(len(SHIFTS)*len(MIX)*stride)
    for s in range(len(SHIFTS)):
        i=s*len(MIX)*stride
        pairs=[(values[k],values[k+1]) for k in range(2+22*s,24+22*s,2)]
        for seed in SEED:
            for bare in BARE:
                gain=(bare/seed-values[0])/values[1]
                thresholds=[]
                for f,m in pairs:
                    a,b=1-f,f+gain*m
                    large,small=(a,b) if a>=b else (b,a)
                    thresholds.append((bare/700-large)/small)
                for code,(lo,hi) in enumerate(classify_thresholds(MIX,thresholds),1):
                    if hi>lo:
                        out[i+lo*stride:i+hi*stride:stride]=bytes([code])*(hi-lo)
                i+=1
    return out


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--backend',choices=['cpu','gpu','verify'],default='cpu')
    parser.add_argument('--out',type=Path,default=ROOT/'data'/'memory33-range.csv')
    args=parser.parse_args()
    values=parameters()
    step=len(BARE)*len(SEED)
    n=step*len(MIX)*len(SHIFTS)
    if args.backend!='cpu':
        start=time.perf_counter()
        name,got=gpu(SOURCE,(values,array('d',(*BARE,*SEED,*MIX)),n))
        print(name,n,round(time.perf_counter()-start,3),'s')
    if args.backend!='gpu':
        start=time.perf_counter()
        expected=reference(values)
        print('CPU',n,round(time.perf_counter()-start,3),'s')
        if args.backend=='verify' and expected!=got:
            raise RuntimeError('Disagreement between host and device')
        got=expected
    with args.out.open('w',newline='',encoding='ascii') as out:
        writer=csv.writer(out,lineterminator='\n')
        writer.writerow(['shift_ps','mix','cases','crosses','text'])
        i=0
        for shift in SHIFTS:
            for mix in MIX:
                row=got[i:i+step]
                writer.writerow([shift,mix,step,row.count(1),row.count(2)])
                i+=step
    print('Counts',n,got.count(1),got.count(2))


if __name__=='__main__':
    main()
