"""Project the GTH nonlocal pseudopotential into the vacancy-centred s wave.
Free-wave transform at q=0 and zero-energy scattering are independent checks.
Coordinates and quadrature for this module in nm, energies in eV.
"""
from functools import lru_cache
from collections import Counter
import math
import csv
import numpy as np
from scipy.special import eval_legendre, roots_legendre
from scipy.linalg import solve_banded
from scipy.integrate import simpson
from atom44 import BOHR, HARTREE2EV, MID, DATA, geometry, molecule, write

A0=BOHR/10
KINETIC=0.0380998212
MASSES={'electron':0.3209723031326951,'heavy':.49,'light':.16}
SPECIES=('VO','VO2','Oi')

@lru_cache(None)
def pp():
    return molecule('VO','gth-szv')._pseudo

def shells(species):
    # Subtract unchanged atoms before projecting. For l>0 the sum over
    # m is rotationally invariant, so only the atomic radius remains.
    def radial_positions(kind):
        origin=MID if species=='Oi' else np.zeros(3)
        return Counter((sym,round(np.linalg.norm(pos-origin)/10,12))
                       for sym,pos in geometry(kind))
    changes=radial_positions(species)
    changes.subtract(radial_positions('Si'))
    return [(sym,r,count) for (sym,r),count in sorted(changes.items()) if count]

def projector(r,R,l,a,i,q):
    # Hartwigsen-Goedecker-Hutter, PRB 58, 3641 (1998), Eq. 3.
    # i counts from zero here. f(r)=r <Y00|p_li Y_l0>, axis through atom.
    n=l+2*i
    norm=math.sqrt(2/math.gamma(n+1.5))/a**1.5
    if not R:
        if l:
            return np.zeros_like(r)
        return r*norm*(r/a)**n*np.exp(-.5*(r/a)**2)
    mu,w=roots_legendre(q)
    d=np.sqrt((r[:,None]-R)**2+2*r[:,None]*R*(1-mu))
    costheta=(r[:,None]*mu-R)/d
    u=norm*(d/a)**n*np.exp(-.5*(d/a)**2)*eval_legendre(l,costheta)
    return r*(math.sqrt(2*l+1)/2)*(u@w)

def separable(r,key,q=96):
    # U = F diag(L) F^t. F has units nm^(-1/2), L eV.
    columns=[]
    strengths=[]
    for atom,R,count in shells(key):
        for l,(a,m,h) in enumerate(pp()[atom][5:]):
            if not m or (not R and l):
                continue
            p=np.column_stack([projector(r,R,l,a*A0,i,q) for i in range(m)])
            eig,v=np.linalg.eigh(np.array(h)*HARTREE2EV*count)
            columns.append(p@v)
            strengths.extend(eig)
    return np.column_stack(columns),np.array(strengths)

def zero_moment(key):
    # Plane wave limit of the bare nonlocal GTH operator. Only s-projectors
    # enter the integral over all space. Shifting atomic positions cancels.
    value=0.
    for atom,R,count in shells(key):
        if not pp()[atom][5:]:
            continue
        a,m,h=pp()[atom][5]
        integrals=np.array([(a*A0)**1.5*2**(i+1)*math.gamma(i+1.5)/
                            math.sqrt(math.gamma(2*i+1.5)) for i in range(m)])
        value+=count*4*math.pi*HARTREE2EV*(integrals@h@integrals)
    return value

def alignment(data,key,r,cut,taper):
    x=data['r_nm']
    v=data[key+'_eV']
    mask=(x>=cut-1e-10)&(x<=cut+.04+1e-10)
    offset=np.average(v[mask],weights=x[mask]**2)
    window=.5*(1-np.cos(math.pi*np.clip((cut-r)/taper,0,1)))
    return (np.interp(r,x,v)-offset)*window,window

def scatter(r,v,F,L,mass,sign,k=0.):
    """FEM with diagonal mass matrix on [0,R], u(0)=0 and u'(R)=1.
    The reduced solution u=r-a outside the source sphere gives a=R-u(R).
    Apply Woodbury to the separable part, retaining the zero Dirichlet node
    only implicitly. The free RHS is C*u'(R), not a fitted potential."""
    n=len(r)
    step=r[0]
    C=KINETIC/mass
    w=np.full(n,step)
    w[-1]*=.5
    band=np.zeros((3,n))
    band[0,1:]=band[2,:-1]=-C/step
    band[1,:]=2*C/step+w*(sign*v-C*k*k)
    band[1,-1]-=C/step
    source=np.zeros(n)
    source[-1]=C
    B=w[:,None]*F
    columns=solve_banded((1,1),band,np.column_stack([source,B]))
    bare,X=columns[:,0],columns[:,1:]
    small=np.diag(sign/L)+B.T@X
    u=bare-X@np.linalg.solve(small,B.T@bare)
    residual=band[1]*u+sign*(B@(L*(B.T@u)))-source
    residual[1:]+=band[2,:-1]*u[:-1]
    residual[:-1]+=band[0,1:]*u[1:]
    if np.max(abs(residual))>1.e-7:
        raise ArithmeticError('Radial residual failed')
    if k:
        # k*u(R)/u'(R)=tan(kR+delta_0). The modulo pi convention
        # leaves all phase-difference cross sections unchanged.
        return (np.arctan(k*bare[-1])-k*r[-1],
                np.arctan(k*u[-1])-k*r[-1],np.max(abs(residual)))
    return r[-1]-bare[-1],r[-1]-u[-1],np.max(abs(residual))

def read(name):
    return np.genfromtxt(DATA/f'atom{name}44.csv',names=True,delimiter=',')

def measure(table,cut,step,q):
    data=read(table)
    r=np.linspace(0,cut,round(cut/step)+1)[1:]
    for key in SPECIES:
        v,window=alignment(data,key,r,cut,.065)
        F,L=separable(r,key,q)
        F*=np.sqrt(window[:,None])
        for band,mass in MASSES.items():
            local,total,res= scatter(r,v,F,L,mass,1 if band=='electron' else -1)
            yield dict(table=table,cut_nm=cut,step_nm=step,gauss=q,system=key,band=band,
                mass=mass,rank=len(L),local_nm=local,total_nm=total,
                local_nm2=4*math.pi*local**2,total_nm2=4*math.pi*total**2,residual=res)

def moments():
    r=np.linspace(0,.600,601)
    for key in SPECIES:
        F,L=separable(r,key)
        m=simpson(F*r[:,None],x=r,axis=0)
        num=4*math.pi*(m*L)@m
        exact=zero_moment(key)
        if abs(num-exact)>1e-9:
            raise ArithmeticError((key,num,exact))
        yield dict(system=key,numeric_eV_nm3=num,analytic_eV_nm3=exact,
                   diff_eV_nm3=abs(num-exact))

def phases(table,cut=.38,step=.00025,q=96):
    profile=read(table)
    r=np.linspace(0,cut,round(cut/step)+1)[1:]
    with (DATA/'centreDevice42.csv').open() as f:
        grid=list(csv.DictReader(f))
    rows=[]
    for row in grid:
        idx=int(row['band'])
        label={0:'electron',6:'heavy',7:'light'}[idx]
        E=float(row['energy_kT'])*.025851999786435535
        gamma=E*(1+.5*E) if not idx else E
        k=math.sqrt(MASSES[label]*gamma/KINETIC)
        rows.append(dict(band=idx,j=int(row['j']),k_nm=k,vo=0.,vo2=0.,oi=0.,
                         voLocal=0.,vo2Local=0.,oiLocal=0.,residual=0.))
    for name in SPECIES:
        F,L=separable(r,name,q)
        v,window=alignment(profile,name,r,cut,.065)
        F*=np.sqrt(window[:,None])
        for row in rows:
            idx=row['band']
            label={0:'electron',6:'heavy',7:'light'}[idx]
            loc,total,res=scatter(r,v,F,L,MASSES[label],1 if idx==0 else -1,row['k_nm'])
            row[name.lower()]=total
            row[name.lower()+'Local']=loc
            row['residual']=max(row['residual'],res)
        print(table,step,name,'done',flush=True)
    return rows

def main():
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('--phase',choices=['Potential','Double','Fine','Large'])
    p.add_argument('--step',type=float,default=.00025)
    p.add_argument('--suffix',default='',choices=['Half'])
    args=p.parse_args()
    if args.phase:
        if not .00005<=args.step<=.005:
            p.error("radial step outside supported range")
        suffix=args.suffix or ('' if args.phase=='Potential' else args.phase)
        write('Phase'+suffix,phases(args.phase,step=args.step))
        return
    write('Moments',list(moments()))
    rows=[]
    for cut in (.32,.38,.45,.52):
        rows.extend(measure('Potential',cut,.00025,96))
    for step,q in [(.001,96),(.0005,96),(.000125,96),(.00025,48)]:
        rows.extend(measure('Potential',.38,step,q))
    for name in ['Angular','Fine','Double','Large','Coarse','Dense']:
        if (DATA/f'atom{name}44.csv').exists():
            rows.extend(measure(name,.38,.00025,96))
    write('Nonlocal',rows)

if __name__=='__main__':
    main()
