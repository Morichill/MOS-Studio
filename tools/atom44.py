"""Neutral Si vacancy-oxygen clusters. Lengths in Angstrom unless specified.
Geometry from Pesola et al., PRB 60, 11449, Table VII. Finite, H-terminated
diamond fragment; no structural optimisation is implicit in this model.
"""
from pathlib import Path
from itertools import product
import argparse
import csv
import time

import numpy as np
from pyscf import gto, dft
from pyscf.dft import gen_grid
from pyscf.data.nist import BOHR, HARTREE2EV

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'data'
SYSTEMS = ('Si', 'VO', 'VO2', 'Oi')
SHELL = np.array([s for s in product([-1, 1], repeat=3) if np.prod(s)==1])
ACELL = 5.43
BOND_H = 1.48
MID = np.ones(3)*(ACELL/8)

def geometry(kind, large=False):
    """Build the complete ideal cluster before adding a defect.
    The second (and optional third) shells and all H caps remain fixed.
    """
    assert kind in SYSTEMS
    sites = {(0,0,0): 1}
    for cutoff in ([3,8,11,12] if large else [3,8]):
        for a,sign in list(sites.items()):
            for step in sign*SHELL:
                v = a+step
                if v @ v <= cutoff:
                    sites[tuple(v)] = -sign
    atoms = []
    for a,sign in sites.items():
        v = np.array(a) * (ACELL/4)
        if not any(a) and kind in ('VO','VO2'):
            continue
        if kind=='Oi' and a in ((0,0,0),(1,1,1)):
            halfspan=1.63*np.sin(np.deg2rad(153/2))
            v=MID+(2*a[0]-1)*halfspan/np.sqrt(3)
        if sum(x*x for x in a)==3 and kind in ('VO','VO2'):
            # Oxygen lies along [001], two neighbours in (110) planes.
            if a[2] == 1 or kind=='VO2':
                bond,angle,offset = (1.69,148,1.01) if kind=='VO' else (1.70,155,1.22)
                half = np.deg2rad(angle/2)
                v[:2] = np.sign(v[:2]) * bond*np.sin(half)/np.sqrt(2)
                v[2] = a[2]*(offset+bond*np.cos(half))
            else:
                # The opposite Si pair in VO is 3.16 A apart.
                # Preserve the ideal axial coordinate (not tabulated).
                v[:2] = np.sign(v[:2])*3.16/(2*np.sqrt(2))
        atoms.append(('Si',v))
        for step in sign*SHELL:
            if tuple(a+step) not in sites:
                atoms.append(('H',v + step*BOND_H/np.sqrt(3)))
    if kind=='VO':
        atoms.append(('O',[0.,0.,1.01]))
    if kind=='VO2':
        atoms.extend([('O',[0.,0.,1.22]),('O',[0.,0.,-1.22])])
    if kind=='Oi':
        bend=1.63*np.cos(np.deg2rad(153/2))
        atoms.append(('O',MID+np.array([1.,1.,-2.])*bend/np.sqrt(6)))
    return atoms

def molecule(kind, basis, large=False):
    return gto.M(atom=geometry(kind,large), basis=basis, pseudo='gth-pade',
                 unit='Angstrom', spin=0, charge=0, verbose=0, max_memory=1100)

def scf(mol,level,dm0=None):
    mf=dft.RKS(mol,xc='LDA,PW').density_fit(auxbasis='def2-universal-jfit')
    mf.grids.level=level
    mf.max_cycle=100
    mf.conv_tol=1e-8
    mf.conv_tol_grad=2e-5
    mf.chkfile=None
    mf.verbose=4
    mf.kernel(dm0=dm0)
    if not mf.converged:
        raise RuntimeError("Unconverged electronic state")
    return mf

def calculate(name,work,only=None):
    basis,level,large=CASES[name]
    for kind in SYSTEMS:
        if only and kind!=only:
            continue
        start=time.perf_counter()
        mol=molecule(kind,basis,large)
        print(name,kind,mol.nelectron,mol.nao_nr(),flush=True)
        dm0=None
        if name=='fine':
            dm0=np.load(work/f'base-{kind}.npz')['dm']
        if name=='double':
            from pyscf.scf.addons import project_dm_nr2nr
            small=molecule(kind,CASES['base'][0],large)
            dm0=project_dm_nr2nr(small,np.load(work/f'base-{kind}.npz')['dm'],mol)
        mf=scf(mol,level,dm0)
        dm=mf.make_rdm1()
        occ=mol.nelectron//2
        S=mf.get_ovlp()
        err=mf.get_grad(mf.mo_coeff,mf.mo_occ)
        np.savez(work/f'{name}-{kind}.npz',dm=dm,energy=mf.e_tot,trace=np.trace(dm@S),
                 gap=(mf.mo_energy[occ]-mf.mo_energy[occ-1])*HARTREE2EV,
                 grad=np.linalg.norm(err),ncycle=mf.cycles)
        print('elapsed s',time.perf_counter()-start,flush=True)

CASES={'base':('gth-szv',1,False),'fine':('gth-szv',2,False),
       'double':('gth-dzv',1,False),'large':('gth-szv',1,True)}

def ionic(r,R,params):
    """Analytic monopole of an off-centre local GTH pseudopotential.
    All coordinates, electron densities and energies in atomic units.
    """
    from scipy.special import erf
    z=sum(params[0])
    a=params[1]
    c=params[3]
    if len(c)>2:
        raise ValueError("Only C1 and C2 are supported for this element.")
    c1,c2=(list(c)+[0.,0.])[:2]
    def primitive(t):
        x=.5*(t/a)**2
        return -z*t*erf(t/(np.sqrt(2)*a))-np.exp(-x)*(
            z*a*np.sqrt(2/np.pi)+a*a*(c1+2*c2*(1+x)))
    def central(s):
        x=.5*(s/a)**2
        return -z*erf(np.sqrt(x))/s+np.exp(-x)*(c1+2*c2*x)
    if R==0:
        v0=-z*np.sqrt(2/np.pi)/a+c1
        return np.r_[v0,central(r[1:])]
    t=r[1:]
    return np.r_[central(R),(primitive(t+R)-primitive(abs(t-R)))/(2*t*R)]

def angular(points,kind,full=False):
    """Lebedev rule. Fold only by exact symmetries of this cluster.
    Identity, C2 about z, two diagonal mirror planes and, except for VO,
    S4. Rounded coordinates identify duplicates, retaining exact originals.
    """
    grid=gen_grid.MakeAngularGrid(points)
    if full:
        return grid
    x,y,z=grid[:,:3].T.copy()
    if kind not in ('VO','Oi'):
        mask=z<0
        x[mask],y[mask],z[mask]=-y[mask],x[mask],-z[mask]
    if kind!='Oi':
        mask=x+y<0
        x[mask],y[mask]=-x[mask],-y[mask]
    coords=np.stack((np.maximum(x,y),np.minimum(x,y),z),axis=1)
    _,idx,labels=np.unique(coords.round(12),axis=0,return_index=True,return_inverse=True)
    return np.column_stack((coords[idx],np.bincount(labels,weights=grid[:,3])))

def integrate(mol,dm,kind,r,points,full=False):
    from scipy.integrate import cumulative_simpson
    w=angular(points,kind,full)
    origin=MID/BOHR if kind=='Oi' else np.zeros(3)
    size=max(1,18000//len(w))
    avg,xc=np.zeros_like(r),np.zeros_like(r)
    for i in range(0,len(r),size):
        radii=r[i:i+size]
        xyz=radii[:,None,None]*w[None,:,:3]+origin
        ao=mol.eval_gto('GTOval_sph', xyz.reshape(-1,3))
        rho=np.maximum(0,np.einsum('ij,ij->i',ao@dm,ao))
        v=dft.libxc.eval_xc('LDA,PW',rho,spin=0,deriv=1)[1][0]
        avg[i:i+size]=rho.reshape(-1,len(w))@w[:,3]
        xc[i:i+size]=v.reshape(-1,len(w))@w[:,3]
    def integ(f):
        return 4*np.pi*cumulative_simpson(f*avg,x=r,initial=0)
    enclosed,outer=integ(r*r),integ(r)
    hartree=outer[-1]-outer
    hartree[1:]+=enclosed[1:]/r[1:]
    ion=sum(ionic(r,np.linalg.norm(pos-origin),mol._pseudo[mol.atom_symbol(i)])
            for i,pos in enumerate(mol.atom_coords()))
    return np.column_stack((ion,hartree,xc)),enclosed[-1]

def write(name,rows):
    with (DATA/f'atom{name}44.csv').open('w',newline='',encoding='utf-8') as f:
        csv.writer(f).writerow(rows[0].keys())
        out=csv.DictWriter(f,fieldnames=rows[0].keys(),quoting=csv.QUOTE_NONNUMERIC)
        out.writerows(rows)

def sites():
    rows=[]
    for large in (False,True):
        for system in SYSTEMS:
            for idx,(symbol,xyz) in enumerate(geometry(system,large)):
                rows.append(dict(cluster=29 if large else 17,system=system,index=idx,
                                 atom=symbol,x_A=xyz[0],y_A=xyz[1],z_A=xyz[2]))
    write('Sites',rows)

def sample(name,work,points,full=False,spacing=.001,wait_s=0):
    """Monopoles of a completed or concurrently running group of SCF jobs."""
    import zipfile
    r_nm=spacing*np.arange(round(1.2/spacing)+1)
    r=r_nm*10/BOHR
    diagnostics={}
    allpots={}
    basis,level,large=CASES[name]
    deadline=time.monotonic()+wait_s
    for kind in ('Si','SiBond','VO','VO2','Oi'):
        system='Si' if kind=='SiBond' else kind
        checkpoint=work/f'{name}-{system}.npz'
        if wait_s:
            while not (checkpoint.is_file() and zipfile.is_zipfile(checkpoint)):
                if time.monotonic()>deadline:
                    raise TimeoutError(checkpoint)
                time.sleep(2)
        start=time.perf_counter()
        mol=molecule(system,basis,large)
        data=np.load(checkpoint)
        vals,charge=integrate(mol,data['dm'],'Oi' if kind=='SiBond' else kind,r,points,full)
        if not np.isfinite(vals).all():
            raise RuntimeError("Potential contains invalid numbers")
        allpots[kind]=HARTREE2EV*vals
        d=dict(case=name,system=kind,basis=basis,level=level,atoms=mol.natm,
            nao=mol.nao,points=points,full=int(full),dr_nm=spacing,electrons=mol.nelectron,
            radialElectrons=charge,error_e=charge-mol.nelectron)
        for key in ('energy','trace','gap','grad','ncycle'):
            d[key]=data[key].item()
        diagnostics[kind]=d
        data.close()
        print(d,'seconds',time.perf_counter()-start,flush=True)
    vo,vo2=(allpots[k]-allpots['Si'] for k in ('VO','VO2'))
    oi=allpots['Oi']-allpots['SiBond']
    output=[]
    for i in np.flatnonzero((r_nm>0)&(r_nm<=.6000001)):
        row=dict(r_nm=round(r_nm[i],6),VO_eV=vo[i].sum(),VO2_eV=vo2[i].sum(),Oi_eV=oi[i].sum())
        for k,v in [('VO',vo),('VO2',vo2),('Oi',oi)]:
            row.update({k+key:val for key,val in zip(('Ion_eV','H_eV','XC_eV'),v[i])})
        output.append(row)
    return output,[diagnostics[k] for k in (*SYSTEMS,'SiBond')]

if __name__=='__main__':
    cmd=argparse.ArgumentParser()
    cmd.add_argument('case',choices=(*CASES,'sites'))
    cmd.add_argument('--sample',type=int)
    cmd.add_argument('--only',choices=SYSTEMS)
    cmd.add_argument('--full',action='store_true')
    cmd.add_argument('--name',default='Potential',choices=['Potential','Angular','Full','Fine','Large','Double','Coarse','Dense'])
    cmd.add_argument('--dr',type=float,default=.001)
    cmd.add_argument('--wait',type=int,default=0,help='seconds to wait for SCF checkpoints')
    cmd.add_argument('--work',type=Path,default=ROOT/'.build/atom44')
    args=cmd.parse_args()
    args.work.mkdir(exist_ok=True,parents=True)
    if args.case=='sites':
        sites()
    elif args.sample:
        if args.sample<6 or args.sample>5810 or not 1e-4<=args.dr<=.01:
            cmd.error("radial/angle quadrature outside supported range")
        if args.case!='base' and args.name=='Potential':
            cmd.error("provide a separate output name using --name")
        if args.case=='base' and args.sample!=5810 and args.name=='Potential':
            cmd.error("use --name Angular for the alternate quadrature")
        rows,check=sample(args.case,args.work,args.sample,args.full,args.dr,args.wait)
        write(args.name,rows)
        write(args.name+'Check',check)
    else:
        calculate(args.case,args.work,args.only)
