"""Vertical electron attachment to a frozen neutral VO cluster.
Use the same H-terminated geometry as in atom44.py. The added electron is
unscreened outside the finite cluster. No dielectric embedding is implied.
"""
import argparse
import numpy as np
from scipy.integrate import cumulative_simpson
from pyscf import dft, gto
from atom44 import ROOT, BOHR, HARTREE2EV, geometry, molecule, write, angular

def attach(work):
    ref=np.load(work/'base-VO.npz')
    host=molecule('VO','gth-szv')
    neutral=dft.RKS(host,xc='LDA,PW').density_fit(auxbasis='def2-universal-jfit')
    neutral.grids.level=1
    neutral.chkfile=None
    neutral.conv_tol=1e-8
    neutral.max_memory=1100
    neutral.kernel(dm0=ref['dm'])
    if not neutral.converged or abs(neutral.e_tot-ref['energy'])>1e-7:
        raise RuntimeError('VO neutral restart mismatch')
    mol=gto.M(atom=geometry('VO'), basis='gth-szv', pseudo='gth-pade',
              unit='Angstrom', spin=1, charge=-1, verbose=0, max_memory=1100)
    mf=dft.UKS(mol,xc='LDA,PW').density_fit(auxbasis='def2-universal-jfit')
    mf.chkfile=None
    mf.max_cycle=80
    mf.conv_tol=1e-8
    mf.conv_tol_grad=2e-5
    mf.grids.level=1
    mf.verbose=4
    h=neutral.make_rdm1()/2
    lumo=neutral.mo_coeff[:,host.nelectron//2]
    mf.kernel(dm0=np.array([h+np.outer(lumo,lumo),h]))
    if not mf.converged:
        raise RuntimeError('SCF did not converge for VO-')
    dm=mf.make_rdm1()
    S=mf.get_ovlp()
    grad=np.linalg.norm(mf.get_grad(mf.mo_coeff,mf.mo_occ))
    np.savez(work/'VOminus.npz',dm=dm,neutral=neutral.make_rdm1(),E0=neutral.e_tot,
             Eminus=mf.e_tot,vertical_eV=HARTREE2EV*(neutral.e_tot-mf.e_tot),
             spin2=mf.spin_square()[0],Nalpha=np.trace(dm[0]@S),Nbeta=np.trace(dm[1]@S),
             cycles=mf.cycles,grad=grad)
    print('Delta SCF',HARTREE2EV*(neutral.e_tot-mf.e_tot),mf.spin_square(),flush=True)

def radial(work,angles=5810):
    data=np.load(work/'VOminus.npz')
    mol=molecule('VO','gth-szv')
    r_nm=.001*np.arange(1201)
    r=r_nm*10/BOHR
    w=angular(angles,'VO',True)
    avg=np.zeros((len(r),4))
    for i in range(0,len(r),8):
        xyz=r[i:i+8,None,None]*w[None,:,:3]
        ao=mol.eval_gto('GTOval_sph',xyz.reshape(-1,3))
        def rho(dm):
            return np.maximum(0,np.einsum('ij,ij->i',ao@dm,ao))
        a,b=[rho(m) for m in data['dm']]
        n=rho(data['neutral'])
        xc0=dft.libxc.eval_xc('LDA,PW',n,spin=0,deriv=1)[1][0]
        xc1=dft.libxc.eval_xc('LDA,PW',np.array([a,b]),spin=1,deriv=1)[1][0]
        for j,t in enumerate([a+b-n,a-b,xc1[:,0]-xc0,xc1[:,1]-xc0]):
            avg[i:i+8,j]=t.reshape(-1,len(w))@w[:,3]
    def integ(f):
        return 4*np.pi*cumulative_simpson(f,x=r,initial=0)
    delta=integ(r*r*avg[:,0])
    spin=integ(r*r*avg[:,1])
    out=integ(r*avg[:,0])
    h=out[-1]-out
    h[1:]+=delta[1:]/r[1:]
    up,down=(HARTREE2EV*(h+avg[:,j]) for j in (2,3))
    if max(abs(delta[-1]-1),abs(spin[-1]-1))>.005:
        raise RuntimeError('Angular integration of VO- failed')
    rows=[dict(r_nm=round(x,3),excess=delta[j],spin=spin[j],
               hartree_eV=HARTREE2EV*h[j],up_eV=up[j],down_eV=down[j],
               pointTail_eV=HARTREE2EV/r[j]) for j,x in enumerate(r_nm) if j]
    name='Charge' if angles==5810 else 'ChargeAngular'
    write(name,rows)
    summary={k:data[k].item() for k in ('E0','Eminus','vertical_eV','spin2','Nalpha','Nbeta','cycles','grad')}
    write(name+'Check',[dict(**summary,angles=angles,excess=delta[-1],spin=spin[-1])])

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--work',type=type(ROOT),default=ROOT/'.build/atom44')
    p.add_argument('--sample-only',action='store_true')
    p.add_argument('--angles',type=int,choices=(2030,5810),default=5810)
    args=p.parse_args()
    if not args.sample_only:
        attach(args.work)
    radial(args.work,args.angles)
