"use strict";
// Replay checks on the shipped electronic structure data. Does not require
// Python or a quantum chemistry installation on the desktop or CI runner.
const {test}=require("node:test");
const assert=require("node:assert/strict");
const read=require("../tools/study-table.cjs");
const R=require("../src/radial44.js"),V=require("../src/valleys.js");
const kBT=require("../src/physics.js").kB*300/require("../src/physics.js").q;
const species=["VO","VO2","Oi"];
const tables=["Potential","Angular","Double","Fine","Large","Coarse","Dense"];
function near(a,b,abs){assert.ok(Math.abs(a-b)<=abs,a+" vs "+b+" ± "+abs)}
function check(name){return read("atom"+name+"Check44",5)}
test("atom44: H terminated cluster stoichiometry, bridge angles and pair distances",()=>{
  const atoms=read("atomSites44"),vec=(a,b)=>["x_A","y_A","z_A"].map(k=>a[k]-b[k]);
  const distance=(a,b)=>Math.hypot(...vec(a,b));
  for(const size of [17,29])for(const kind of ["Si","VO","VO2","Oi"]){
    const each=s=>atoms.filter(r=>r.cluster===size&&r.system===kind&&r.atom===s);
    const si=each("Si"),oxygen=each("O");
    assert.equal(si.length,size-(kind.startsWith("V")?1:0));
    assert.equal(oxygen.length,kind==="Si"?0:kind==="VO2"?2:1);
    assert.equal(each("H").length,36);
    for(const h of each("H"))near(Math.min(...si.map(s=>distance(s,h))),1.48,1e-10);
    for(const o of oxygen){
      const [a,b]=si.toSorted((a,b)=>distance(a,o)-distance(b,o));
      const [bond,angle]={VO:[1.69,148],VO2:[1.70,155],Oi:[1.63,153]}[kind];
      near(distance(a,o),bond,1e-10);
      near(distance(b,o),bond,1e-10);
      near(360/Math.PI*Math.asin(distance(a,b)/(2*bond)),angle,1e-9);
    }
    if(kind==="VO2")near(distance(...oxygen),2.44,1e-10);
  }
});
test("atom44: SCF convergence, valence population and differential Gauss law",()=>{
  for(const name of tables){
    const c=check(name);
    assert.deepEqual(c.map(t=>t.system),["Si","VO","VO2","Oi","SiBond"]);
    for(const t of c){
      assert.ok(t.ncycle>0&&t.ncycle<100&&t.grad<1e-4);
      assert.ok(t.energy<0&&t.gap>0);
      near(t.electrons,t.trace,1e-9);
      near(t.electrons+t.error_e,t.radialElectrons,1e-10);
    }
    const [si,a,b,o,sib]=c;
    near(si.energy,sib.energy,1e-11);
    near(si.electrons+b.electrons,a.electrons+o.electrons,0);
    for(const t of [a,b,o]){
      const standard=t===o?sib:si;
      near(t.error_e,standard.error_e,name==="Angular" ? .02 : .0002);
    }
  }
});
test("atom44: local potential equals ionic + Hartree + XC, same bond origin",()=>{
  for(const name of tables){
    const h=check(name)[0].dr_nm;
    const rows=read("atom"+name+"44",Math.round(.6/h));
    for(const [j,row] of rows.entries()){
      near(row.r_nm,(j+1)*h,1e-10);
      for(const s of species){
        const y=k=>row[s+k+"_eV"];
        near(y(""),y("Ion")+y("H")+y("XC"),1e-9);
      }
    }
    assert.ok(rows[0].VO_eV>100&&rows[0].VO2_eV>100&&rows[0].Oi_eV<0);
  }
  const a=read("atomPotential44"),b=read("atomAngular44"),c=read("atomFine44");
  const full=read("atomFull44",600);
  const coarse=read("atomCoarse44",300),dense=read("atomDense44",1200);
  for(const k of species.map(s=>s+"_eV")){
    assert.ok(Math.max(...coarse.map((r,j)=>Math.abs(r[k]-a[2*j+1][k])))<4e-4);
    assert.ok(Math.max(...a.map((r,j)=>Math.abs(r[k]-dense[2*j+1][k])))<4e-5);
    assert.ok(Math.max(...b.map((r,j)=>Math.abs(r[k]-full[j][k])))<1e-7);
    assert.ok(Math.max(...a.map((r,j)=>Math.abs(r[k]-b[j][k])))<.02);
    assert.ok(Math.max(...a.map((r,j)=>Math.abs(r[k]-c[j][k])))<.05);
  }
});
test("atom44: GTH projectors integrate to the analytic plane wave moment",()=>{
  const [v,q,o]=read("atomMoments44",3);
  near(v.numeric_eV_nm3+o.numeric_eV_nm3,q.numeric_eV_nm3,1e-10);
  for(const x of [v,q,o]){
    assert.ok(Math.abs(x.numeric_eV_nm3)>.01);
    near(x.numeric_eV_nm3,x.analytic_eV_nm3,1e-10);
  }
});
test("atom44: finite-element local scattering agrees with independent Numerov angles",()=>{
  const grid=read("centreDevice42",288);
  for(const name of ["Potential","Double","Fine","Large"]){
    const potentials=R.profiles(read("atom"+name+"44"));
    const rows=read("atomPhase"+(name==="Potential"?"":name)+"44",288);
    const half=name==="Potential"?read("atomPhaseHalf44",288):null;
    const cache=new Map();
    for(const [i,t] of rows.entries()){
      assert.equal(t.band,grid[i].band);assert.equal(t.j,grid[i].j);
      const b=V.bands[t.band],E=grid[i].energy_kT*kBT;
      near(t.k_nm,Math.sqrt(V.gamma(E,b.alpha)*b.md/R.kinetic),1e-12);
      assert.ok(t.residual<1e-7);
      for(const key of species){
        const id=key+t.band,k=key.toLowerCase();
        if(!cache.has(id))cache.set(id,R.radial(potentials[key],b.md,t.band>0,{step:.00025,lmax:0}));
        const ref=cache.get(id).phase(t.k_nm,0);
        near(Math.sin(ref-t[k+"Local"]),0,3e-5);
        if(half)near(Math.sin(half[i][k]-t[k]),0,6e-6);
      }
    }
  }
});
test("atom44: low-energy limits and radial matching preserve nonlocal scattering",()=>{
  const all=read("atomNonlocal44").filter(r=>r.cut_nm===.38);
  const a=all.filter(r=>r.table==="Potential");
  assert.equal(a.length,45);
  const phase=read("atomPhase44");
  for(const r of a){
    assert.ok(r.residual<1e-7&&r.rank>0);
    near(r.total_nm2,4*Math.PI*r.total_nm**2,1e-10);
    if(r.step_nm===.00025&&r.gauss===96){
      const band={electron:0,heavy:6,light:7}[r.band],key=r.system.toLowerCase();
      const p=phase.find(x=>x.band===band&&x.j===0);
      near(-Math.tan(p[key])/p.k_nm,r.total_nm,2e-5);
      const b=a.find(s=>s.band===r.band&&s.system===r.system&&s.gauss===48);
      near(b.total_nm,r.total_nm,5e-8);
      for(const [table,tol] of [["Coarse",.00012],["Dense",.000025]]){
        const c=all.find(s=>s.band===r.band&&s.system===r.system&&s.table===table);
        near(c.total_nm,r.total_nm,tol);
      }
    }
  }
});
test("atom44: vertical electron attachment, integrated spin and Coulomb tail",()=>{
  const [neutral]=check("Potential").filter(x=>x.system==="VO");
  for(const [suffix,angles,tol] of [["",5810,.0003],["Angular",2030,.004]]){
    const [t]=read("atomCharge"+suffix+"Check44",1);
    assert.equal(t.angles,angles);
    near(t.Nalpha,54,1e-8);
    near(t.Nbeta,53,1e-8);
    near(t.spin2,.75,.005);
    near(t.E0,neutral.energy,1e-7);
    near(t.vertical_eV,27.21138602*(t.E0-t.Eminus),1e-8);
    const profile=read("atomCharge"+suffix+"44",1200);
    const last=profile.at(-1);
    near(last.r_nm,1.2,1e-10);
    near(last.excess,1,tol);
    near(last.spin,1,tol);
    near(last.hartree_eV,last.pointTail_eV,1.21*tol);
    near(last.up_eV,last.down_eV,1e-5);
    for(const r of profile)near(r.pointTail_eV*r.r_nm,1.4399645,1e-7);
  }
});
