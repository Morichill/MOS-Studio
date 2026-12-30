"use strict";
// Conditional conversion of *deposited energy in Si* into additional sites.
// No inference of damage cross sections or ionization in the oxide.
const L=require("./physics.js"),J=require("./junction.js"),D=require("./drift.js");
const defaults={pulses:1,rate_Hz:1000,volumeFraction:0,interfaceFraction:0,cost_eV:5,
  depth_nm:5,saturation_cm3:1e17,saturation_cm2:1e12,anneal_s:0,read_s:0,oxideSheet_cm2:0,
  vg0_V:0,vg1_V:1.2,points:25,vd1_V:1,outputPoints:11,criterion_uA:0.1,testPulse:false};
function settings(raw={}){
 const a=J.checked(raw,defaults,{pulses:[1,1e12],rate_Hz:[.001,1e10],volumeFraction:[0,1],
   interfaceFraction:[0,1],cost_eV:[1,1e3],depth_nm:[.1,1000],
   saturation_cm3:[1,1e19],saturation_cm2:[1,5e12],anneal_s:[0,1e12],read_s:[0,1e12],oxideSheet_cm2:[-2e12,2e12],
   vg0_V:[-1.5,2],vg1_V:[-1,2.4],points:[3,201],vd1_V:[.001,2],outputPoints:[2,201],
   criterion_uA:[.0001,100]} ,{testPulse:[false,true]},"aging");
 if(a.volumeFraction+a.interfaceFraction>1||a.vg1_V<=a.vg0_V||
    ![a.points,a.outputPoints,a.pulses].every(Number.isInteger))throw Error("Invalid aging fractions or sweep");
 return a;
}
// x[n+1] = capacity*(1-exp(-h)) + exp(-h-period/tau)*x[n].
// Zero anneal time is the explicit no-annealing convention.
function accumulate(per,capacity,a){
 if(!per)return 0;
 const h=per/capacity,d=a.anneal_s?1/(a.rate_Hz*a.anneal_s):0;
 const factor=-Math.expm1(-h)*Math.expm1(-a.pulses*(h+d))/Math.expm1(-(h+d));
 return capacity*factor*(a.anneal_s?Math.exp(-a.read_s/a.anneal_s):1);
}
function defects(p,g,a,opt){
 const volume=L.vec(g.k),sites=L.vec(g.nx),oxide=L.vec(g.nx);
 let volCount=0,itCount=0,total=0,zSum=0,zPeak=0,peak=0,peakIt=0;
 for(let i=0;i<g.nx;i++){
   const gate=i>=p.access&&i<g.nx-p.access;
   let sheet=0;
   for(let j=0;j<g.nz;j++){
     const k=i*g.nz+j,base=opt.dose[k]/(a.cost_eV*L.q);
     const weight=Math.exp(-g.Z[j]/a.depth_nm)*(-Math.expm1(-g.dz[j]/a.depth_nm))*a.depth_nm;
     if(gate)sheet+=a.interfaceFraction*base*weight*1e-7;
     const v=volume[k]=accumulate(a.volumeFraction*base,a.saturation_cm3,a);
     if(v>peak){peak=v;zPeak=g.z[j]}
     const count=v*g.area[k]*p.width_um*1e-18;
     volCount+=count;zSum+=count*g.z[j];total+=base*g.area[k]*p.width_um*1e-18;
   }
   sites[i]=accumulate(sheet,a.saturation_cm2,a);
   peakIt=Math.max(peakIt,sites[i]);
   if(gate)oxide[i]=a.oxideSheet_cm2;
   itCount+=sites[i]*g.dx[i]*p.width_um*1e-11;
 }
 const used=itCount+volCount;
 return {volume,interface:sites,oxide,report:{volCount,itCount,peak_cm3:peak,peak_cm2:peakIt,
   peakZ_nm:peak?zPeak:null,centerZ_nm:volCount?zSum/volCount:null,
   energyFraction:total?used/(total*a.pulses):0,oxideSheet_cm2:a.oxideSheet_cm2}};
}
function features(rows,key,criterion){
 let gm=-Infinity,vg=null;
 function cross(threshold){
   for(let i=1;i<rows.length;i++){
     const a=rows[i-1],b=rows[i],lo=a[key],hi=b[key];
     if(lo>0&&lo<=threshold&&hi>=threshold&&hi>lo){
       return a.gate_V+(b.gate_V-a.gate_V)*Math.log(threshold/lo)/Math.log(hi/lo);
     }
   }
   return null;
 }
 for(let i=1;i<rows.length;i++){
   const a=rows[i-1],b=rows[i],value=(b[key]-a[key])/(b.gate_V-a.gate_V);
   if(value>gm){gm=value;vg=.5*(b.gate_V+a.gate_V)}
 }
 const vt=cross(criterion),below=cross(criterion*.1);
 return {threshold_V:vt,swing_mV:vt===null||below===null?null:1e3*(vt-below),
   maxGm_mS:gm,at_V:vg,low_mA:rows[0][key],high_mA:rows.at(-1)[key]};
}
function sweep(p,g,a,opt,d,dc,fields){
 const changes=defects(p,g,a,opt),fresh=changes.report;
 const pristine=!fresh.volCount&&!fresh.itCount&&!fresh.oxideSheet_cm2;
 const damaged=pristine?d:D.make(p,g,changes),after=pristine?dc:damaged.dc();
 const criterion=a.criterion_uA*p.width_um/p.gate_nm; // µA times W/L, converted to mA
 function scan(what,lo,hi,count){
   const rows=[];
   let from=dc,to=after;
   for(let i=0;i<count;i++){
     const bias={...d.target,[what]:lo+(hi-lo)*i/(count-1)};
     from=d.ramp(from,bias);
     to=pristine?from:damaged.ramp(to,bias);
     rows.push({gate_V:bias.gate,drain_V:bias.drain,before_mA:from.current[1],after_mA:to.current[1],
       delta_mA:to.current[1]-from.current[1],beforeMu:from.mu,afterMu:to.mu,beforeSheet_cm2:from.sheet_cm2,
       afterSheet_cm2:to.sheet_cm2,kcl_mA:Math.max(Math.abs(from.kcl_mA),Math.abs(to.kcl_mA))});
   }
   return rows;
 }
 const transfer=scan("gate",a.vg0_V,a.vg1_V,a.points);
 const output=scan("drain",0,a.vd1_V,a.outputPoints);
 const before=features(transfer,"before_mA",criterion),post=features(transfer,"after_mA",criterion);
 const shift=before.threshold_V===null||post.threshold_V===null?null:1e3*(post.threshold_V-before.threshold_V);
 const report={...fresh,before,after:post,criterion_mA:criterion,shift_mV:shift,
   before_mA:dc.current[1],after_mA:after.current[1],beforeMu:dc.mu,afterMu:after.mu};
 for(let k=0;k<fields.length;k++){
   fields[k].created_cm3=changes.volume[k];
   fields[k].created_cm2=k%g.nz?0:changes.interface[k/g.nz];
   fields[k].afterFilled=after.f[k];
 }
 return {report,transfer,output,afterStats:pristine?null:damaged.stats(),damaged,after};
}
module.exports={settings,accumulate,defects,features,sweep};
