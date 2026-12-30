"use strict";
// Weak axial test beam through a frozen seed. Uniform circular pupil,
// straight rays and perfect geometric focus. This calculation is diagnostic
// only. The bidirectional propagation never uses these transmission factors.
const S=require("./screening.js");
function pupil(plane,law=S.make({mode:"dynamic"}),count=128,NA=.85,focus=300){
 const {z,R,n}=plane,nr=R.length-1,host=3.4757,k=2*Math.PI/1.55;
 if(!(Number.isInteger(count)&&count>0&&count<=4096&&NA>=0&&NA<host&&
    nr>0&&z.length*nr===n.length&&focus>0&&focus<=z.at(-1)))
   throw Error("Invalid frozen pupil");
 const dr=R[1]-R[0],parts=[];
 if(!(dr>0&&R.every((v,i)=>Math.abs(v-dr*i)<1e-8)))throw Error("Uniform radial grid required");
 let left=0;
 for(let i=0;i<z.length&&left<focus;i++){
   const right=Math.min(focus,2*z[i]-left);
   if(!(right>left))throw Error("Inconsistent axial grid");
   parts.push({offset:i*nr,dz:right-left,d:focus-.5*(right+left)});
   left=right;
 }
 let avg=0,amp=0,re=0,im=0;
 const lines=[];
 for(let j=0;j<count;j++){
   const u=(j+.5)/count,sin=NA*Math.sqrt(u)/host,cos=Math.sqrt(1-sin*sin);
   let phase=0,tau=0;
   for(const {offset,dz,d} of parts){
     const x=Math.max(0,d*sin/(cos*dr)-.5);
     if(x>nr-.5)throw Error("Ray outside seed grid");
     const i=Math.min(nr-1,x|0),a=offset+i;
     const density=i+1<nr?n[a]+(x-i)*(n[a+1]-n[a]):n[a];
     const chi=law.lookup(density*1e6),er=host*host-chi[0],ei=chi[1];
     const nrOpt=Math.sqrt((Math.hypot(er,ei)+er)/2);
     phase+=k*dz/cos*(nrOpt-host);tau+=k*dz/cos*ei/nrOpt;
   }
   const t=Math.exp(-tau),a=Math.sqrt(t);
   avg+=t;amp+=a;re+=a*Math.cos(phase);im+=a*Math.sin(phase);
   lines.push({u,phase_rad:phase,depth:tau,transmission:t});
 }
 const lossOnly=(amp/count)**2,coherent=(re*re+im*im)/(count*count);
 return {lines,summary:{count,NA,focus_um:focus,power:avg/count,lossOnly,coherent,
    phaseFactor:lossOnly?coherent/lossOnly:0,inner:lines[0].transmission,outer:lines.at(-1).transmission}};
}
module.exports={pupil};
