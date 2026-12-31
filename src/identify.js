"use strict";
// Local inverse problem for measured transfer curves. All currents are
// signed drain currents, all logarithms are natural. No assumed laser yield.
const M=require("./mos2d.js"),D=require("./drift.js"),A=require("./aging.js");
const P=require("./complementary.js"),J=require("./junction.js"),I=require("./illumination.js");
const names=["volumeFraction","interfaceFraction","oxideSheet_cm2"];
const scales=[1e-4,1e-3,1e11];
const parameters=x=>Object.fromEntries(names.map((k,j)=>[k,x[j]*scales[j]]));
const dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0);
const norm=x=>Math.sqrt(dot(x,x));
// A deliberately narrow input format for lab tables. Reject expressions,
// unknown columns, malformed numbers and implicit holdout booleans.
function observations(text){
 const message="Expected gate_V,drain_V,before_mA,after_mA,sigmaLog,holdout";
 if(typeof text!=="string"||text.length>262144)throw Error(message);
 const [header,...lines]=text.replace(/^\uFEFF/,"").trim().split(/\r?\n/);
 const sep=header.includes(";")?";":header.includes("\t")?"\t":",";
 const names=header.split(sep).map(v=>v.trim());
 const columns=["gate_V","drain_V","before_mA","after_mA","sigmaLog"];
 if(columns.some(k=>!names.includes(k))||names.some(k=>!columns.includes(k)&&k!=="holdout")||
   new Set(names).size!==names.length||lines.length<3||lines.length>512)throw Error(message);
 return lines.map((row,i)=>{
   const cells=row.split(sep);
   const bad=()=>{throw Error("Invalid observation, row "+(i+2))};
   if(cells.length!==names.length)bad();
   const b={};
   for(const [j,key] of names.entries()){
     const v=cells[j].trim().replace(",",".");
     if(key==="holdout"){
       if(!["0","1"].includes(v))bad();
       b[key]=v==="1";
     }else{
       if(!/^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?$/.test(v)||!Number.isFinite(+v))bad();
       b[key]=Number(v);
     }
   }
   return b;
 });
}
const turn=(x,y,c,s)=>{
 for(let i=0;i<x.length;i++){
   const a=x[i],b=y[i];x[i]=c*a-s*b;y[i]=s*a+c*b;
 }
};
// Three-column one-sided Jacobi SVD without forming the normal equations.
// A rotated column is sigma_i * U_i. This also handles rank deficiency.
function spectrum(columns){
 const u=columns.map(x=>x.slice()),v=u.map((_,j)=>u.map((_,k)=>+(j===k)));
 for(let pass=0;pass<32;pass++){
   let done=true;
   for(let j=0;j<2;j++)for(let k=j+1;k<3;k++){
     const a=dot(u[j],u[j]),b=dot(u[k],u[k]),cross=dot(u[j],u[k]);
     if(Math.abs(cross)<=1e-14*Math.sqrt(a*b))continue;
     const z=(b-a)/(2*cross);
     const t=(z<0?-1:1)/(Math.abs(z)+Math.hypot(z,1));
     const c=1/Math.hypot(t,1),s=c*t;
     turn(u[j],u[k],c,s);turn(v[j],v[k],c,s);done=false;
   }
   if(done)break;
   if(pass===31)throw Error("Sensitivity decomposition failed");
 }
 return u.map((col,i)=>({sigma:norm(col),u:col,v:v[i]})).sort((a,b)=>b.sigma-a.sigma);
}
function prepare(input){
 if(!input||typeof input!=="object"||Array.isArray(input))throw Error("Invalid identification input");
 const {device,light,aging,points,maxIterations=12,...other}=input;
 if(Object.keys(other).length||!Number.isInteger(maxIterations)||maxIterations<1||maxIterations>40)
   throw Error("Invalid identification input");
 if(aging===null)throw Error("Invalid aging");
 const raw={device,light,mode:"sweep",aging:aging??{}};
 const pChannel=device?.channel==="p",cfg=M.settings(pChannel?P.dual(raw):raw);
 const sign=pChannel?-1:1,p=cfg.device,g=J.makeGrid(p),opt=I.illuminate(p,g,cfg.light);
 if(!Array.isArray(points)||!points.length||points.length>512)throw Error("Invalid points");
 const bias=points.map(b=>{
   const {gate_V,drain_V,before_mA,after_mA,sigmaLog,holdout=false,...unknown}=b;
   if(Object.keys(unknown).length||![gate_V,drain_V,before_mA,after_mA,sigmaLog].every(Number.isFinite)||
     typeof holdout!=="boolean"||sign*before_mA<=0||sign*after_mA<=0||
     sign*drain_V<=0||sigmaLog<1e-7||sigmaLog>10)throw Error("Invalid bias, signed current or uncertainty");
   J.settings({...p,gate_V:sign*gate_V,drain_V:sign*drain_V});
   return {gate:sign*gate_V,drain:sign*drain_V,back:p.back_V,body:p.body_V};
 });
 function currents(change){
   const d=D.make(p,g,change);
   let state=null;
   return bias.map(b=>{
     state=state?d.ramp(state,b):d.dc(b);
     const value=state.current[1];
     if(!(value>0&&Number.isFinite(value))||Math.abs(state.kcl_mA)>1e-8)
       throw Error("DC current below resolution or balance failure");
     return sign*value;
   });
 }
 const train=points.map((_,j)=>j).filter(j=>!points[j].holdout);
 if(train.length<3)throw Error("Need at least three training points");
 const before=currents();
 const initial=names.map((k,j)=>cfg.aging[k]/scales[j]*(j===2?sign:1));
 function predict(x){
   const a=A.settings({...cfg.aging,...parameters(x),oxideSheet_cm2:sign*x[2]*scales[2]});
   const changes=A.defects(p,g,a,opt),after=currents(changes);
   return points.map((b,i)=>{
     const logMeasured=Math.log(Math.abs(b.after_mA))-Math.log(Math.abs(b.before_mA));
     const logModel=Math.log(Math.abs(after[i]))-Math.log(Math.abs(before[i]));
     return {gate_V:b.gate_V,drain_V:b.drain_V,holdout:+!!b.holdout,sigmaLog:b.sigmaLog,
       before_mA:b.before_mA,after_mA:b.after_mA,pre_mA:before[i],post_mA:after[i],logMeasured,logModel,
       residual:(logModel-logMeasured)/b.sigmaLog,offset:Math.log(Math.abs(before[i]))-Math.log(Math.abs(b.before_mA))};
   });
 }
 return {initial,predict,maxIterations,train,flags:M.diagnose(cfg,opt.report)};
}
function jacobian(x,r,predict,resid){
 const remaining=1-x[0]*scales[0]-x[1]*scales[1];
 return x.map((val,i)=>{
   const offset=1e-4*Math.max(1,Math.abs(val));
   const reverse=i===2?val+offset>20:offset*scales[i]>remaining;
   const h=reverse?-offset:offset;
   if(i<2&&val+h<0)throw Error("No independent sensitivity at the yield simplex corner");
   const test=x.slice();test[i]+=h;
   const delta=resid(predict(test));
   return r.map((v,j)=>(delta[j]-v)/h);
 });
}
function identify(input,progress=()=>{}){
 const {initial,predict,maxIterations,train,flags}=prepare(input);
 const history=[],resid=rows=>train.map(j=>rows[j].residual);
 let x=initial,rows=predict(x),cost=norm(resid(rows)),modes,columns,iterations=0;
 let damping=1e-6,reason="ITERATION_LIMIT";
 for(;;){
   const r=resid(rows);
   columns=jacobian(x,r,predict,resid);
   modes=spectrum(columns);
   history.push({step:iterations,...parameters(x),chi2:cost*cost,minSigma:modes[2].sigma,maxSigma:modes[0].sigma});
   progress(iterations,cost);
   // Stop before amplifying the roundoff of tiny subthreshold currents.
   if(cost<1e-4*Math.sqrt(train.length)){reason="SMALL_RESIDUAL";break}
   if(reason==="SMALL_CHANGE"||iterations>=maxIterations)break;
   let accepted=false;
   for(let attempt=0;attempt<10;attempt++){
     const lambda=damping*Math.max(modes[0].sigma**2,1e-24);
     const dx=x.map((_,j)=>-modes.reduce((s,m)=>s+dot(m.u,r)*m.v[j]/(m.sigma**2+lambda),0));
     if(!attempt&&damping<=1e-6&&norm(dx)<1e-6*(1+norm(x))){
       reason="SMALL_STEP";break;
     }
     const trial=x.map((v,j)=>v+dx[j]);
     trial[0]=Math.max(0,trial[0]);trial[1]=Math.max(0,trial[1]);
     trial[2]=Math.max(-20,Math.min(20,trial[2]));
     if(trial[0]*scales[0]+trial[1]*scales[1]<=1){
       let next;
       try{next=predict(trial)}catch(e){if(!e.retry)throw e}
       if(next){
         const error=norm(resid(next));
         if(error<cost){
           if(cost-error<1e-8*(1+cost))reason="SMALL_CHANGE";
           rows=next;x=trial;cost=error;iterations++;accepted=true;
           damping=Math.max(1e-12,damping/5);break;
         }
       }
     }
     damping*=10;
   }
   if(reason==="SMALL_STEP")break;
   if(!accepted){reason="STALLED";break}
 }
 const holdout=rows.filter(b=>b.holdout);
 const rank=modes.filter(m=>m.sigma>Math.max(1e-9,1e-7*modes[0].sigma)).length;
 const active=x[0]===0||x[1]===0||Math.abs(x[2])===20||x[0]*scales[0]+x[1]*scales[1]>=1-1e-12;
 const std=rank<3||active?null:parameters(x.map((_,j)=>Math.sqrt(modes.reduce((s,m)=>s+(m.v[j]/m.sigma)**2,0))));
 const status=["CONDITIONAL_ESTIMATE",...flags];
 if(active)status.push("PARAMETER_BOUND");
 if(rank<3)status.push("RANK_DEFICIENT");
 if(modes[2].sigma<1)status.push("WEAK_DIRECTION");
 if(reason==="ITERATION_LIMIT"||reason==="STALLED")status.push(reason);
 const summary={parameters:parameters(x),scales:parameters([1,1,1]),std,reason,iterations,rank,
   singular:modes.map(m=>m.sigma),weakMode:modes[2].v,condition:rank===3?modes[0].sigma/modes[2].sigma:null,
   observations:rows.length,training:train.length,holdout:holdout.length,chi2:cost**2,
   rms:cost/Math.sqrt(train.length),validation:holdout.length?norm(holdout.map(b=>b.residual))/Math.sqrt(holdout.length):null,
   darkLogRms:norm(rows.map(b=>b.offset))/Math.sqrt(rows.length),flags:status};
 const sensitivity=train.map((k,j)=>({point:k,...Object.fromEntries(names.map((v,i)=>[v,columns[i][j]]))}));
 return {summary,rows,history,sensitivity};
}
module.exports={identify,spectrum,prepare,observations};
