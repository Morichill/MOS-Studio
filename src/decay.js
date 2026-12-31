"use strict";
// Conditional regression on non-overlapping charge increments. PS, mA,
// pC. The sum of the amplitudes is given independently. Only the early
// windows choose a fit. Future samples are never consulted in the solve.
const defaults={begin_ps:100,split_ps:3000,end_ps:10000,bin_ps:100,origin_ps:0,
 baseline_uA:0,peak_mA:0,fast_ps:0,slow_ns:null,min_ps:200,max_ps:20000,grid:201};

function validate(config){
 if(!config||typeof config!=="object"||Array.isArray(config))throw Error("Expected decay parameters");
 for(const k of Object.keys(config))if(!Object.hasOwn(defaults,k))throw Error("Unknown decay field "+k);
 const p={...defaults,...config};
 for(const [k,v] of Object.entries(p))if(!Number.isFinite(v)&&!(k==="slow_ns"&&v===null))
   throw Error("Invalid decay parameter "+k);
 const train=(p.split_ps-p.begin_ps)/p.bin_ps,check=(p.end_ps-p.split_ps)/p.bin_ps;
 if(!(p.peak_mA>0&&p.peak_mA<=1e5&&p.bin_ps>=.001&&p.fast_ps>=.001&&
    p.min_ps>p.fast_ps&&p.max_ps>p.min_ps&&p.max_ps<=1e9&&
    (p.slow_ns===null||p.slow_ns*1000>p.max_ps&&p.slow_ns<=1e8)&&
    p.begin_ps>=p.origin_ps&&p.end_ps<=1e9&&p.origin_ps>=-1e9&&
    Math.abs(p.baseline_uA)<=1e8&&Number.isInteger(train)&&train>=4&&Number.isInteger(check)&&check>=1&&
    Number.isInteger(p.grid)&&p.grid>=3&&p.grid<=2001&&train+check<=10000&&p.grid*train<=2e6))
   throw Error("Invalid decay windows or time constants");
 return p;
}
function parse(text){
 const lines=text.replace(/^\uFEFF/,"").trim().split(/\r?\n/);
 if(lines.shift()?.trim()!=="time_ps,charge_pC"||lines.length>50000)throw Error("Expected time_ps,charge_pC");
 return lines.map(line=>{
   const values=line.split(",").map(x=>x.trim());
   if(values.length!==2||values.some(v=>!/^[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?$/.test(v)))
     throw Error("Expected two finite numeric cells");
   return {time_ps:Number(values[0]),charge_pC:Number(values[1])};
 });
}
function bins(p,points){
 if(!Array.isArray(points)||points.length<2||points.length>50000)throw Error("Invalid charge table");
 let before=-Infinity;
 for(const r of points){
   if(!r||!Number.isFinite(r.time_ps)||!Number.isFinite(r.charge_pC)||
     Math.abs(r.charge_pC)>1e12||r.time_ps<=before)throw Error("Expected increasing times and finite charges");
   before=r.time_ps;
 }
 // Deliberately require all boundaries, including the train/test split.
 // Interpolation across it would leak future charge into the fit.
 let cursor=0;
 function sample(t){
   const eps=Math.min(1e-6*p.bin_ps,1e-9*Math.max(1,Math.abs(t)));
   while(cursor<points.length&&points[cursor].time_ps<t-eps)cursor++;
   if(cursor===points.length||Math.abs(points[cursor].time_ps-t)>eps)throw Error("Missing charge at "+t+" ps");
   return points[cursor].charge_pC;
 }
 const result=[],train=(p.split_ps-p.begin_ps)/p.bin_ps;
 let left=p.begin_ps,prev=sample(left);
 const count=train+(p.end_ps-p.split_ps)/p.bin_ps;
 for(let i=0;i<count;i++){
   const right=p.begin_ps+(i+1)*p.bin_ps,now=sample(right);
   const observed_mA=1000*(now-prev)/p.bin_ps-p.baseline_uA*.001;
   result.push({from_ps:left,to_ps:right,train:+(i<train),observed_mA});
   prev=now;left=right;
 }
 return result;
}
function kernel(a,width,tau){
 return Math.exp(-a/tau)*(-Math.expm1(-width/tau))*tau/width;
}
function curve(rows,p,tau){
 return rows.map(v=>kernel(v.from_ps-p.origin_ps,p.bin_ps,tau));
}
// Project the observations onto the convex hull of up to three
// response vectors. Check each segment and the interior separately.
// A singular interior optimum is also attained on a segment.
function project(y,x){
 if(x.length<1||x.length>3||!y.length||x.some(c=>c.length!==y.length))throw Error("Invalid mixture");
 let winner=null;
 function tryPoint(weights){
   if(weights.some(w=>w<0||!Number.isFinite(w)))return;
   let loss=0;
   for(let i=0;i<y.length;i++){
     let residual=y[i];
     for(let j=0;j<x.length;j++)residual-=weights[j]*x[j][i];
     loss+=residual**2;
   }
   if(!winner||loss<winner.loss)winner={weights,loss};
 }
 if(x.length===1)tryPoint([1]);
 for(let a=0;a<x.length;a++)for(let b=0;b<a;b++){
   let zy=0,zz=0;
   for(let i=0;i<y.length;i++){
     const z=x[a][i]-x[b][i];
     zy+=z*(y[i]-x[b][i]);zz+=z*z;
   }
   const w=Array(x.length).fill(0);
   w[a]=zz===0?0:Math.min(1,Math.max(0,zy/zz));w[b]=1-w[a];
   tryPoint(w);
 }
 if(x.length===3){
   let aa=0,ab=0,bb=0,ay=0,by=0;
   for(let i=0;i<y.length;i++){
     const a=x[1][i]-x[0][i],b=x[2][i]-x[0][i],v=y[i]-x[0][i];
     aa+=a*a;ab+=a*b;bb+=b*b;ay+=a*v;by+=b*v;
   }
   const d=aa*bb-ab*ab;
   if(d>1e-14*aa*bb){
     const u=(bb*ay-ab*by)/d,v=(aa*by-ab*ay)/d;
     tryPoint([1-u-v,u,v]);
   }
 }
 return winner;
}
function evaluate(config,points){
 const p=validate(config),data=bins(p,points),early=data.filter(r=>r.train);
 const fixed=[p.fast_ps];
 if(p.slow_ns!==null)fixed.push(1000*p.slow_ns);
 const target=early.map(r=>r.observed_mA);
 const basis=tau=>curve(early,p,tau).map(v=>v*p.peak_mA);
 const X=fixed.map(basis);
 const base=project(target,X);
 let best=base,selected=null;
 const profile=[];
 for(let j=0;j<p.grid;j++){
   const tau=p.min_ps*(p.max_ps/p.min_ps)**(j/(p.grid-1));
   const fit=project(target,[...X,basis(tau)]);
   profile.push({tau_ps:tau,trainRMSE_mA:Math.sqrt(fit.loss/early.length),
     extra_mA:fit.weights.at(-1)*p.peak_mA});
   if(fit.loss<best.loss){best=fit;selected=j}
 }
 const metrics=[],trace=[];
 function publish(model,sol,index){
   const tau=index===null?null:profile[index].tau_ps;
   const rates=tau===null?fixed:[...fixed,tau];
   const columns=rates.map(t=>curve(data,p,t)),amplitudes=sol.weights.map(w=>p.peak_mA*w);
   let sq=0,charge=0,observed=0;
   for(let i=0;i<data.length;i++){
     const r=data[i],fit=amplitudes.reduce((v,a,k)=>v+a*columns[k][i],0),diff=fit-r.observed_mA;
     if(!r.train){sq+=diff*diff;charge+=.001*p.bin_ps*fit;observed+=.001*p.bin_ps*r.observed_mA}
     trace.push({model,...r,fit_mA:fit,residual_mA:diff});
   }
   metrics.push({model,fast_mA:amplitudes[0],slow_mA:fixed.length===2?amplitudes[1]:0,
     extra_mA:tau===null?0:amplitudes.at(-1),extra_ps:tau,
     edge:+(index!==null&&(index===0||index===p.grid-1)),
     trainRMSE_mA:Math.sqrt(sol.loss/early.length),testRMSE_mA:Math.sqrt(sq/(data.length-early.length)),
     observed_pC:observed,predicted_pC:charge,residual_pC:charge-observed});
 }
 publish("fixed",base,null);publish("extended",best,selected);
 return {parameters:p,metrics,trace,profile};
}
module.exports={validate,parse,bins,project,kernel,evaluate};
