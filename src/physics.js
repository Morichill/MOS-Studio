/* MOS Studio 2. Axisymmetric optical deposition, pair kinetics and energy transport.
   All internal geometry, concentrations and energies are SI. Parameter units in limits.
   Output arrays ordered by increasing z from illuminated face, then r. */
(function(root){
"use strict";
if(typeof require==="function"&&!root.OpticalData)require("./constants.js");
const q=1.602176634e-19, h=6.62607015e-34, c=299792458, e0=8.8541878128e-12, kB=1.380649e-23;
const pi=Math.PI,sq=x=>x*x,clip=(v,a,b)=>Math.max(a,Math.min(v,b)),vec=n=>new Float64Array(n);
const materials={
 si:{name:"Si",gap:1.12,k:130,C:1.63e6,D:15,B:1e-14,Ca:3.8e-31,tep:0.5,warn:1685},
 gan:{name:"GaN",gap:3.39,k:130,C:3.02e6,D:2.5,B:1e-11,Ca:1e-30,tep:1,warn:1200},
 gaas:{name:"GaAs",gap:1.424,k:55,C:1.76e6,D:18,B:1e-10,Ca:1e-30,tep:1,warn:1513}
};
const devices={
 mos:{label:"МОП · Si",mat:"si"},
 gan:{label:"HEMT · AlGaN/GaN",mat:"gan"},
 gaas:{label:"HEMT · AlGaAs/GaAs",mat:"gaas"},
 igbt:{label:"IGBT · Si",mat:"si"}
};
const defaults={
 gridZ:1,gridR:1,gridT:1,opticalTicks:1,waveWindow:1,pumpTol:.003,
 collarA:1,collarB:1,sphericalA:0,sphericalB:0,chirpA:0,chirpB:0,outerGridR:1,pumpDiffraction:1,pumpRadial4:false,pumpPade:false,pumpLaunch:"focus",fullPump:false,surfacePump:false,inletMesh:1,pumpSpan:8,pumpRadius:6,pupilNA:.85,vectorPump:true,pumpAdapt:false,adaptPhase:.35,
 epLaw:"fixed",emWave:"two",hotD:100,hotV:.5,vCrit:15,phasePower:4,speLength:25,probeTime:.15,probeSpan:6,
 frontModel:"off",meltOptics:"liquid",thSeed:345,thBare:625,siteMix:0,
 energyB:.24,widthB:10,delayB:20,focusB:.12,waistB:.72,pairLaw:"abc",gammaPair:1.7e-9,ionShare:0,
 propagation:"rays",mosModel:"compact",backBias:0,deltaOx:0,oxidePos:0,dit0:0,deltaDit:0,fieldScale:1.5,interfaceScale:1e12,bodyMode:"tied",bodyTime:1000,bodyGain:2,collectionTime:18,collectionBias:.13,stableYield:0,satWidth:11,satContrast:.01,satDelay:10,kerr:4.5e-14,
 type:"mos",lambda:532,width:2,pulse:"gauss",separation:2,shape:"gauss",order:4,
 input:"energy",energy:.001,peakPower:1,avgPower:1,fluence:.001,rep:.01,
 focus:0,waist:1,na:.5,focusMode:"waist",m2:1,trans:.88,reflect:-1,
 alpha:-1,beta:-1,fca:0,parasitic:0,
 depth:5,activeR:.6,offset:0,probeZ:.02,probeR:0,
 stack:"soi",film:80,box:145,barrier:22,epsBar:9.2,ns:9e12,quantum:4,
 L:.25,W:1.5,tox:5,kox:3.9,work:-.72,qox:1e10,NA:1e17,vsb:0,vtTrim:0,
 mu:340,mup:130,vsat:100,slope:1.35,vg:.85,vd:.5,vgMin:-.3,vgMax:1.6,vdMax:1.5,
 collection:.2,gateDepth:12,photoDepth:.06,trapSheet:3e10,capture:1e-16,emit:120,trapSign:1,
 solver:"classic",recombBase:"srh",fsWidth:0,fsTau:10000,fsDoping:3e16,fsMob:.8,srhRatio:1,
 driftStart:1,ND:1e14,inj:.35,splitInj:.26,extract:2500,jTest:80,ron:3,vJ:.72,gmArea:45,
 T0:300,K:130,Cvol:1.63,ep:.5,D:15,tau:2,B:1e-14,auger:3.8e-31,radEscape:0,heatSink:0,
 calibData:[],calibW:300,calibSides:1,calibF:1.5,layerStart:1,layerThickness:.18,layerRate:1e9,damage:"off",pulses:1,Us:150,exponent:2,ceiling:1e18,activation:1.1,freq:1e13,retention:1,
 manualZ:.04,manualSigma:.025,manualN:5e17,profile:[],
 scatter:3e17,charge:-.15,sigma:1e-15,thvel:1e7,tmob:1.5,
 contact:.06,rc:0,bulkMu:1200,bulkMup:420,offExtract:1000,quality:2,tail:250,delay:1,source:"front"
};
const presetChanges={
 mosPair:{type:"mos",mosModel:"poisson",stack:"bulk",propagation:"wave",pulse:"pair",pairLaw:"wang",source:"back",lambda:1550,depth:20,
   focus:17.2,focusB:19.92,energy:.055,energyB:.38,width:.2,widthB:10,delayB:20,waist:.65,waistB:.65,probeZ:19.92,
   vg:.7,vd:.05,vgMax:1.3,vdMax:1.2,L:1,W:3,tox:5,dit0:2e10,damage:"dose",Us:4,exponent:1.5,ceiling:2e17,pulses:100,rep:.001,activeR:.55,tail:5000,delay:20},
 wangPair:{type:"mos",mosModel:"poisson",stack:"bulk",propagation:"wave",pulse:"pair",pairLaw:"wang",lambda:1550,depth:550,
   focus:300,focusB:295,energy:140,energyB:400,width:.2,widthB:10,delayB:20,waist:.58045,waistB:.58045,probeZ:295,
   vg:.7,vd:.05,vgMax:1.3,vdMax:1.2,L:1,W:3,tox:5,dit0:2e10,damage:"off",pulses:1,rep:.001,tail:1500,delay:20,quality:1},
 wangPupil:{type:"mos",frontModel:"kinetic",emWave:"causal",fullPump:true,pumpLaunch:"surface",
   focusB:300,probeZ:300,energyB:400,delayB:20,widthB:11,pumpSpan:9.6,
   chirpB:-Math.sqrt((11/.19)**2-1),pumpDiffraction:4,tail:15000},
 wangFull:{type:'mos',frontModel:'kinetic',emWave:'causal',fullPump:true,focusB:300,probeZ:300,energyB:700,delayB:-2,tail:15000},
 wangSurface:{type:'mos',frontModel:'kinetic',emWave:'causal',surfacePump:true,focusB:300,probeZ:300,energyB:700,delayB:-2,tail:15000},
 wangCausal:{type:'mos',frontModel:'kinetic',emWave:'causal',focusB:300,probeZ:300,energyB:700,delayB:-2,tail:15000},
 wangConverge:{type:"mos",frontModel:"kinetic",emWave:"iterated",focusB:300,probeZ:300,energyB:700,delayB:-2,tail:15000},
 wangMotion:{type:"mos",frontModel:"kinetic",focusB:300,probeZ:300,energyB:700,delayB:-2,tail:15000},
 fastFreeze:{type:"mos",energy:0,energyB:40,widthB:40,frontModel:"kinetic",depth:20,focus:10,focusB:10,probeZ:9,propagation:"rays",tail:4500,delayB:0,probeTime:25},
 meltCycle:{type:"mos",energy:0,energyB:36,widthB:40,frontModel:"coupled",depth:20,focus:10,focusB:10,probeZ:10,propagation:"rays",tail:2500,delayB:-2},
 wangFront:{type:"mos",frontModel:"coupled",focusB:300,probeZ:300,energyB:700,delayB:-2,tail:10000},
 mos:{},
 mos1550:{type:"mos",propagation:"wave",mosModel:"poisson",stack:"soi",lambda:1550,source:"back",depth:40,film:120,box:145,focus:39.94,probeZ:39.94,energy:.035,width:.43,waist:1.63,L:.6,W:3,vg:.65,vd:.5,vgMin:-.2,vgMax:1.3,vdMax:1.2,NA:8e16,tox:6,dit0:2e10,bodyMode:"floating",bodyTime:1500,bodyGain:3,collection:.4,photoDepth:.18,tau:5,tail:15000,fca:1.45e-17,activeR:.75},
 mosVolume:{type:"mos",propagation:"wave",mosModel:"poisson",stack:"bulk",lambda:1550,depth:25,focus:.06,probeZ:.06,waist:.9,energy:.15,width:.8,pulse:"satellite",satContrast:.015,satDelay:10,fca:1.45e-17,damage:"yield",stableYield:1e-4,pulses:100,rep:.01,gateDepth:20,activeR:.5,photoDepth:.3,vg:.65,vd:.5,vgMax:1.3,L:.6,W:3,dit0:2e10,tau:5,tail:6000},
 mosInterface:{type:"mos",mosModel:"poisson",stack:"bulk",depth:4,energy:0,vg:.7,vd:.05,vgMax:1.3,L:1,W:5,dit0:2e10,deltaDit:3e11,deltaOx:1.5e11,oxidePos:.15,damage:"manual",manualSigma:.004,manualZ:.009,manualN:2e17,charge:-.08,activeR:.8},
 gan:{type:"gan",stack:"bulk",lambda:355,width:5,energy:.0005,L:.5,W:20,mu:1450,mup:20,vsat:180,vg:-1,vd:4,vgMin:-6,vgMax:1,vdMax:10,trans:.65,gateDepth:18,photoDepth:.15,depth:4,probeZ:.025,trapSheet:4e11,emit:5000,tail:5000,activeR:.8,collection:.06,ns:9e12,tau:1,scatter:8e17},
 gaas:{type:"gaas",stack:"bulk",lambda:800,width:1,energy:.0006,L:.5,W:20,barrier:30,epsBar:12,ns:1.2e12,mu:5400,mup:300,vsat:100,vg:-.18,vd:1.5,vgMin:-1.5,vgMax:.6,vdMax:3,gateDepth:12,photoDepth:.25,depth:5,probeZ:.04,trapSheet:1e11,emit:3000,tail:3000,activeR:.8,collection:.09,tau:2,scatter:5e17},
 power:{type:"igbt",solver:"fv",depth:351,driftStart:1,fsWidth:35,fsDoping:3e16,fsTau:10000,fsMob:.8,ND:1.2e13,
  tox:120,vtTrim:-.349992266133349,gmArea:9.4,ron:.4,vJ:.6849311321295519,srhRatio:9.199125363120402,energy:0,vg:15,vd:4,vdMax:16,
  tau:1000,jTest:100,photoDepth:350,probeZ:150,focus:150,manualZ:150,manualSigma:6,tail:15000,width:2},
 igbt:{type:"igbt",stack:"bulk",lambda:1550,width:1,energy:1,focus:55,waist:1.7,depth:90,activeR:3,probeZ:55,photoDepth:80,mu:400,mup:140,tau:1500,tail:100000,manualZ:60,manualSigma:2,manualN:2e15,vg:15,vd:2,vgMin:0,vgMax:15,vdMax:4,NA:8e16,tox:90,work:-.55,vtTrim:1,scatter:5e16,trapSheet:1e10,gateDepth:30,collection:.003,charge:0,trans:.85},
 ring:{shape:"ring",lambda:532,width:10,energy:.03,probeR:.7,probeZ:.04,damage:"dose",Us:1,ceiling:4e17,delay:4,tail:800},
 nano:{stack:"bulk",depth:12,lambda:532,width:10000,pulse:"rect",energy:1,waist:2,damage:"thermal",activation:.38,freq:5e12,tail:30000,delay:5000,probeZ:.1},
 buried:{type:"igbt",energy:1.5,width:.2,focus:60,probeZ:60,waist:1.4,damage:"dose",Us:.8,ceiling:5e15,exponent:2,tail:20000},
 sheet:{damage:"manual",manualN:3e17,manualZ:.014,manualSigma:.006,probeZ:.014,energy:0},
 tpa:{type:"gan",lambda:600,width:.2,energy:.15,focus:.5,waist:.8,probeZ:.5,delay:.1,damage:"dose",Us:1},
 pulseTrain:{type:"gaas",lambda:1550,width:2,energy:.06,damage:"dose",Us:.5,ceiling:2e17,pulses:20,focus:.1,rep:.001}
};

function preset(name="mos"){
 const v=presetChanges[name];if(!v)throw Error("Нет такого примера");
 const type=v.type||"mos",mat=materials[devices[type].mat];
 return {...defaults,profile:[],K:mat.k,Cvol:mat.C/1e6,ep:mat.tep,D:mat.D,B:mat.B,auger:mat.Ca,...presetChanges[type],...(["wangFront","meltCycle","wangMotion","fastFreeze","wangConverge","wangCausal","wangSurface","wangFull","wangPupil"].includes(name)?presetChanges.wangPair:{}),...v};
}
const limits={
 collarA:[0,1.5],collarB:[0,1.5],sphericalA:[-10,10],sphericalB:[-10,10],chirpA:[-200,200],chirpB:[-200,200],outerGridR:[.25,4],pumpDiffraction:[1,8],inletMesh:[.5,4],pumpSpan:[2,120],pumpRadius:[2,30],pupilNA:[.05,2],adaptPhase:[.05,1],gridZ:[1,16],gridR:[1,4],gridT:[1,4],opticalTicks:[1,4],waveWindow:[1,2],pumpTol:[.0001,.02],
 hotD:[0,30000],hotV:[.01,5],vCrit:[1,200],phasePower:[1,12],speLength:[1,5000],probeTime:[-1e5,1e5],probeSpan:[.2,12],
 thSeed:[.001,1e7],thBare:[.001,1e7],siteMix:[0,1],
 energyB:[0,1e7],widthB:[.19,10000],delayB:[-1e5,1e5],focusB:[-500,1000],waistB:[.04,1000],gammaPair:[0,1e-5],ionShare:[0,1],
 backBias:[-10,10],deltaOx:[-1e13,1e13],oxidePos:[0,1],dit0:[0,1e14],deltaDit:[-1e14,1e14],fieldScale:[.001,1e5],interfaceScale:[1e9,1e16],
 bodyTime:[.1,1e8],bodyGain:[0,1e4],collectionTime:[.01,1e7],collectionBias:[.001,100],stableYield:[0,1],satWidth:[.2,10000],satContrast:[0,1],satDelay:[-100000,100000],kerr:[0,1e-10],
 lambda:[300,1600],width:[.19,10000],separation:[0,6],order:[2,12],energy:[0,1e7],peakPower:[0,1e12],avgPower:[0,1e9],fluence:[0,1e4],rep:[1e-7,1e4],
 focus:[-500,1000],waist:[.04,1000],na:[.002,2.2],m2:[1,20],trans:[0,1],reflect:[-1,1],
 alpha:[-1,1e7],beta:[-1,1e5],fca:[0,1e-13],parasitic:[0,1e6],
 depth:[.04,1000],activeR:[.001,10000],offset:[0,10000],probeZ:[0,1000],probeR:[0,10000],
 film:[5,5000],box:[5,5000],barrier:[2,500],epsBar:[2,25],ns:[1e10,5e13],quantum:[.5,100],
 L:[.02,200],W:[.02,5000],tox:[.8,500],kox:[1.2,40],work:[-2,2],qox:[-1e13,1e13],NA:[1e14,5e18],vsb:[0,10],vtTrim:[-10,15],
 mu:[1,20000],mup:[1,5000],vsat:[10,350],slope:[1,4],vg:[-20,30],vd:[0,100],vgMin:[-25,30],vgMax:[-25,35],vdMax:[.01,100],
 collection:[0,1],gateDepth:[.5,5000],photoDepth:[.002,500],trapSheet:[0,1e14],capture:[0,1e-11],emit:[.1,1e10],trapSign:[-1,1],
 calibW:[.1,5000],calibSides:[1,2],calibF:[0,1e6],layerStart:[0,500],layerThickness:[.005,500],layerRate:[0,1e13],fsWidth:[0,200],fsTau:[0,1e6],fsDoping:[1e12,1e19],fsMob:[.02,1.5],srhRatio:[0,50],driftStart:[0,20],ND:[1e11,1e17],inj:[.001,1],splitInj:[0,1],extract:[0,1e6],jTest:[.01,2000],ron:[.001,1000],vJ:[.1,2],gmArea:[1,1e4],
 T0:[250,500],K:[.1,2000],Cvol:[.1,10],ep:[.01,100],D:[0,500],tau:[.001,1e6],B:[0,1e-7],auger:[0,1e-25],radEscape:[0,1],heatSink:[0,1e4],
 pulses:[1,1e9],Us:[1e-8,1e7],exponent:[.5,8],ceiling:[0,1e22],activation:[.01,6],freq:[1e6,1e16],retention:[0,1],
 manualZ:[0,1000],manualSigma:[.0005,250],manualN:[0,1e22],scatter:[1e10,1e23],charge:[-1,1],sigma:[0,1e-10],thvel:[1e4,1e9],tmob:[0,4],contact:[0,1e4],rc:[0,1e8],bulkMu:[1,2000],bulkMup:[1,1000],offExtract:[0,1e6],quality:[1,3],tail:[.1,1e8],delay:[-100000,1e8]
};
const enums={pumpLaunch:["focus","surface"],epLaw:["fixed","density"],emWave:["two","linear","forward","iterated","causal"],frontModel:["off","reflect","heat","coupled","kinetic"],meltOptics:["solid","liquid"],pairLaw:["wang","abc"],propagation:["rays","wave"],mosModel:["compact","poisson"],bodyMode:["tied","floating"],recombBase:["srh","abc"],solver:["classic","fv"],type:Object.keys(devices),shape:["gauss","ring","super","flat","inverse"],pulse:["gauss","sech","rect","double","satellite","pair"],
 input:["energy","peak","average","fluence"],stack:["soi","bulk"],focusMode:["waist","na"],damage:["off","yield","dose","thermal","manual","measured","addedRate"],source:["front","back"]};
function validate(p,planeBenchmark=false){
 for(const [k,[a,limit]] of Object.entries(limits)){
  const b=planeBenchmark===true&&k==="width"?30000:limit;
  if(!Number.isFinite(p[k])||p[k]<a||p[k]>b||(["pulses","quality","order","gridZ","gridR","gridT","opticalTicks","pumpDiffraction"].includes(k)&&!Number.isInteger(p[k])))throw Error(k+" ∈ ["+a+" … "+b+"]");
 }
 for(const [k,keys] of Object.entries(enums))if(!keys.includes(p[k]))throw Error("Неизвестный параметр "+k);
 if(typeof p.vectorPump!=="boolean"||typeof p.pumpAdapt!=="boolean"||typeof p.surfacePump!=="boolean"||typeof p.fullPump!=="boolean"||typeof p.pumpPade!=="boolean"||typeof p.pumpRadial4!=="boolean")throw Error("Проверьте настройку поляризации.");
 const shaped=p.pulse==="pair"&&p.fullPump&&p.frontModel==="kinetic"&&p.emWave==="causal";
 if(shaped&&p.pupilNA>1&&(p.collarA!==1||p.collarB!==1))
   throw Error("Для остатка аберрации на границе воздух–Si требуется NA ≤ 1.");
 if(p.pulse==="pair"){
  if(p.frontModel==="kinetic"&&p.emWave==="causal"&&(p.propagation!=="wave"||p.gridZ>4||Math.max(p.focus,p.focusB)>p.depth||Math.min(p.focus,p.focusB)<0))
    throw Error("Для двунаправленного режима выберите волновой пучок, фокусы внутри Si и сгущение z до 4.");
  if(p.frontModel!=="off"&&(p.pairLaw!=="wang"||p.stack!=="bulk"||p.T0<298||p.lambda<1200||p.lambda>1600))throw Error("Фронт и плавление доступны для объёмного Si, Друде, 1200…1600 нм и T₀ ≥ 298 К.");
  if(p.type!=="mos"||p.input!=="energy")throw Error("Для двух фокусов выберите МОП Si и задание энергий A и B.");
  if(p.pairLaw==="wang"&&p.lambda<1200)throw Error("Режим Друде для пары рассчитан на ИК ≥ 1200 нм. Для других длин волн выберите обычную кинетику.");
 }else if(p.width<.2)throw Error("Минимальная ширина 200 фс. Для пары Wang доступно 190 фс.");
 if(p.propagation==="wave"&&(!["mos","igbt"].includes(p.type)||p.shape!=="gauss"||p.m2!==1||p.lambda<1200))throw Error("Для волнового расчёта выберите Si, Гаусс, M² = 1 и λ ≥ 1200 нм. Остальные режимы доступны с заданным пучком.");
 if(p.type==="mos"&&p.mosModel==="poisson"){
  if(p.dit0+p.deltaDit<0)throw Error("Суммарная плотность состояний границы не может быть отрицательной.");
  if(Math.max(p.vd,p.vdMax,p.vsb,Math.abs(p.vg),Math.abs(p.vgMin),Math.abs(p.vgMax))>5)throw Error("В модели длинного канала ограничьте смещения и пределы развёрток значением 5 В.");
 }
 if(p.vgMin>=p.vgMax)throw Error("Верхняя граница Uз должна быть больше нижней.");
 if(p.probeZ>p.depth)throw Error("Глубина датчика больше толщины расчётной области.");
 if(p.type==="mos"&&p.stack==="soi"&&(p.film+p.box)*.001>=p.depth)throw Error("В расчётную область должны помещаться плёнка Si, скрытый оксид и подложка.");
 if(["gan","gaas"].includes(p.type)&&p.barrier*.001>=p.depth)throw Error("Толщина барьера превышает толщину расчётной области.");
 if(p.type==="igbt"&&p.driftStart>=p.depth-.005)throw Error("Укажите положительную толщину дрейфовой базы.");
 if(p.type==="igbt"&&p.solver==="fv"){
  if(p.depth-p.driftStart-p.fsWidth<.1)throw Error("Для нелинейной модели оставьте ≥ 0,1 мкм базы перед буфером.");
  if(p.fsWidth>0&&p.fsWidth<.05)throw Error("Укажите толщину FS ≥ 0,05 мкм или 0 без буфера.");
  if(p.fsTau>0&&p.fsTau<.001)throw Error("Для τ буфера задайте не менее 0,001 нс либо ноль для общего τ.");
 }
 if(!Number.isInteger(p.calibSides)||!Array.isArray(p.calibData)||p.calibData.length>200||p.calibData.some((v,i)=>!Array.isArray(v)||v.length!==2||!v.every(Number.isFinite)||v[0]<0||v[0]>1e6||v[1]<=0||v[1]>1e10||i&&v[0]<=p.calibData[i-1][0]))throw Error("Проверьте данные калибровки F, τ.");
 if(p.damage==="addedRate"){
   if(p.type!=="igbt"||p.solver!=="fv")throw Error("Для слоя ΔR выберите IGBT и нелинейную базу SRH + FS.");
   if(p.layerStart<p.driftStart||p.layerStart+p.layerThickness>p.depth+1e-10)throw Error("Разместите весь слой между началом базы и коллектором.");
 }
 if(p.damage==="manual"&&p.manualZ>p.depth)throw Error("Заданный слой находится за пределами прибора.");
 if([p.reflect,p.alpha,p.beta].some(x=>x<0&&x!==-1))throw Error("Для автоматического выбора укажите −1, для ручного — неотрицательное число.");
 if(!Array.isArray(p.profile)||p.profile.length>4000||p.profile.some((v,i)=>!Array.isArray(v)||v.length!==2||!v.every(Number.isFinite)||v[0]<0||v[0]>1e5||v[1]<0||v[1]>1e22||(i&&v[0]<=p.profile[i-1][0])))throw Error("Проверьте профиль Nₜ(z).");
 if(p.damage==="measured"&&p.profile.length<2)throw Error("Загрузите профиль дефектов CSV с двумя или более точками.");
 return p;
}
function interpolate(t,x,j=1){
 if(x<=t[0][0])return t[0][j];
 if(x>=t.at(-1)[0])return t.at(-1)[j];
 let a=0,b=t.length-1;
 while(b-a>1){let m=(a+b)>>1;if(t[m][0]<=x)a=m;else b=m}
 return t[a][j]+(t[b][j]-t[a][j])*(x-t[a][0])/(t[b][0]-t[a][0]);
}
function optical(p){
 const key=devices[p.type].mat,m=materials[key],nm=p.lambda,photon=h*c/(nm*1e-9),ev=photon/q;
 const table=root.OpticalData;
 let t=key==="si"?(nm<=1450?table.green:table.li):key==="gaas"?(nm<=840?table.jellison:table.adachi):table.kawa;
 const n=interpolate(t,nm),k=ev<m.gap&&key!=="si"?0:interpolate(t,nm,2);
 const alpha=p.alpha<0?4*pi*k/(nm*1e-9):p.alpha*100;
 // Anchor values are surrogates, never an interpolation across different materials.
 const beta0=key==="si"?(nm<850?0:interpolate([[850,1.5],[1064,1.5],[1300,.8],[1550,.8]],nm)):
   key==="gan"?(nm>=550&&nm<=700?interpolate([[550,2.9],[700,1]],nm):0):(nm>=870?15:0);
 const beta=(2*ev>=m.gap?(p.beta<0?beta0:p.beta):0)*1e-11;
 const R=p.reflect>=0?p.reflect:(sq(n-1)+k*k)/(sq(n+1)+k*k);
 const waist=p.focusMode==="waist"?p.waist*1e-6:p.m2*nm*1e-9/(pi*p.na);
 const zr=pi*n*waist**2/(p.m2*nm*1e-9),na=p.m2*nm*1e-9/(pi*waist);
 const radius=z=>waist*Math.hypot(1,(z-p.focus*1e-6)/zr);
 return {key,m,n,k,photon,ev,alpha,beta,R,waist,zr,na,radius,eff:p.trans*(1-R)};
}
function spatial(p,u){
 const a=2*u*u;
 switch(p.shape){
 case "gauss":return Math.exp(-a);
 case "ring":return a*Math.exp(1-a);
 case "flat":return u<=1?1:0;
 case "inverse":return u<=1?-Math.expm1(-a)/(-Math.expm1(-2)):0;
 case "super":return Math.exp(-2*u**(2*p.order));
 }
}
function temporal(p,x){
 switch(p.pulse){
 case "gauss":return Math.exp(-4*Math.LN2*x*x);
 case "rect":return Math.abs(x)<=.5?1:0;
 case "sech":return 1/Math.cosh(2*Math.acosh(Math.SQRT2)*x)**2;
 case "satellite":return Math.exp(-4*Math.LN2*x*x)+p.satContrast*Math.exp(-4*Math.LN2*((x*p.width-p.satDelay)/p.satWidth)**2);
 case "double":return (Math.exp(-4*Math.LN2*(x-p.separation/2)**2)+Math.exp(-4*Math.LN2*(x+p.separation/2)**2))/2;
 }
}
function beam(p){
 if(p.pulse==="pair")return root.PulsePair.beam(p);
 const o=optical(p),window=p.frontModel==="kinetic"&&p.propagation==="wave"?p.waveWindow:1,uMax=window*({gauss:p.propagation==="wave"?4.5:2.8,ring:3,flat:1,inverse:1,super:1.7})[p.shape];
 const extent=({rect:.5,gauss:2.5,sech:5,satellite:Math.max(2.5,(Math.abs(p.satDelay)+2.5*p.satWidth)/p.width),double:2.5+p.separation/2})[p.pulse];
 const dr=uMax/1000;let area=0,duration=0,tmax=0;
 for(let j=0;j<1000;j++){
   const u=(j+.5)*dr;area+=2*pi*u*spatial(p,u)*dr;
   const val=temporal(p,-extent+2*extent*(j+.5)/1000);
   duration+=val;tmax=Math.max(tmax,val);
 }
 tmax=p.pulse==="double"?Math.max(tmax,temporal(p,0)):1;
 duration*=2*extent*p.width*1e-12/(1000*tmax);
 if(p.pulse==="satellite"){
   // Normalize both components to one incident energy, even for disparate scales.
   tmax=0;
   for(let j=-512;j<=512;j++){
    tmax=Math.max(tmax,temporal(p,j/256),temporal(p,(p.satDelay+p.satWidth*j/256)/p.width));
   }
   duration=Math.sqrt(pi/(4*Math.LN2))*(p.width+p.satContrast*p.satWidth)*1e-12/tmax;
 }
 const area0=area*o.waist*o.waist;
 const energy=({energy:p.energy*1e-9,peak:p.peakPower*duration,average:p.avgPower*1e-3/(p.rep*1e6),fluence:p.fluence*1e4*area0})[p.input];
 const peak=energy/duration,I=peak/area0;
 return {...o,energy,peak,I,area,area0,avg:energy*p.rep*1e6,F:energy/area0,F0:energy/(area*o.radius(0)**2),duration,extent,uMax,tmax};
}
// Symmetric arctangent clustering near geometrical discontinuities, the focus and free surfaces.
function gridFromMetric(length,n,features,cuts){
 const points=[0,length,...cuts.filter(x=>x>0&&x<length)];
 const F=x=>x/length+features.reduce((v,[z,s,w])=>v+w*(Math.atan((x-z)/s)-Math.atan(-z/s))/pi,0);
 const total=F(length);
 for(let i=1;i<n;i++){
   let l=0,r=length;
   for(let j=0;j<38;j++){let m=(l+r)/2;if(F(m)<total*i/n)l=m;else r=m}
   const x=(l+r)/2;
   if(!points.some(cut=>Math.abs(x-cut)<Math.min(.08*length/n,1e-10)))points.push(x);
 }
 return Float64Array.from([...new Set(points)].sort((a,b)=>a-b).filter((v,i,a)=>i===0||v-a[i-1]>1e-14));
}
// Exact intersection of two disks used for lateral averaging over a circular probe.
function intersection(r,R,d){
 if(d>=r+R)return 0;
 if(d<=Math.abs(r-R))return pi*sq(Math.min(r,R));
 return r*r*Math.acos(clip((d*d+r*r-R*R)/(2*d*r),-1,1))+R*R*Math.acos(clip((d*d+R*R-r*r)/(2*d*R),-1,1))
   -.5*Math.sqrt(Math.max(0,(-d+r+R)*(d+r-R)*(d-r+R)*(d+r+R)));
}
function mesh(p,b,marks){
 const depth=p.depth*1e-6, soi=p.type==="mos"&&p.stack==="soi",het=["gan","gaas"].includes(p.type);
 const front=het?p.barrier*1e-9:0,back=soi?p.film*1e-9:depth,bottom=soi?back+p.box*1e-9:depth;
 const swap=z=>p.source==="back"?depth-z:z;
 const s=swap(front),gdep=p.gateDepth*1e-9,f=p.focus*1e-6;
 const features=[[0,Math.max(3e-9,Math.min(1/(b.alpha||1),depth/5)),.44],[f,Math.max(1e-9,b.zr*.65),.9],[s,gdep*2,.76],[depth,depth*.04,.17]];
 const b2=b.pair?optical(root.PulsePair.second(p)):null;
 if(b2&&p.focusB!==p.focus)features.push([p.focusB*1e-6,Math.max(1e-9,b2.zr*.65),.9]);
 if(p.damage==="manual")features.push([swap(p.manualZ*1e-6),p.manualSigma*1.5e-6,.95]);
 if(soi)features.push([swap(back),Math.max(2e-9,back*.5),.38]);
 const cuts=[front,back,bottom,Math.min(back,front+p.photoDepth*1e-6),Math.min(front+gdep,back)];
 if(p.type==="igbt")cuts.push(p.driftStart*1e-6);
 if(p.type==="igbt"&&p.solver==="fv"){
   const t=p.driftStart,stop=p.depth-p.fsWidth,n=[56,116,224][p.quality-1];
   if(p.damage==="addedRate"){
     for(let i=0;i<=8*p.quality;i++)cuts.push((p.layerStart+p.layerThickness*i/(8*p.quality))*1e-6);
   }
   // Cosine spacing resolves the absorbing emitter and the n-/n+ transition.
   for(let i=1;i<=n;i++)cuts.push((t+.5*(stop-t)*(1-Math.cos(pi*i/n)))*1e-6);
   if(p.fsWidth)for(let i=1;i<n/4;i++)cuts.push((stop+.5*p.fsWidth*(1-Math.cos(pi*i*4/n)))*1e-6);
 }
 if(p.damage==="measured"){
   // Refine around a measured maximum, keep physical discontinuities on faces.
   const im=p.profile.reduce((i,a,j)=>a[1]>p.profile[i][1]?j:i,0),x=p.profile[im][0];
   const sigma=Math.max(.0005,Math.min(x-(p.profile[im-1]?.[0]??-Infinity),(p.profile[im+1]?.[0]??Infinity)-x));
   features.push([swap(x*1e-6),sigma*1e-6,1]);
   if(p.profile.length<=80)for(const v of p.profile)cuts.push(v[0]*1e-6);
   else cuts.push(p.profile[0][0]*1e-6,p.profile.at(-1)[0]*1e-6);
 }
 const factor=[.62,1,1.6][p.quality-1];
 if(p.propagation==="wave"){
   const lo=Math.atan(-f/b.zr),hi=Math.atan((depth-f)/b.zr),n=Math.ceil((hi-lo)*32*factor);
   for(let j=1;j<n;j++)cuts.push(swap(f+b.zr*Math.tan(lo+(hi-lo)*j/n)));
 }
 if(b2&&p.propagation==="wave"){
   const z=p.focusB*1e-6,lo=Math.atan(-z/b2.zr),hi=Math.atan((depth-z)/b2.zr);
   const count=Math.ceil((hi-lo)*32*factor);
   for(let j=1;j<count;j++)cuts.push(swap(z+b2.zr*Math.tan(lo+(hi-lo)*j/count)));
 }
 if(marks?.annealCuts)for(const u of marks.annealCuts)cuts.push(u*1e-6);
 let Z=gridFromMetric(depth,Math.round((b2?140:104)*factor),features,cuts.map(swap));
 // Dedicated nested hierarchy for a homogeneous, single-pulse Si slab.
 const nested=marks?.solidMesh;
 if(nested)Z=nested.z;
 const kinetic=b2&&p.frontModel==="kinetic";
 const pump=kinetic&&p.emWave==="causal"?root.CausalPump.layout(p,b,Z,marks):null;
 if(pump)Z=pump.Z;
 if(kinetic&&!pump&&p.gridZ>1){
   const nested=[Z[0]];
   for(let i=1;i<Z.length;i++){
     const a=Z[i-1],d=Z[i]-a,z=a+d/2;
     const nearFocus=Math.abs(z-f)<12*b.zr||Math.abs(z-p.focusB*1e-6)<12*b2.zr;
     const parts=nearFocus?p.gridZ:1;
     for(let j=1;j<parts;j++)nested.push(a+d*j/parts);
     nested.push(Z[i]);
   }
   Z=Float64Array.from(nested);
 }
 const radialFactor=kinetic?p.gridR:marks?.annealRadial??1;
 const fullRadial=pump&&p.fullPump?root.CausalPump.fullRings(p,b):null;
 const fullR=fullRadial?.edges;
 const plane=marks?.annealPlane===true;
 const nz=Z.length-1, nr=plane?1:nested?nested.nr:fullR?fullR.length-1:Math.round((p.propagation==="wave"?62:44)*factor)*radialFactor;
 const rays=plane?1:nested?nested.rays:Math.round((p.propagation==="wave"?70:44)*factor)*radialFactor;
 if(pump)root.CausalPump.guardQueue(pump,nr,p.vectorPump);
 const maxW=Math.max(b.radius(0),b.radius(depth),b2?.radius(0)||0,b2?.radius(depth)||0);
 const rmax=plane?b.waist/Math.SQRT2:fullR?fullR.at(-1):pump?p.pumpRadius*1e-6:Math.max(b.uMax*maxW*1.001,4*Math.max(b.waist,b2?.waist||0),Math.sqrt(4*p.K/(p.Cvol*1e6)*(p.tail+2*b.extent*p.width)*1e-12)*2);
 const R=vec(nr+1),area=vec(nr),radius=vec(nr),fraction=vec(nr);
 const shape=Math.asinh(rmax/(Math.min(b.waist,b2?.waist??Infinity)*(nested?.stretch??1.2)));
 const aperture=p.activeR*1e-6,off=p.offset*1e-6;
 for(let j=0;j<=nr;j++){
   R[j]=fullR?fullR[j]:rmax*Math.sinh(shape*j/nr)/Math.sinh(shape);
   if(!j)continue;
   area[j-1]=pi*(R[j]**2-R[j-1]**2);radius[j-1]=(R[j]+R[j-1])/2;
   fraction[j-1]=clip((intersection(R[j],aperture,off)-intersection(R[j-1],aperture,off))/(pi*aperture**2),0,1);
 }
 const z=vec(nz),x=vec(nz),dz=vec(nz),K=vec(nz),cv=vec(nz),diff=vec(nz),gate=vec(nz),active=vec(nz),read=vec(nz),media=[],volume=vec(nz*nr);
 let norm=0,readDepth=0;
 for(let i=0;i<nz;i++){
   dz[i]=Z[i+1]-Z[i];z[i]=.5*(Z[i]+Z[i+1]);x[i]=swap(z[i]);
   const oxide=soi&&x[i]>back&&x[i]<bottom, barrier=het&&x[i]<front;
   const sensitive=x[i]>=front&&x[i]<back;
   media.push(oxide?"SiO₂":barrier?(p.type==="gan"?"AlGaN":"AlGaAs"):b.m.name);
   active[i]=oxide||barrier?0:1;
   K[i]=oxide?1.4:p.K;cv[i]=oxide?1.55e6:p.Cvol*1e6;diff[i]=active[i]*p.D*1e-4;
   if(sensitive){
     const u=Math.max(0,x[i]-.5*dz[i]-front);
     gate[i]=Math.exp(-u/gdep)*(-Math.expm1(-dz[i]/gdep));norm+=gate[i];
     if(fullR){read[i]=Math.max(0,Math.min(x[i]+.5*dz[i],front+p.photoDepth*1e-6)-Math.max(front,x[i]-.5*dz[i]));readDepth+=read[i]}
     else if(x[i]<front+p.photoDepth*1e-6){read[i]=dz[i];readDepth+=dz[i]}
   }
   for(let j=0;j<nr;j++)volume[i*nr+j]=area[j]*dz[i];
 }
 if(norm===0||readDepth===0)throw Error("Электрически активная область не разрешена сеткой.");
 for(let i=0;i<nz;i++)gate[i]/=norm;
 return {R,Z,nz,nr,rays,depth,rmax,pump,fullRadial,k:nz*nr,z,x,dz,radius,area,volume,fraction,media,K,cv,diff,gate,active,read,readDepth,front,back,swap};
}

// Conservative remap between diverging ray tubes and a fixed cylindrical grid.
// A tube carries power, its cross section is recomputed at the centre of each slab.
function radialWeights(g,b,p){
 const {rays}=g,du=b.uMax/rays,prob=vec(rays);
 let total=0;
 for(let a=0;a<rays;a++){
   // Four point composite midpoint quadrature reduces bias on the symmetry axis.
   for(let j=0;j<4;j++){const u=(a+(j+.5)/4)*du;prob[a]+=u*spatial(p,u)}
   total+=prob[a];
 }
 for(let a=0;a<rays;a++)prob[a]/=total;
 return prob;
}
function rayGeometry(g,b,p){
 const {nr,nz,rays,R,z}=g,du=b.uMax/rays,prob=radialWeights(g,b,p),layers=[];
 for(let i=0;i<nz;i++){
   const w=nr===1?R[1]:b.radius(z[i])*du,links=[],starts=new Int32Array(rays+1),area=vec(rays);
   let j=0;
   for(let a=0;a<rays;a++){
     const ri=a*w,ro=(a+1)*w;
     area[a]=pi*(ro*ro-ri*ri);
     starts[a]=links.length;
     while(j<nr-1&&R[j+1]<=ri)j++;
     for(let k=j;k<nr&&R[k]<ro;k++){
       const common=pi*(sq(Math.min(ro,R[k+1]))-sq(Math.max(ri,R[k])));
       if(common>0)links.push(i*nr+k,common/area[a]);
     }
   }
   starts[rays]=links.length;
   layers.push({links:new Float64Array(links),starts,area});
 }
 return {prob,layers};
}
// Exact local integration of dI/dz = -a I - b I^2 over a slab at fixed beam area.
function attenuation(I,a,b,d){
 if(I<=0)return [0,0,0];
 const x=a*d,u=x>0?-Math.expm1(-x):0,y=b*I*(x>1e-10?u/a:d*(1-x/2));
 const removed=I*((u+y)/(1+y));
 const linear=I*u*(y<1e-6?1-y/2+y*y/3:Math.log1p(y)/y);
 return [I-removed,Math.min(removed,linear),Math.max(0,removed-linear)];
}
function timeline(p,b,resolution=1){
 if(b.pair)return root.PulsePair.timeline(p,b);
 const extent=b.extent*p.width,end=extent+p.tail,scale=resolution*[.6,1,1.8][p.quality-1];
 const t0=p.pulse==="rect"?-2*extent:-extent;
 const set=new Set([t0,-extent,0,extent,end]);
 if(p.delay>=t0&&p.delay<=end)set.add(p.delay);
 const intervals=Math.ceil(Math.max(p.pulse==="rect"?38:32*b.extent, Math.min(850, 2*extent/40))*scale);
 if(p.pulse==="satellite"){
   const n=Math.ceil(44*scale);
   for(const [center,width] of [[0,p.width],[p.satDelay,p.satWidth]]){
    for(let i=-n;i<=n;i++)set.add(center+2.5*width*i/n);
    for(let z=2.5*width;z<2*extent;z*=1+.15/scale)for(const t of [center-z,center+z])if(Math.abs(t)<extent)set.add(t);
   }
 }else for(let j=1;j<intervals;j++)set.add(-extent+2*extent*j/intervals);
 if(p.pulse==="rect"){
   for(let j=1;j<6;j++)set.add(t0+extent*j/6);
   // Resolve the start of a long top hat without thousands of identical time slabs.
   for(let v=Math.min(.025,p.width/40);v<p.width/intervals*2;v*=1+.22/scale)set.add(-extent+v);
 }
 let delta=Math.min(p.width/40,p.ep/8,.12)/scale;
 for(let x=extent+delta;x<end;x+=delta){set.add(x);delta*=1+.16/scale}
 const ts=Array.from(set).sort((a,b)=>a-b).filter((x,i,a)=>i===0||x-a[i-1]>1e-10);
 const pulse=ts.map((t,i)=>!i?0:temporal(p,(t+ts[i-1])/(2*p.width))/b.tmax);
 const integral=pulse.reduce((s,v,i)=>i?s+v*(ts[i]-ts[i-1])*1e-12:0,0);
 return {ts,pulse,integral};
}
// Precompute face conductances divided by local storage. Both directions use
// exactly the same face conductance. Insulating material blocks pair diffusion.
function operator(g,heat,p){
 const {nr,nz,k,dz,R,area,radius,cv}=g,coef=heat?g.K:g.diff;
 const low=vec(k),high=vec(k),left=vec(k),right=vec(k),sink=vec(nz);
 for(let i=0;i<nz;i++){
   const capacity=heat?cv[i]:1;
   if(heat&&p.heatSink>0&&i===(p.source==="front"?nz-1:0)){
     sink[i]=1/(1/(p.heatSink*1e6)+.5*dz[i]/coef[i])/(capacity*dz[i]);
   }
   for(let j=0;j<nr;j++){
     let a=i*nr+j;
     if(i+1<nz&&coef[i]*coef[i+1]>0){
       const face=2/(dz[i]/coef[i]+dz[i+1]/coef[i+1]);
       high[a]=face/dz[i]/capacity;
       low[a+nr]=face/dz[i+1]/(heat?cv[i+1]:1);
     }
     if(j+1<nr){
       const face=coef[i]/capacity*2*pi*R[j+1]/(radius[j+1]-radius[j]);
       right[a]=face/area[j];left[a+1]=face/area[j+1];
     }
   }
 }
 return {low,high,left,right,sink};
}
function transport(v,g,A,dt,tmp){
 const {nr,nz,k}=g,{low,high,left,right,sink}=A;
 // Two backward-Euler fractional steps (radial, then axial).
 for(let i=0;i<k;i++){
   const m=dt*left[i],n=dt*right[i],inv=1/(1+m+n-(m?m*tmp[i-1]:0));
   tmp[i]=n*inv;v[i]=(v[i]+(m?m*v[i-1]:0))*inv;
 }
 for(let i=k-2;i>=0;i--)v[i]+=tmp[i]*v[i+1];
 for(let i=0;i<k;i++){
   const m=dt*low[i],n=dt*high[i],inv=1/(1+m+n+dt*sink[(i/nr)|0]-(m?m*tmp[i-nr]:0));
   tmp[i]=n*inv;v[i]=(v[i]+(m?m*v[i-nr]:0))*inv;
 }
 for(let i=k-nr-1;i>=0;i--)v[i]+=tmp[i]*v[i+nr];
}
// Solve n + dt(A n + B n² + C n³)=n_initial. Start from the smallest
// upper bound obtained by keeping only one positive monomial.
function recombine(n,a,b,c){
 if(n===0)return 0;
 let x=n/(1+a);
 if(b*x>1)x=Math.min(x,Math.sqrt(n/b));
 if(c*x*x>1)x=Math.min(x,Math.cbrt(n/c));
 for(let k=0;k<12;k++){
   const u=b*x,v=c*x*x;
   const y=(n+x*(u+2*v))/(1+a+2*u+3*v);
   if(Math.abs(y-x)<=1e-11*n/(1+a))return Math.min(n,y);
   x=y;
 }
 return Math.min(n,x);
}
function locate(edges,x){
 let lo=0,hi=edges.length-1;
 while(hi-lo>1){let m=(hi+lo)>>1;if(edges[m]>x)hi=m;else lo=m}
 return lo;
}
function maximum(v){let best=0;for(let i=1;i<v.length;i++)if(v[i]>v[best])best=i;return best}
function average(g,data,i){
 let val=0;
 for(let j=0;j<g.nr;j++)val+=g.fraction[j]*data[i*g.nr+j];
 return val;
}
function averaged(g,data){return Array.from(g.z,(_,i)=>average(g,data,i))}
function sumVolume(g,data,storage=false){
 let a=0;for(let i=0;i<g.k;i++)a+=g.volume[i]*data[i]*(storage?g.cv[(i/g.nr)|0]:1);
 return a;
}
function exposed(h,p){
 if(h<=0)return 0;
 const formed=-Math.expm1(-h),ret=p.retention;
 // Last pulse is read before the next inter-pulse recovery.
 if(p.pulses===1||ret===0)return formed;
 const u=Math.log(ret)-h;
 return clip(formed*(-Math.expm1(u*p.pulses))/(-Math.expm1(u)),0,1);
}
function measuredAt(points,x){
 if(points.length<2||x<points[0][0]||x>points.at(-1)[0])return 0;
 return interpolate(points,x);
}
function defect(p,U,hazard,x){
 switch(p.damage){
 case "manual":return p.manualN*Math.exp(-.5*sq((x-p.manualZ)/p.manualSigma));
 case "measured":return measuredAt(p.profile,x);
 case "dose":return p.ceiling*exposed(Math.pow(U/p.Us,p.exponent),p);
 case "thermal":return p.ceiling*exposed(hazard,p);
 default:return 0;
 }
}
function peakZone(g,data){
 const ix=maximum(data), iz=Math.floor(ix/g.nr),ir=ix%g.nr,peak=data[ix];
 if(peak<=0)return {peak:0,z:null,r:null,from:null,to:null,span:null,centroid:null,index:ix};
 // FWHM of the connected component on the vertical line through the global maximum.
 let a=iz,b=iz;
 while(a>0&&data[(a-1)*g.nr+ir]>=peak/2)a--;
 while(b<g.nz-1&&data[(b+1)*g.nr+ir]>=peak/2)b++;
 let mom=0,total=0;
 for(let i=0;i<g.nz;i++){const weight=data[i*g.nr+ir]*g.dz[i];total+=weight;mom+=weight*g.z[i]}
 return {peak,z:g.z[iz]*1e6,r:g.radius[ir]*1e6,from:g.Z[a]*1e6,to:g.Z[b+1]*1e6,span:(g.Z[b+1]-g.Z[a])*1e6,centroid:mom/total*1e6,index:ix};
}
function simulate(p,marks,progress,solidFactory=null){
 if(marks?.annealPlane&&(!solidFactory||p.propagation!=="rays"))throw Error("Плоская волна доступна только в проверке нагрева.");
 if(marks?.solidMesh&&!solidFactory)throw Error("Нужна тепловая модель однородного Si.");
 validate(p,marks?.annealPlane===true);
 const b=beam(p),g=mesh(p,b,marks),geometry=b.pair?{}:rayGeometry(g,b,p),time=timeline(p,b,marks?.annealTime);
 const {pulse,ts,integral}=time,dual=b.pair?(g.pump?root.CausalPump.make(p,b,g,time):root.PulsePair.make(p,b,g,time)):null;
 const wang=dual&&p.pairLaw==="wang";
 const {nr,nz,k,rays,dz,volume,cv}=g, {layers,prob}=geometry;
 const pairOp=operator(g,false,p),heatOp=operator(g,true,p);
 if(solidFactory&&(dual||p.type!=="igbt"||p.heatSink!==0))throw Error("Тепловой расчёт пассивации требует одиночного импульса в Si без внешнего стока.");
 const solid=solidFactory?.(p,b,g,time,heatOp);
 const thermal=dual&&["heat","coupled","kinetic"].includes(p.frontModel)?root.SiFront.thermal(p,g,heatOp):null;
 const kinetic=thermal&&p.frontModel==="kinetic"?root.Kinetics.bath(p,g,thermal):null;
 const recorder=kinetic&&!g.pump?root.Kinetics.recorder(p,b,g):null;
 const heat=vec(k),hot=vec(k),n=vec(k),nMax=vec(k),tMax=vec(k),absorbed=vec(k),pairs=vec(k),
       hazard=vec(k),tmp=vec(k),deltaU=vec(k),deltaN=vec(k),light=vec(rays),F=vec(k),trap=vec(k);
 const coeffB=p.B*1e-6, coeffC=p.auger*1e-12, A=1/(p.tau*1e-9),cool=p.ep*1e-12;
 const Eg=b.alpha>0?Math.min(b.photon,b.m.gap*q):b.m.gap*q,signal=[],EA=p.activation*q/kB,baseActivation=Math.exp(-EA/p.T0);
 let one=0,two=0,passive=0,transmitted=0,escaped=0,outHeat=0,lossN=0,generated=0;
 let extraReflection=0;
 const probe=locate(g.Z,p.probeZ*1e-6)*nr+locate(g.R,p.probeR*1e-6);
 const probeIn=p.probeR*1e-6<=g.rmax,initial={t:ts[0],power:0,T:p.T0,Tmax:p.T0,N:0,Nmax:0,Ntotal:0,hot:0,
   Tch:p.T0,ng:0,nsheet:0,filled:0,emitted:0,sink:0,light:0,stored:0,lattice:0};
 const advanced=p.type==="mos"&&p.mosModel==="poisson";
 const collect=advanced?root.MosPhysics.collectionWeights(p,g):null;
 const wave=!dual&&p.propagation==="wave"?root.Wave.lens(p,b,g):null;
 const phase=dual?.phase??{kerr:0,drude:0,wave:wave?.stats};
 const waveNumber=2*pi/(p.lambda*1e-9),mReduced=1/(1/.26+1/.39)*9.1093837e-31;
 const drudeFactor=q*q/(2*b.n*e0*(waveNumber*c)**2*mReduced);
 initial.injected=0;
 if(dual)Object.assign(initial,{powerA:0,powerB:0,pairsA:0,pairsB:0});
 if(thermal)Object.assign(initial,{volume_um3:0,liquidPeak:0});
 if(dual&&p.frontModel!=="off")Object.assign(initial,{returnA:0,returnB:0});
 if(kinetic)Object.assign(initial,{amorphous_um3:0,unresolved_um3:0,frontSpeed:0});
 recorder?.record(ts[0],n,thermal?.liquid);
 signal.push(initial);
 for(let s=1;s<ts.length;s++){
   if(progress&&g.pump&&(s%24===0||s===ts.length-1)){
     const opticalEnd=b.pair.right+2*(g.pump.right-g.pump.left)*b.n/c*1e12;
     progress(ts[s]>=opticalEnd?null:clip((ts[s]-ts[0])/(opticalEnd-ts[0]),0,1));
   }
   const dt=(ts[s]-ts[s-1])*1e-12, input=dual?time.A[s]+time.B[s]:b.energy*pulse[s]/integral;
   let kerrPhase=0,drudePhase=0,injected=0;
   deltaN.fill(0);deltaU.fill(0);
   if(dual){
     const add=dual.step(s,dt,n,deltaN,deltaU,F,thermal?.liquid);
     one+=add.one;two+=add.two;passive+=add.passive;
     generated+=add.generated;transmitted+=add.transmitted;
   }else if(input>0){
     for(let j=0;j<rays;j++)light[j]=prob[j]*input*b.eff;
     if(wave)wave.start(light);
     for(let i=0;i<nz;i++){
       if(wave)wave.half(i,light);
       const {links,starts,area}=layers[i];
       for(let j=0;j<rays;j++){
         let P=light[j];if(P<=0)continue;
         const start=starts[j],stop=starts[j+1];
         let band=b.alpha,entry=1;
         if(solid?.optics&&g.active[i]){
           let dT=0;
           for(let l=start;l<stop;l+=2)dT+=heat[links[l]]*links[l+1];
           const mult=solid.optics.ratio(p.T0+dT);
           band*=mult;
           if(i===0){
             const r=solid.optics.reflect(p.T0+dT,mult),adjusted=P*(1-r)/(1-b.R);
             entry=adjusted/P;
             extraReflection+=(P-adjusted)*dt;P=adjusted;
           }
         }
         const I=P/area[j];
         let nBar=0;
         if(wave||p.fca>0||j===0)for(let l=start;l<stop;l+=2)nBar+=n[links[l]]*links[l+1];
         if(j===0&&b.key==="si"&&g.active[i]){
           kerrPhase+=waveNumber*p.kerr*1e-4*I*dz[i];
           drudePhase+=waveNumber*drudeFactor*nBar*dz[i];
         }
         const parasitic=p.parasitic*100+p.fca*1e-4*nBar;
         const alpha=g.active[i]?(band+parasitic):0,beta=g.active[i]?b.beta:0;
         const [exit,lin,tpa]=attenuation(I,alpha,beta,dz[i]);
         if(wave)wave.update(j,entry*(exit/I),g.active[i]?waveNumber*dz[i]*(p.kerr*1e-4*(I+exit)/2-drudeFactor*nBar):0);
         light[j]=exit*area[j];
         const dE=area[j]*dt,eg=alpha>0?lin*dE*band/alpha:0,ee=tpa*dE,ep=lin*dE-eg;
         one+=eg;two+=ee;passive+=ep;
         const created=(eg+.5*ee)/b.photon,du=(lin+tpa)*dE;
         generated+=created;
         for(let l=start;l<stop;l+=2){
           const a=links[l],part=links[l+1]/volume[a];
           deltaN[a]+=created*part;
           deltaU[a]+=du*part;
           // Cell mean entry fluence. The peak intensity is normalized after summing annuli.
           F[a]+=P*dt*dz[i]*part;
         }
       }
       if(wave)wave.half(i,light);
     }
     for(let j=0;j<rays;j++)transmitted+=light[j]*dt;
   }
   phase.kerr=Math.max(phase.kerr,kerrPhase);phase.drude=Math.max(phase.drude,drudePhase);
   const e=Math.exp(-dt/cool),hotShare=-Math.expm1(-dt/cool)*cool/dt;
   for(let a=0;a<k;a++){
     const iz=(a/nr)|0, incoming=n[a]+deltaN[a],after=wang?root.PulsePair.decay(n[a],deltaN[a],dt,p.gammaPair*1e-6):recombine(incoming,A*dt,coeffB*dt,coeffC*dt);
     if(dual)dual.tags[a]=incoming?(dual.tags[a]+dual.birthA[a])*after/incoming:0;
     if(collect)injected+=collect[a]*deltaN[a]*volume[a];
     const recombined=incoming-after;
     const rad=wang?0:Math.min(recombined,coeffB*after*after*dt)*p.radEscape;
     const excitation=Math.max(0,deltaU[a]-Eg*deltaN[a]);
     if(kinetic){
       kinetic.source[a]=excitation;
       thermal.H[a]+=(recombined-rad)*Eg;
     }else{
       const next=hot[a]*e+excitation*hotShare;
       const release=hot[a]+excitation-next+(recombined-rad)*Eg;
       if(thermal)thermal.H[a]+=release;
       else if(solid)solid.H[a]+=release;
       else heat[a]+=release/cv[iz];
       hot[a]=next;
     }
     absorbed[a]+=deltaU[a];pairs[a]+=deltaN[a];n[a]=after;
     escaped+=rad*Eg*volume[a];lossN+=recombined*volume[a];
   }
   if(p.D>0){
     transport(n,g,pairOp,dt,tmp);
     if(dual)transport(dual.tags,g,pairOp,dt,tmp);
   }
   if(kinetic)kinetic.exchange(hot,n,dt,e,hotShare,cool);
   const change=thermal?thermal.advance(dt,heat,ts[s]):null;
   if(kinetic)Object.assign(change,kinetic.advance(dt,heat));
   recorder?.record(ts[s],n,thermal?.liquid);
   if(solid)solid.advance(heat,dt,ts[s],n,pairs);
   else if(!thermal)transport(heat,g,heatOp,dt,tmp);
   let countA=0,ng=0,Tch=0,nsheet=0,filled=0,TP=0,NP=0,count=0,lattice=0,nonthermal=0;
   for(let i=0;i<nz;i++){
     let ni=0,ti=0,fi=0;
     for(let j=0;j<nr;j++){
       const a=i*nr+j,temp=heat[a],density=n[a];
       if(temp>tMax[a])tMax[a]=temp;
       if(density>nMax[a])nMax[a]=density;
       TP=Math.max(TP,temp);NP=Math.max(NP,density);
       if(temp>0)hazard[a]+=p.freq*dt*Math.max(0,Math.exp(-EA/(temp+p.T0))-baseActivation);
       const capt=p.capture*1e-4*p.thvel*.01*density,rate=capt+1e12/p.emit;
       trap[a]+=(capt/rate-trap[a])*(-Math.expm1(-dt*rate));
       if(dual)countA+=dual.tags[a]*volume[a];
       ni+=density*g.fraction[j];ti+=temp*g.fraction[j];fi+=trap[a]*g.fraction[j];
       count+=density*volume[a];lattice+=thermal?thermal.H[a]*volume[a]:solid?solid.H[a]*volume[a]:temp*volume[a]*cv[i];nonthermal+=hot[a]*volume[a];
       outHeat+=dt*heatOp.sink[i]*temp*cv[i]*volume[a];
     }
     ng+=ni*g.gate[i];Tch+=ti*g.gate[i];filled+=fi*g.gate[i];nsheet+=ni*g.read[i];
   }
   signal.push({t:ts[s],power:input,injected,T:p.T0+(probeIn?heat[probe]:0),Tmax:p.T0+TP,N:probeIn?n[probe]*1e-6:0,Nmax:NP*1e-6,
    ...change,...(dual&&p.frontModel!=="off"?dual.returned():{}),
    ...(dual?{powerA:time.A[s],powerB:time.B[s],pairsA:countA,pairsB:Math.max(0,count-countA)}:{}),
    Ntotal:count,Tch:p.T0+Tch,ng:ng*1e-6,nsheet:nsheet*1e-4,filled,emitted:escaped*1e9,sink:outHeat*1e9,
    hot:nonthermal*1e9,light:pulse[s],stored:count*Eg*1e9,lattice:lattice*1e9});
 }
 const Nt=vec(k);
 // Average piecewise-linear data exactly over each axial cell to conserve the supplied sheet.
 const measured=vec(nz);
 if(p.damage==="measured"){
   for(let i=0;i<nz;i++){
     const x=g.x[i]*1e6,d=g.dz[i]*1e6;
     for(let j=1;j<p.profile.length;j++){
       const [x0,n0]=p.profile[j-1],[x1,n1]=p.profile[j];
       const l=Math.max(x-d/2,x0),u=Math.min(x+d/2,x1);
       if(u>l)measured[i]+=(u-l)/d*(n0+(n1-n0)*((l+u)/2-x0)/(x1-x0));
     }
   }
 }
 for(let a=0;a<k;a++){
   const i=(a/nr)|0;
   absorbed[a]*=1e-6;nMax[a]*=1e-6;pairs[a]*=1e-6;F[a]*=1e-4;
   if(g.active[i])Nt[a]=p.damage==="yield"?(p.ceiling?p.ceiling*exposed(p.stableYield*pairs[a]/p.ceiling,p):0):p.damage==="measured"?measured[i]:defect(p,absorbed[a],hazard[a],g.x[i]*1e6);
 }
 const depth=averaged(g,Nt);
 if(advanced&&!["measured","manual"].includes(p.damage)){
   // Laterally average the active film over the physical gate footprint.
   const weights=root.MosPhysics.rectWeights(p,g);
   for(let i=0;i<nz;i++){depth[i]=0;for(let j=0;j<nr;j++)depth[i]+=weights[j]*Nt[i*nr+j]}
 }
 if(["measured","manual"].includes(p.damage))for(let i=0;i<nz;i++)depth[i]=Nt[i*nr];
 const U=one+two+passive,end=signal.at(-1),pair=dual?.finish(),fusion=thermal?.finish();
 const motion=kinetic?.finish(),em=recorder?.run();
 const check={
   optical:Math.abs(b.eff*b.energy-extraReflection-transmitted-U-(pair?.reflected||0)-(pair?.stored||0)-(pair?.radial||0)-(pair?.upstreamAbs||0))/Math.max(1e-40,b.eff*b.energy),
   thermal:Math.abs(U-(end.stored+end.lattice+end.hot+end.emitted+end.sink)*1e-9)/Math.max(1e-40,U),
   carriers:Math.abs(generated-lossN-end.Ntotal)/Math.max(1,generated)
 };

 if(solid)check.reflected_nJ=1e9*(b.energy*p.trans*b.R+extraReflection);
 if(pair){
   check.armA=pair.A.error;check.armB=pair.B.error;
   check.budgetAB=Math.abs(U-pair.A.absorbed-pair.B.absorbed)/Math.max(U,1e-40);
 }
 const field={absorbed,F,pairs,nMax,tMax,Nt};
 if(pair)Object.assign(field,{doseA:pair.energyA,doseB:pair.energyB,crossBA:pair.fromA,crossAB:pair.fromB});
 if(fusion)Object.assign(field,fusion.fields);
 if(motion){
   Object.assign(field,motion.fields);
   if(p.emWave==="causal")field.backShare=pair.backWave;
   else if(["two","iterated"].includes(p.emWave))field.backWave=pair.backWave;
   check.structure=motion.phaseError;
   if(em)check.em=em.residual;
 }
 const peaks=Object.fromEntries(Object.entries(field).map(([name,map])=>[name,peakZone(g,map)]));
 if(!Number.isFinite(end.Tmax+check.thermal+check.optical+check.carriers))throw Error("Численное переполнение. Проверьте величины и единицы входных параметров.");
 return {p,b,g,signal,phase,pair,fusion,motion,em,field,peaks,depth,check,probe,probeIn,absorbed:U,one,two,passive,transmitted,escaped,outHeat,lossN,generated};
}
root.Laser={q,h,c,e0,kB,pi,vec,sq,clip,materials,devices,defaults,preset,presetChanges,limits,enums,validate,interpolate,
 optical,beam,spatial,temporal,mesh,rayGeometry,radialWeights,attenuation,timeline,operator,transport,recombine,intersection,maximum,locate,average,averaged,sumVolume,exposed,defect,peakZone,simulate};
if(typeof module!=="undefined"){module.exports=root.Laser;require("./mos.js");require("./wave.js");require("./front.js");require("./kinetic.js");require("./causal.js");require("./prefocus.js");require("./pair.js")}
})(globalThis);
