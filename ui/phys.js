'use strict';
// Compact perfect-gas physics used by the mission game.  Every function mirrors a relation used in the MATLAB solver (+jet package),
// so a number seen in a level matches the number the full solver reports for the same inputs.
(function(root){
const G0=9.80665, Ru=8314.46;
const GAS={ 'Hot products, kerosene/O2 (generic)':{g:1.22,MW:24.5,T0:3500,coolant:{cp:2000,rho:800,mu:1.5e-3,k:0.12,Tin:290,lim:560,name:'kerosene'}},
            'Hot products, methane/O2 (generic)':{g:1.20,MW:21.5,T0:3500,coolant:{cp:3500,rho:420,mu:1.2e-4,k:0.19,Tin:120,lim:700,name:'liquid methane'}},
            'Hot products, hydrogen/O2 (generic)':{g:1.20,MW:13.5,T0:3000,coolant:{cp:14300,rho:70,mu:1.3e-5,k:0.10,Tin:40,lim:900,name:'liquid hydrogen'}}
};
const MAT={ 'Copper alloy':{k:300,rho:8900,Tlim:800,E:117e9,al:17e-6,nu:0.34,sy0:300e6,dsy:0.40e6},
            'Stainless steel 304':{k:20,rho:8000,Tlim:1100,E:193e9,al:17.3e-6,nu:0.29,sy0:215e6,dsy:0.15e6},
            'Inconel 718':{k:15,rho:8190,Tlim:1250,E:200e9,al:13e-6,nu:0.29,sy0:1000e6,dsy:0.35e6} };
const Rg=(MW)=>Ru/MW;
// ---- isentropic relations
const T0T=(M,g)=>1+(g-1)/2*M*M;
const p0p=(M,g)=>Math.pow(T0T(M,g),g/(g-1));
const AAs=(M,g)=>(1/M)*Math.pow(2/(g+1)*T0T(M,g),(g+1)/(2*(g-1)));
function MfromA(ar,g,sup){ if(ar<=1) return 1; let lo=sup?1:1e-4, hi=sup?30:1; for(let i=0;i<100;i++){ const m=(lo+hi)/2, f=AAs(m,g); if(sup?(f<ar):(f>ar)) lo=m; else hi=m; } return (lo+hi)/2; }
function MfromPR(pr,g){ return Math.sqrt(2/(g-1)*(Math.pow(pr,(g-1)/g)-1)); }
// ---- standard atmosphere (same segments as the app)
function isa(hkm){ const h=hkm*1000; let T,p; if(h<=11000){T=288.15-0.0065*h;p=101325*Math.pow(T/288.15,5.25588);} else if(h<=20000){T=216.65;p=22632.06*Math.exp(-9.80665*(h-11000)/(287.053*216.65));} else if(h<=32000){T=216.65+0.001*(h-20000);p=5474.89*Math.pow(T/216.65,-34.1632);} else {T=228.65+0.0028*(h-32000);p=868.019*Math.pow(T/228.65,-12.2011);} return {p,T,rho:p/(287.053*T),a:Math.sqrt(1.4*287.053*T)}; }
// ---- shocks
function normalShock(M1,g){ const M2=Math.sqrt((1+(g-1)/2*M1*M1)/(g*M1*M1-(g-1)/2)), pr=1+2*g/(g+1)*(M1*M1-1), rr=(g+1)*M1*M1/((g-1)*M1*M1+2), Tr=pr/rr;
  const p0r=Math.pow(((g+1)*M1*M1/((g-1)*M1*M1+2)),g/(g-1))*Math.pow((g+1)/(2*g*M1*M1-(g-1)),1/(g-1));
  return {M2,p:pr,rho:rr,T:Tr,p0:p0r,ds:Math.max(0,-Math.log(p0r))}; }
function thetaFromBeta(M,b,g){ return Math.atan(2/Math.tan(b)*(M*M*Math.sin(b)**2-1)/(M*M*(g+Math.cos(2*b))+2)); }
function obliqueShock(M1,theta,g){ // weak solution; theta in rad
  const mu=Math.asin(1/M1); let lo=mu+1e-6, hi=Math.PI/2-1e-6, bmax=lo, tmax=0; for(let i=0;i<400;i++){ const b=lo+(hi-lo)*i/399, t=thetaFromBeta(M1,b,g); if(t>tmax){tmax=t;bmax=b;} }
  if(theta>tmax) return {detached:true,thmax:tmax};
  let a=mu+1e-9,c=bmax; for(let i=0;i<100;i++){ const m=(a+c)/2; if(thetaFromBeta(M1,m,g)<theta) a=m; else c=m; } const beta=(a+c)/2; const Mn1=M1*Math.sin(beta); const ns=normalShock(Mn1,g);
  const M2=ns.M2/Math.sin(beta-theta); return {detached:false,beta,M2,p:ns.p,T:ns.T,rho:ns.rho,p0:ns.p0,thmax:tmax}; }
function PM(M,g){ const a=Math.sqrt((g+1)/(g-1)); return a*Math.atan(Math.sqrt((g-1)/(g+1)*(M*M-1)))-Math.atan(Math.sqrt(M*M-1)); }
// ---- Rayleigh flow (frictionless duct with heat addition)
const rayT0=(M,g)=>(g+1)*M*M*(2+(g-1)*M*M)/Math.pow(1+g*M*M,2);
const rayP=(M,g)=>(1+g)/(1+g*M*M);
const rayP0=(M,g)=>(1+g)/(1+g*M*M)*Math.pow(2/(g+1)*(1+(g-1)/2*M*M),g/(g-1));
function rayM2(M1,tr,g,sup){ // exit Mach after total-temperature ratio tr; null if thermally choked
  const t=rayT0(M1,g)*tr; if(t>1+1e-9) return null; let lo=sup?1:1e-4, hi=sup?40:1; for(let i=0;i<100;i++){ const m=(lo+hi)/2, f=rayT0(m,g); if(sup?(f>t):(f<t)) lo=m; else hi=m; } return (lo+hi)/2; }
// ---- Chapman-Jouguet detonation (same gas before and after); Q = q/(cp T1)
function cj(Q,g){ const f=M=>rayT0(M,g)-1/(1+Q/T0T(M,g)); let lo=1.0001, hi=80; if(f(lo)*f(hi)>0) return null; for(let i=0;i<200;i++){ const m=(lo+hi)/2; if(f(lo)*f(m)<=0) hi=m; else lo=m; }
  const M1=(lo+hi)/2, p=(1+g*M1*M1)/(1+g), rho=(g+1)*M1*M1/(1+g*M1*M1), T=p/rho; return {M1,p,rho,T,u2:1/rho*M1}; }
// ---- nozzle sizing (mirrors jet.size_nozzle)
function sizeNozzle(inp){ const G=GAS[inp.gas], g=G.g, R=Rg(G.MW), T0=inp.T0||G.T0, p0=inp.p0, pa=inp.pa, F=inp.F, alpha=inp.alpha==null?15:inp.alpha, type=inp.type||'conical', CR=inp.CR||4;
  let Me,eps,pe; if(inp.eps==null||inp.eps==='optimal'){ Me=MfromPR(p0/pa,g); eps=AAs(Me,g); pe=pa; } else { eps=inp.eps; Me=MfromA(eps,g,true); pe=p0/p0p(Me,g); }
  const Te=T0/T0T(Me,g), ue=Me*Math.sqrt(g*R*Te), lam=type==='conical'?(1+Math.cos(alpha*Math.PI/180))/2:1, pr=pe/p0;
  const CFm=Math.sqrt(2*g*g/(g-1)*Math.pow(2/(g+1),(g+1)/(g-1))*(1-Math.pow(pr,(g-1)/g))), CF=lam*CFm+(pr-pa/p0)*eps;
  const cstar=Math.sqrt(R*T0)/(Math.sqrt(g)*Math.pow(2/(g+1),(g+1)/(2*(g-1)))), At=F/(CF*p0), Ae=eps*At, Rt=Math.sqrt(At/Math.PI), Re=Math.sqrt(Ae/Math.PI), mdot=p0*At/cstar;
  return {g,R,T0,p0,pa,F,Me,eps,pe,Te,ue,lam,CF,CFm,cstar,At,Ae,Rt,Re,mdot,Isp:F/(mdot*G0),type,alpha,CR,MW:G.MW,gasName:inp.gas}; }
// thrust of a FIXED nozzle at another ambient pressure
function thrustAt(N,pa){ // fixed nozzle at another ambient pressure; Summerfield: flow separates inside the bell once pe/pa falls below about 0.38
  const ratio=N.pe/pa; if(ratio>=0.38){ const F=N.lam*N.mdot*N.ue+(N.pe-pa)*N.Ae; return {F,Isp:F/(N.mdot*G0),sep:false,CF:F/(N.p0*N.At),eps_s:N.eps,ps:N.pe}; }
  const ps=0.38*pa, Ms=MfromPR(N.p0/ps,N.g), es=AAs(Ms,N.g), Ts=N.T0/T0T(Ms,N.g), us=Ms*Math.sqrt(N.g*N.R*Ts), F=N.lam*N.mdot*us+(ps-pa)*es*N.At;
  return {F,Isp:F/(N.mdot*G0),sep:true,CF:F/(N.p0*N.At),eps_s:es,ps}; }
// ---- Bartz / regenerative cooling march (mirrors jet.nozzle_heat, bell/cone geometry via area ratio along a straight profile)
function contour(N,n){ n=n||70; const Rt=N.Rt, Re=N.Re, Rc=Rt*Math.sqrt(N.CR), ac=30*Math.PI/180; const xs=[],rs=[]; const L1=(Rc-Rt)/Math.tan(ac), Ld=(Re-Rt)/Math.tan((N.type==='bell'?11:N.alpha)*Math.PI/180);
  const n1=Math.round(n*0.35), n2=n-n1; for(let i=0;i<n1;i++){ const t=i/(n1-1); xs.push(-L1*(1-t)); rs.push(Rc+(Rt-Rc)*t); } for(let i=1;i<=n2;i++){ const t=i/n2; xs.push(Ld*t); rs.push(Rt+(Re-Rt)*(N.type==='bell'?(1-Math.pow(1-t,1.6)):t)); } return {x:xs,r:rs}; }
function coolingMarch(N,o){ const G=GAS[N.gasName], C=G.coolant, M=MAT[o.mat||'Copper alloy'], g=N.g, R=N.R, cp=g*R/(g-1), T0=N.T0, p0=N.p0, Dt=2*N.Rt;
  const ct=contour(N,o.n||70), nS=ct.x.length, mu0=1.184e-7*Math.sqrt(N.MW)*Math.pow(T0,0.6), Pr=4*g/(9*g-5), rec=Math.cbrt(Pr), Rcurv=1.5*N.Rt;
  const mdc=o.fc*N.mdot, nch=o.nch, tw=o.tw*1e-3; let Tc=C.Tin, Q=0; const out={x:ct.x,r:ct.r,M:[],Taw:[],hg:[],hc:[],q:[],Twh:[],Twc:[],Tc:new Array(nS),eps:[]}; let prevq=null,prevA=null;
  for(let i=nS-1;i>=0;i--){ const r=ct.r[i], A=Math.PI*r*r, eps=A/N.At; const sup=ct.x[i]>=0; const Mi=eps<=1+1e-9?1:MfromA(eps,g,sup); const Tst=1+(g-1)/2*Mi*Mi; const Taw=T0*(1+rec*(g-1)/2*Mi*Mi)/Tst;
    const circ=2*Math.PI*r, wch=0.5*circ/nch, hch=wch/2, Dh=2*wch*hch/(wch+hch), Ach=wch*hch, Rec=(mdc/nch)*Dh/(Ach*C.mu), Prc=C.mu*C.cp/C.k; const hc=0.023*Math.pow(Rec,0.8)*Math.pow(Prc,0.4)*C.k/Dh*1.5;
    let Tw=0.6*Taw, hg=0, q=0; for(let it=0;it<30;it++){ const sig=1/(Math.pow(0.5*Tw/T0*Tst+0.5,0.68)*Math.pow(Tst,0.12)); hg=(0.026/Math.pow(Dt,0.2))*(Math.pow(mu0,0.2)*cp/Math.pow(Pr,0.6))*Math.pow(p0/N.cstar,0.8)*Math.pow(Dt/Rcurv,0.1)*Math.pow(N.At/A,0.9)*sig;
      const Rt=1/hg+tw/M.k+1/hc; q=(Taw-Tc)/Rt; Tw=Taw-q/hg; }
    out.M[i]=Mi; out.Taw[i]=Taw; out.hg[i]=hg; out.hc[i]=hc; out.q[i]=q; out.Twh[i]=Tw; out.Twc[i]=Tc+q/hc; out.eps[i]=eps;
    if(prevq!=null){ const s=Math.hypot(ct.x[i+1]-ct.x[i],ct.r[i+1]-ct.r[i]); Q+=0.5*(q+prevq)*Math.PI*(r+ct.r[i+1])*s; Tc=C.Tin+Q/(mdc*C.cp); } prevq=q; out.Tc[i]=Tc; }
  const it=out.eps.indexOf(Math.min(...out.eps)); const dT=out.q[it]*tw/M.k; const sig=M.E*M.al*dT/(2*(1-M.nu)); const sy=Math.max(M.sy0-M.dsy*(out.Twh[it]-300),0.1*M.sy0);
  out.Q=Q; out.Tc_out=Tc; out.Twmax=Math.max(...out.Twh); out.Tlim=M.Tlim; out.Tc_lim=C.lim; out.coolant=C.name; out.dT_wall=dT; out.sigma=sig/1e6; out.sy=sy/1e6; out.smargin=sy/Math.max(sig,1); out.it=it; out.q_th=out.q[it]; out.hg_th=out.hg[it]; out.Tw_th=out.Twh[it]; out.Taw_th=out.Taw[it];
  // coolant boiling/decomposition and wall limits
  out.tmargin=M.Tlim-out.Twmax; out.cmargin=C.lim-Tc; return out; }
// chamber pressure containment (thin-wall hoop stress, wall at chamber-wall temperature)
function chamberStress(N,tw_mm,mat,Twall){ const M=MAT[mat||'Copper alloy'], Rc=N.Rt*Math.sqrt(N.CR), t=tw_mm*1e-3; const hoop=N.p0*Rc/t; const sy=Math.max(M.sy0-M.dsy*((Twall||500)-300),0.1*M.sy0); return {hoop:hoop/1e6,sy:sy/1e6,margin:sy/hoop,Rc}; }
// wall mass of the jacketed nozzle + chamber (kg), a proxy for dry mass
function wallMass(N,tw_mm,mat){ const M=MAT[mat||'Copper alloy'], ct=contour(N,60); let area=0; for(let i=1;i<ct.x.length;i++){ area+=Math.PI*(ct.r[i]+ct.r[i-1])*Math.hypot(ct.x[i]-ct.x[i-1],ct.r[i]-ct.r[i-1]); } const Lc=2.2*N.Rt*Math.sqrt(N.CR), Rc=N.Rt*Math.sqrt(N.CR); const Ach=2*Math.PI*Rc*Lc; const tc=Math.max(tw_mm,N.p0*Rc/(M.sy0*0.5)*1e3); return (area*tw_mm*1e-3+Ach*tc*1e-3)*M.rho*1.25; }
root.PH={G0,Ru,GAS,MAT,Rg,T0T,p0p,AAs,MfromA,MfromPR,isa,normalShock,obliqueShock,thetaFromBeta,PM,rayT0,rayP,rayP0,rayM2,cj,sizeNozzle,thrustAt,contour,coolingMarch,chamberStress,wallMass};
})(typeof window!=='undefined'?window:globalThis);
