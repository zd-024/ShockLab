// Animated, step-by-step visual explainers ("story" scenes) for every mission.
(function(){
const VZ=window.VZ={};
const clamp=(x,a,b)=>Math.max(a,Math.min(b,x)), sm=x=>{ x=clamp(x,0,1); return x*x*(3-2*x); };
VZ.col=u=>{ const L=lutOf('turbo'), q=3*Math.round(255*clamp(u,0,1)); return `rgb(${L[q]},${L[q+1]},${L[q+2]})`; };
VZ.tx=(g,s,x,y,c,sz,al,w)=>{ g.fillStyle=c||'#c8d6f0'; g.font=`${w||600} ${sz||13}px Segoe UI,sans-serif`; g.textAlign=al||'left'; g.textBaseline='alphabetic'; g.fillText(s,x,y); };
VZ.ar=(g,x1,y1,x2,y2,c,w)=>{ g.strokeStyle=c; g.fillStyle=c; g.lineWidth=w||2.5; g.lineCap='round'; g.beginPath(); g.moveTo(x1,y1); g.lineTo(x2,y2); g.stroke(); const a=Math.atan2(y2-y1,x2-x1), h=7+(w||2.5)*1.2; g.beginPath(); g.moveTo(x2,y2); g.lineTo(x2-h*Math.cos(a-.45),y2-h*Math.sin(a-.45)); g.lineTo(x2-h*Math.cos(a+.45),y2-h*Math.sin(a+.45)); g.closePath(); g.fill(); };
VZ.pill=(g,s,x,y,c,al)=>{ g.font='700 12px Segoe UI,sans-serif'; const w=g.measureText(s).width+18, X=al==='c'?x-w/2:al==='r'?x-w:x; g.fillStyle='rgba(8,16,32,.88)'; g.strokeStyle=c||'#3ee0ff'; g.lineWidth=1.5; g.beginPath(); g.roundRect(X,y-14,w,24,12); g.fill(); g.stroke(); g.fillStyle=c||'#3ee0ff'; g.textAlign='left'; g.fillText(s,X+9,y+3); };
VZ.bg=(g,W,H)=>{ g.clearRect(0,0,W,H); g.strokeStyle='rgba(120,160,220,.05)'; g.lineWidth=1; for(let x=0;x<W;x+=40){ g.beginPath(); g.moveTo(x,0); g.lineTo(x,H); g.stroke(); } for(let y=0;y<H;y+=40){ g.beginPath(); g.moveTo(0,y); g.lineTo(W,y); g.stroke(); } };
// de Laval nozzle geometry in canvas pixels
VZ.noz=(W,H,eps,o)=>{ o=o||{}; const gm=o.g||1.22, x0=o.x0!=null?o.x0:W*0.05, L=(o.w||W*0.9), cy=o.cy||H*0.5, Rmax=H*(o.rh||0.34), re=Rmax, rt=re/Math.sqrt(eps), rc=Math.min(2.4*rt,Rmax*1.05), ut=0.4;
 const R=u=>u<0.2?rc:u<ut?rc+(rt-rc)*sm((u-0.2)/(ut-0.2)):rt+(re-rt)*Math.pow((u-ut)/(1-ut),0.62);
 const M=u=>{ const A=Math.pow(R(u)/rt,2); return PH.MfromA(Math.max(A,1.0000001),gm,u>ut+0.002); };
 const Ms=u=>PH.MfromA(Math.max(Math.pow(R(u)/rt,2),1.0000001),gm,false);
 return {x0,L,cy,rt,re,rc,ut,g:gm,R,M,Ms,X:u=>x0+u*L,eps}; };
VZ.drawNoz=(g,N,o)=>{ o=o||{}; const n=Math.round(N.L/3); for(let i=0;i<n;i++){ const u=i/n, x=N.X(u), r=N.R(u), m=N.M(u); g.fillStyle=o.plain?'rgba(255,150,70,.18)':VZ.col(m/(o.mmax||4.6)); g.globalAlpha=o.plain?1:0.42; g.fillRect(x,N.cy-r,N.L/n+1,2*r); } g.globalAlpha=1;
 g.strokeStyle='#cfe6ff'; g.lineWidth=5; g.lineJoin='round'; for(const s of [-1,1]){ g.beginPath(); for(let i=0;i<=80;i++){ const u=i/80; const x=N.X(u), y=N.cy+s*(N.R(u)+3); i?g.lineTo(x,y):g.moveTo(x,y); } g.stroke(); } };
VZ.parts=(g,st,N,dt,o)=>{ o=o||{}; if(!st.P){ st.P=[]; for(let i=0;i<(o.n||420);i++) st.P.push({u:Math.random(),y:Math.random()*2-1}); } const gm=N.g, Mx=N.M(1), Vmax=Mx*Math.sqrt(1/(1+(gm-1)/2*Mx*Mx));
 for(const p of st.P){ const M=N.M(p.u), T=1/(1+(gm-1)/2*M*M), V=M*Math.sqrt(T); p.u+=dt*(0.05+0.5*V/Vmax)*(o.speed||1); if(p.u>1){ p.u=0; p.y=Math.random()*2-1; } const j=(o.jit==null?7:o.jit)*Math.pow(T,1.5)*(o.jm||1), r=N.R(p.u)*0.88;
  const x=N.X(p.u)+(Math.random()-.5)*j*2, y=N.cy+p.y*r+(Math.random()-.5)*j*2; g.fillStyle=`hsl(${22+(1-T)*200},95%,62%)`; g.beginPath(); g.arc(x,y,2.3,0,6.283); g.fill(); } };
VZ.hi=(g,N,u0,u1,c,label)=>{ const x=N.X(u0), w=N.X(u1)-x, r=Math.max(N.R(u0),N.R(u1))+10; g.fillStyle=c||'rgba(62,224,255,.10)'; g.strokeStyle=(c||'#3ee0ff').replace(/[\d.]+\)$/,'.9)'); g.setLineDash([6,5]); g.lineWidth=1.6; g.beginPath(); g.roundRect(x,N.cy-r,w,2*r,10); g.fill(); g.stroke(); g.setLineDash([]); if(label) VZ.pill(g,label,x+w/2,N.cy-r-16,'#3ee0ff','c'); };
VZ.frame=()=>{ let last=0; return (st)=>{ const n=performance.now(), dt=Math.min(0.05,(n-(st.last||n))/1000); st.last=n; return dt; }; };
const FR=VZ.frame();
// enthalpy bar
VZ.ebar=(g,x,y,w,h,heat,label1,label2)=>{ g.fillStyle='#0b1428'; g.strokeStyle='#2a4a78'; g.lineWidth=1.5; g.beginPath(); g.roundRect(x,y,w,h,8); g.fill(); g.stroke(); g.fillStyle='#ff8a3d'; g.beginPath(); g.roundRect(x+2,y+2,Math.max(0,(w-4)*heat),h-4,6); g.fill(); g.fillStyle='#3ee0ff'; g.beginPath(); g.roundRect(x+2+(w-4)*heat,y+2,Math.max(0,(w-4)*(1-heat)),h-4,6); g.fill(); VZ.tx(g,label1,x+10,y+h/2+4,'#2a1204',12,'left',800); VZ.tx(g,label2,x+w-10,y+h/2+4,'#032430',12,'right',800); };
VZ.make=(id,after,scene)=>{ (window.VZQ=window.VZQ||[]).push({id,after,scene}); };
VZ.apply=()=>{ (window.VZQ||[]).forEach(q=>{ const L=(window.LEVELS||[]).find(l=>l.id===q.id); if(!L||q.done) return; q.done=1; q.scene.say=q.scene.steps.map(s=>s.say); q.scene.t='story'; let i=-1; L.scenes.forEach((s,k)=>{ if(s.t===q.after&&(q.nth==null||s.__n===undefined)) i=i<0?k:i; }); if(q.at!=null) i=q.at; L.scenes.splice(i<0?1:i+1,0,q.scene); }); };
window.VZ_FR=FR;
VZ.flow=(g,W,H,t,st,o)=>{ VZ.bg(g,W,H); const key=W+'_'+H+'_'+o.eps; if(st.Nk!==key){ st.N=VZ.noz(W,H,o.eps,{g:o.g,cy:o.cy,rh:o.rh,w:o.w,x0:o.x0}); st.Nk=key; } let N=st.N; if(o.sub) N=Object.assign({},N,{M:N.Ms}); VZ.drawNoz(g,N,o); VZ.parts(g,st,N,FR(st),o); return N; };
})();
