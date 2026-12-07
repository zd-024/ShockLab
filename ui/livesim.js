// Live bridge to the real ShockLab solvers (2-D axisymmetric Euler CFD + 2-D finite-element wall) from inside a mission.
(function(){
const wait={}; let uid=0, latest={};
window.GameSim=(type,p)=>{ const h=wait[p.gtag]; if(h) h(type,p); };
const online=()=>{ try{ return !!H; }catch(e){ return false; } };
const money=(v,d)=>Number(v).toFixed(d);
function box(spec,tag){ return `<div class="live" data-kind="${spec.kind}"><div class="lh"><span class="lb">REAL SOLVER</span><b>${spec.title}</b><span class="lst">${online()?'READY':'OFFLINE'}</span></div>
 <p class="lnote">${spec.note||''}</p>${spec.kind==='cfd'?`<div class="lbar"><button class="lrun">▶ RUN THE REAL 2-D CFD</button><button class="lstop" disabled>■ STOP</button><div class="lp"><i></i></div></div><div class="lfld"></div>`:''}
 <div class="lview"><div class="lcol"><${spec.kind==='cfd'?'img class="limg" alt=""':'canvas class="lcv"'}></${spec.kind==='cfd'?'img':'canvas'}>${spec.kind==='cfd'?'':''}</div>${spec.kind==='cfd'?'<canvas class="lbarc" width="110" height="260"></canvas>':''}</div><div class="lk"></div><div class="lcmp"></div></div>`; }
const LS=window.LiveSim={
 attach(sc,spec,Sx,C){ if(!spec) return; const host=document.createElement('div'); host.innerHTML=box(spec); const el=host.firstChild; sc.appendChild(el);
  const st=el.querySelector('.lst'), k=el.querySelector('.lk'), cmp=el.querySelector('.lcmp'); let timer=null, cur=null, fieldName='mach';
  const status=t=>{ st.textContent=t; };
  if(spec.kind==='fe'){
   const cv=el.querySelector('.lcv'), draw=(c)=>{ const g=fit(cv), W=cv.width,Hh=cv.height; g.clearRect(0,0,W,Hh); const nt=c.dims[2], Tmx=Math.max(c.Tmax_ss||0,c.Tlim)*1.05; feTo(g,0,0,W,Hh,c,nt-1,300,Tmx); };
   const req=()=>{ if(!online()){ status('OFFLINE · open ShockLab in MATLAB'); return; } clearTimeout(timer); timer=setTimeout(()=>{ const gtag='g'+(++uid); latest.fe=gtag; status('SOLVING…'); el.classList.add('busy'); wait[gtag]=(t,p)=>{ delete wait[gtag]; if(latest.fe!==gtag) return; el.classList.remove('busy'); cur=p; status('LIVE · MATLAB FE SOLVER'); C.simRan=true; draw(p); const ts=p.Tmax_ss, ok=ts<p.Tlim;
      k.innerHTML=[['PEAK WALL TEMP',money(ts,0),'K',ok?'good':'bad'],['MATERIAL LIMIT',money(p.Tlim,0),'K'],['THROAT HEAT FLUX',money(p.Q_throat/1e6,1),'MW/m²'],['COOLANT EXIT',money((p.Tc_in||300)+p.dT_coolant,0),'K'],['HEAT INTO COOLANT',money(p.Q_total/1e6,2),'MW']].concat(p.stress?[['THERMAL STRESS MARGIN',money(p.stress.margin,2),'',p.stress.margin>=1?'good':'bad']]:[]).map(r=>`<div class="${r[3]||''}"><small>${r[0]}</small><span>${r[1]}<u>${r[2]}</u></span></div>`).join('');
      if(spec.compare){ const t=spec.compare(Sx,C.C); if(t) cmp.innerHTML=t(p); } if(window.GameLive) GameLive(spec,p); if(C.refresh) C.refresh(); };
     if(spec.eng) send('size',Object.assign({},eng,spec.eng(Sx))); send('cool',Object.assign({tburn:20,src:'steady',alt:0,fc:0.5,nch:100,tw:1,mat:'Copper alloy'},spec.params(Sx),{gtag})); },320); };
   C.lastLive=JSON.stringify(Sx); C.liveReq=req; C.liveRedraw=()=>{ if(cur) draw(cur); }; req(); window.addEventListener('resize',()=>{ if(cur) draw(cur); });
  } else {
   const img=el.querySelector('.limg'), bc=el.querySelector('.lbarc'), run=el.querySelector('.lrun'), stop=el.querySelector('.lstop'), pb=el.querySelector('.lp i'), fl=el.querySelector('.lfld'); let done=null;
   const bar=(f)=>{ const g=bc.getContext('2d'); g.clearRect(0,0,110,260); if(!done) return; const sp=steadySpec(f,done); if(sp) barDraw(g,8,14,14,230,sp); };
   const show=(f)=>{ fieldName=f; if(done&&done.src&&done.src[f]) img.src=done.src[f]; fl.querySelectorAll('button').forEach(b=>b.classList.toggle('on',b.dataset.f===f)); bar(f); };
   if(!online()){ run.disabled=true; status('OFFLINE · open ShockLab in MATLAB'); }
   run.onclick=()=>{ const o=spec.params(Sx); const gtag='g'+(++uid); latest.cfd=gtag; run.disabled=true; stop.disabled=false; done=null; fl.innerHTML=''; k.innerHTML=''; cmp.innerHTML=''; pb.style.width='0%'; status('SOLVING…'); el.classList.add('busy');
    if(o.eng) send('size',Object.assign({},eng,o.eng)); else send('size',eng); C.simAlt=o.alt;
    wait[gtag]=(t,p)=>{ if(latest.cfd!==gtag) return; if(t==='steadyProg'){ pb.style.width=(100*Math.min(1,p.frac))+'%'; status(p.msg.toUpperCase()); if(p.img) img.src=p.img; return; }
      delete wait[gtag]; el.classList.remove('busy'); run.disabled=false; stop.disabled=true; done=p; C.simRan=true; status('DONE · REAL CFD'); pb.style.width='100%';
      fl.innerHTML=[['mach','MACH'],['pressure','PRESSURE'],['temperature','TEMPERATURE'],['schlieren','SCHLIEREN']].map(a=>`<button data-f="${a[0]}">${a[1]}</button>`).join(''); fl.querySelectorAll('button').forEach(b=>b.onclick=()=>show(b.dataset.f)); show('mach');
      const cell=(p.spacing==null||!isFinite(+p.spacing))?'none':money(p.spacing,2)+' Re', md=(p.mach_disk==null||!isFinite(+p.mach_disk))?'none':money(p.mach_disk,1)+' Re';
      k.innerHTML=[['CFD THRUST',money(p.F_cfd/1000,2),'kN'],['SIMPLE-MODEL THRUST',money(p.F_analytic/1000,2),'kN'],['pₑ / pₐ',money(p.pe_over_pa,2),''],['SHOCK CELL LENGTH',cell,''],['MACH DISK',md,''],['FLOW-THROUGHS',money(p.nflow_run||0,1),'']].map(r=>`<div><small>${r[0]}</small><span>${r[1]}<u>${r[2]}</u></span></div>`).join('');
      const dv=100*(p.F_cfd/p.F_analytic-1); cmp.innerHTML=`<b>Model vs. real solver:</b> the textbook (1-D) formula gives ${money(p.F_analytic/1000,2)} kN. The 2-D CFD, which captures the shocks, the curved flow and the plume, gives ${money(p.F_cfd/1000,2)} kN (${dv>=0?'+':''}${money(dv,1)} %). ${spec.after?spec.after(p):''}`; if(window.GameLive) GameLive(spec,p); if(C.refresh) C.refresh(); };
    send('steady',{alt:o.alt,res:'preview',nfl:7,minfl:3,gtag}); };
   stop.onclick=()=>{ send('cancel'); stop.disabled=true; run.disabled=false; status('STOPPED'); };
  }
  C.sims=(C.sims||[]).concat([el]); },
 restore(){ try{ if(online()&&typeof eng!=='undefined') send('size',eng); }catch(e){} }
};
})();
