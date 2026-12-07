// "Professor mode": rigorous derivations, thermodynamic-diagram labs and graded numeric problems for every mission.
(function(){
const TAU=Math.PI*2, clamp=(x,a,b)=>Math.max(a,Math.min(b,x));
const TH=window.TH={}, DP=window.DP={};
// ---------------- extra thermodynamics (perfect gas)
TH.R=MW=>8314.46/MW;
TH.Gam=g=>Math.sqrt(g)*Math.pow(2/(g+1),(g+1)/(2*(g-1)));
TH.cp=(g,MW)=>g/(g-1)*8314.46/MW;
TH.nu=(M,g)=>{ if(M<=1) return 0; const a=Math.sqrt((g+1)/(g-1)); return a*Math.atan(Math.sqrt((g-1)/(g+1)*(M*M-1)))-Math.atan(Math.sqrt(M*M-1)); };
TH.Mnu=(nu,g)=>{ let lo=1,hi=80; for(let i=0;i<80;i++){ const m=(lo+hi)/2; if(TH.nu(m,g)<nu) lo=m; else hi=m; } return (lo+hi)/2; };
TH.mu=M=>Math.asin(1/M);
// normal shock sitting at area ratio As (= A/A*) in a nozzle of exit area ratio eps: returns back-pressure ratio pb/p0
TH.pbShock=(As,eps,g)=>{ const M1=PH.MfromA(As,g,true), ns=PH.normalShock(M1,g), Me=PH.MfromA(eps*ns.p0,g,false); return {pb:ns.p0/PH.p0p(Me,g),ns,Me,M1}; };
TH.shockPos=(eps,pbr,g)=>{ let lo=1.0000001,hi=eps; for(let i=0;i<80;i++){ const m=(lo+hi)/2; if(TH.pbShock(m,eps,g).pb>pbr) lo=m; else hi=m; } return (lo+hi)/2; };
TH.crit=(eps,g)=>{ const Mb=PH.MfromA(eps,g,false), Ms=PH.MfromA(eps,g,true), ns=PH.normalShock(Ms,g); return {I:1/PH.p0p(Mb,g),II:ns.p0/PH.p0p(PH.MfromA(eps*ns.p0,g,false),g),III:1/PH.p0p(Ms,g)}; };
TH.CF=(eps,pr,par,g)=>{ // pr = p0/pe-design via eps ; par = pa/p0
  const Me=PH.MfromA(eps,g,true), pep=1/PH.p0p(Me,g); return TH.Gam(g)*Math.sqrt(2*g/(g-1)*(1-Math.pow(pep,(g-1)/g)))+(pep-par)*eps; };
TH.CFopt=(par,g)=>TH.Gam(g)*Math.sqrt(2*g/(g-1)*(1-Math.pow(par,(g-1)/g)));
// ---------------- tiny drawing kit (device pixels)
DP.c2=cv=>{ const g=fit(cv), d=window.devicePixelRatio||1; return {g,W:cv.width,H:cv.height,d}; };
DP.txt=(g,s,x,y,c,sz,al,d,w)=>{ g.fillStyle=c||'#c8d6f0'; g.font=`${w||600} ${(sz||12)*d}px Segoe UI,sans-serif`; g.textAlign=al||'left'; g.textBaseline='alphabetic'; g.fillText(s,x,y); };
DP.axes=(g,b,o)=>{ const d=o.d||1, fx=x=>b.x+b.w*(x-o.xmin)/(o.xmax-o.xmin), fy=o.ylog?(y=>b.y+b.h*(1-(Math.log(y)-Math.log(o.ymin))/(Math.log(o.ymax)-Math.log(o.ymin)))):(y=>b.y+b.h*(1-(y-o.ymin)/(o.ymax-o.ymin)));
 g.fillStyle='#050a14'; g.fillRect(b.x,b.y,b.w,b.h); g.strokeStyle='rgba(120,160,220,.13)'; g.lineWidth=d; const xt=o.xt||5, yt=o.yt||5;
 for(let i=0;i<=xt;i++){ const x=o.xmin+(o.xmax-o.xmin)*i/xt, X=fx(x); g.beginPath(); g.moveTo(X,b.y); g.lineTo(X,b.y+b.h); g.stroke(); DP.txt(g,(o.fmx||(v=>+v.toPrecision(3)))(x),X,b.y+b.h+15*d,'#8aa8d0',11,'center',d); }
 for(let i=0;i<=yt;i++){ let y=o.ylog?o.ymin*Math.pow(o.ymax/o.ymin,i/yt):o.ymin+(o.ymax-o.ymin)*i/yt, Y=fy(y); g.beginPath(); g.moveTo(b.x,Y); g.lineTo(b.x+b.w,Y); g.stroke(); DP.txt(g,(o.fmy||(v=>+v.toPrecision(3)))(y),b.x-6*d,Y+4*d,'#8aa8d0',11,'right',d); }
 g.strokeStyle='#2a4a78'; g.lineWidth=1.5*d; g.strokeRect(b.x,b.y,b.w,b.h);
 if(o.xl) DP.txt(g,o.xl,b.x+b.w/2,b.y+b.h+30*d,'#9fb6dc',12,'center',d,700); if(o.yl){ g.save(); g.translate(b.x-44*d,b.y+b.h/2); g.rotate(-Math.PI/2); DP.txt(g,o.yl,0,0,'#9fb6dc',12,'center',d,700); g.restore(); }
 return {fx,fy}; };
DP.curve=(g,f,xs,ys,c,lw,d,dash,clip)=>{ g.save(); g.strokeStyle=c; g.lineWidth=(lw||2.5)*d; g.lineJoin='round'; if(dash) g.setLineDash(dash.map(v=>v*d)); g.beginPath(); let on=false; for(let i=0;i<xs.length;i++){ if(!isFinite(ys[i])||!isFinite(xs[i])){ on=false; continue; } const X=f.fx(xs[i]),Y=f.fy(ys[i]); on?g.lineTo(X,Y):g.moveTo(X,Y); on=true; } g.stroke(); g.restore(); };
DP.dot=(g,X,Y,c,r,d,lab,al)=>{ g.fillStyle=c; g.strokeStyle='#04070d'; g.lineWidth=2*d; g.beginPath(); g.arc(X,Y,(r||6)*d,0,TAU); g.fill(); g.stroke(); if(lab) DP.txt(g,lab,X+(al==='l'?-10:10)*d,Y-9*d,c,12,al==='l'?'right':'left',d,800); };
DP.lin=(a,b,n)=>Array.from({length:n},(_,i)=>a+(b-a)*i/(n-1));
DP.pill=(g,s,x,y,c,d,al)=>{ g.font=`700 ${12*d}px Segoe UI,sans-serif`; const w=g.measureText(s).width+18*d, X=al==='c'?x-w/2:al==='r'?x-w:x; g.fillStyle='rgba(8,16,32,.9)'; g.strokeStyle=c; g.lineWidth=1.5*d; g.beginPath(); g.roundRect(X,y-14*d,w,22*d,11*d); g.fill(); g.stroke(); DP.txt(g,s,X+9*d,y+2*d,c,12,'left',d,700); };
DP.arrow=(g,x1,y1,x2,y2,c,d,lw)=>{ g.strokeStyle=c; g.fillStyle=c; g.lineWidth=(lw||2)*d; g.beginPath(); g.moveTo(x1,y1); g.lineTo(x2,y2); g.stroke(); const a=Math.atan2(y2-y1,x2-x1), h=8*d; g.beginPath(); g.moveTo(x2,y2); g.lineTo(x2-h*Math.cos(a-0.4),y2-h*Math.sin(a-0.4)); g.lineTo(x2-h*Math.cos(a+0.4),y2-h*Math.sin(a+0.4)); g.closePath(); g.fill(); };
// ---------------- number formatting & seeded RNG for the problem generator
const f=(v,n)=>{ if(!isFinite(v)) return '—'; n=n==null?3:n; const a=Math.abs(v); if(a>=1e4&&a<1e9) return Number(v.toPrecision(Math.max(n,String(Math.round(a)).length))).toLocaleString('en-US',{maximumFractionDigits:0}); return (a>=1e9||(a>0&&a<1e-3))?v.toExponential(n-1):(+v.toPrecision(n)).toString(); };
DP.f=f;
const rng=s=>()=>{ s|=0; s=s+0x6D2B79F5|0; let t=Math.imul(s^s>>>15,1|s); t=t+Math.imul(t^t>>>7,61|t)^t; return ((t^t>>>14)>>>0)/4294967296; };
const ri=(r,a,b,st)=>{ st=st||1; return a+st*Math.floor(r()*((b-a)/st+1)); }; DP.ri=ri;
const pick=(r,a)=>a[Math.floor(r()*a.length)]; DP.pick=pick;
// ---------------- scene: step-by-step derivation
window.SCENE=window.SCENE||{};
SCENE.derive=(sc,S,A)=>{ const n=S.steps.length; let k=1;
 sc.innerHTML=`<div class="dv"><h2 class="st">${S.title}</h2>${S.intro?`<p class="dvi">${S.intro}</p>`:''}<div class="dsteps">${S.steps.map((s,i)=>`<div class="dstep${i?' hid':''}" data-i="${i}"><div class="dn">${i+1}</div><div class="db"><h4>${s.h}</h4>${s.eq?`<div class="eqs">${[].concat(s.eq).map(e=>`<div class="eq">${e}</div>`).join('')}</div>`:''}<p>${s.why||''}</p></div></div>`).join('')}</div>${S.result?`<div class="dres hid"><b>RESULT</b>${[].concat(S.result).map(e=>`<div class="eq big">${e}</div>`).join('')}${S.after?`<p>${S.after}</p>`:''}</div>`:''}<div class="dctl"><button class="pri" id="dnx">NEXT STEP ▸</button><button id="dall">SHOW ALL</button><span id="dct">step 1 of ${n}</span></div></div>`;
 const q=s=>sc.querySelector(s), upd=()=>{ sc.querySelectorAll('.dstep').forEach((e,i)=>e.classList.toggle('hid',i>=k)); const rs=q('.dres'); if(rs) rs.classList.toggle('hid',k<n); q('#dct').textContent=k<n?`step ${k} of ${n}`:'derivation complete'; q('#dnx').style.display=k<n?'':'none'; q('#dall').style.display=k<n?'':'none'; const last=sc.querySelector(`.dstep[data-i="${k-1}"]`); if(last&&k>1) last.scrollIntoView({block:'nearest',behavior:'smooth'}); };
 q('#dnx').onclick=()=>{ if(k<n){ k++; sfx.tick(); upd(); if(k===n){ A.react&&A.react('dv'+S.title,S.done||'And that is the whole derivation. Every symbol came from a physical law, nothing was guessed.','proud'); } } }; q('#dall').onclick=()=>{ k=n; upd(); }; upd(); };
// ---------------- scene: graded numeric problems
SCENE.problem=(sc,S,A)=>{ const L=GM.lv; GM.save.deep=GM.save.deep||{}; const key=(i)=>`${L.id}_${S.pid||'p'}_${i}`; const st=S.probs.map(p=>({p,seed:Math.floor(Math.random()*1e9),tries:0,ok:false}));
 const total=S.probs.length;
 const draw=()=>{ sc.innerHTML=`<div class="pb"><h2 class="st">${S.title}</h2><p class="dvi">${S.intro||'Work these out on paper or with a calculator. The numbers change every time you press NEW NUMBERS, so you cannot just copy an answer. Equations are in the lab above if you get stuck.'}</p>${st.map((s,i)=>{ const r=rng(s.seed), q=s.p.gen(r); s.q=q; return `<div class="prob" data-i="${i}"><div class="ph"><span>PROBLEM ${i+1}</span><small>${s.p.tag||''}</small></div><p class="pt">${q.text}</p><div class="given">${q.given.map(g=>`<div><small>${g[0]}</small><b>${g[1]}</b><u>${g[2]||''}</u></div>`).join('')}</div><div class="pin"><label>${q.ask}</label><input type="text" inputmode="decimal" placeholder="your answer"><u>${q.unit||''}</u><button class="pri chk">CHECK</button><button class="hnt">HINT</button><button class="nw">NEW NUMBERS</button></div><div class="pfb"></div><div class="pwk hid"></div></div>`; }).join('')}<div class="pfoot" id="pft"></div></div>`; sc.querySelectorAll('.prob').forEach(bind); foot(); };
 const solved=()=>st.filter(s=>s.ok).length;
 const foot=()=>{ const e=sc.querySelector('#pft'); if(e) e.innerHTML=`<b>${solved()} / ${total}</b> solved correctly`+(solved()===total?' · professor-level work!':''); };
 const bind=(el)=>{ const i=+el.dataset.i, s=st[i], inp=el.querySelector('input'), fb=el.querySelector('.pfb'), wk=el.querySelector('.pwk'); const showWk=()=>{ wk.classList.remove('hid'); wk.innerHTML='<b>WORKED SOLUTION</b>'+s.q.work.map(w=>`<div class="wrow">${w[0]?`<div class="eq">${w[0]}</div>`:''}<p>${w[1]||''}</p></div>`).join('')+`<p class="fin">Answer: <b>${f(s.q.ans,4)}</b> ${s.q.unit||''}</p>`; };
  const check=()=>{ const v=parseFloat(String(inp.value).replace(',','.')); if(!isFinite(v)){ fb.className='pfb bad'; fb.textContent='Type a number first.'; return; } s.tries++; const a=s.q.ans, tol=s.p.tol||0.02, err=Math.abs(v-a)/Math.max(Math.abs(a),1e-9); if(err<=tol){ s.ok=true; fb.className='pfb good'; fb.innerHTML=`Correct: ${f(a,4)} ${s.q.unit||''}${err>0.002?` (you were within ${(err*100).toFixed(1)} %)`:''}. ${s.tries===1?'First try!':''}`; el.classList.add('okp'); sfx.win&&sfx.win(); confetti&&confetti(40); const k=key(i); if(!GM.save.deep[k]){ GM.save.deep[k]=1; GM.save.xp+=10; gSave(); fb.innerHTML+=' <b>+10 XP</b>'; } showWk(); foot(); if(solved()===total) A.react&&A.react('pb'+S.title,'All of them! You are doing the same calculations a propulsion engineer does on day one.','proud'); }
   else { fb.className='pfb bad'; const dir=v>a?'too high':'too low'; fb.innerHTML=`Not quite: your answer is ${dir}${err<0.15?' (close, check rounding or a unit)':err>5?' (check your units, kelvin vs celsius, kPa vs Pa, kg vs g)':''}.`+(s.tries>=3?' <a class="sol">Show the worked solution</a>':''); const sl=fb.querySelector('.sol'); if(sl) sl.onclick=showWk; sfx.tick&&sfx.tick(); } };
  el.querySelector('.chk').onclick=check; inp.onkeydown=e=>{ if(e.key==='Enter') check(); e.stopPropagation(); };
  el.querySelector('.hnt').onclick=()=>{ fb.className='pfb hint'; fb.innerHTML='<b>Hint.</b> '+s.q.hint; };
  el.querySelector('.nw').onclick=()=>{ s.seed=Math.floor(Math.random()*1e9); s.ok=false; s.tries=0; const old=el; const tmp=document.createElement('div'); st[i]=s; draw(); }; };
 draw(); };
// ---------------- scene: lab (sliders -> canvases, live equations)
SCENE.lab=(sc,S,A)=>{ const Sx={}; S.sliders.forEach(s=>Sx[s.k]=s.v); (S.choices||[]).forEach(c=>Sx[c.k]=c.v);
 const rows=S.sliders.map(s=>`<div class="row"><label>${s.l}</label><input type="range" data-k="${s.k}" min="${s.min}" max="${s.max}" step="${s.step}" value="${s.v}"><output></output></div>`).join('');
 const ch=(S.choices||[]).map(c=>`<div style="margin:8px 0"><div style="color:var(--mu);font-size:10px;letter-spacing:.14em;margin-bottom:4px">${c.l}</div><div class="sw" data-k="${c.k}">${c.o.map(o=>`<button data-v="${o[0]}" class="${o[0]===c.v?'on':''}">${o[1]}</button>`).join('')}</div></div>`).join('');
 const pres=(S.presets||[]).length?`<h3>TRY A CASE</h3><div class="pres">${S.presets.map((p,i)=>`<button data-i="${i}">${p.l}</button>`).join('')}</div>`:'';
 const vis=(S.vis||[{id:'a',h:380}]).map(v=>`<div class="cv" style="height:${v.h}px">${v.tag?`<div class="vtag">${v.tag}</div>`:''}<canvas id="lv_${v.id}"></canvas></div>`).join('');
 sc.innerHTML=`<h2 class="st">${S.title}</h2><div class="demo"><div class="ctl2"><h3>CONTROLS</h3>${pres}${rows}${ch}${S.how?`<div class="callout tip" style="margin-top:10px">${S.how}</div>`:''}</div><div class="vis">${vis}<div class="ro" id="lro"></div><div class="liveeq" id="leq"></div>${S.note?`<div class="callout tip">${S.note}</div>`:''}</div></div>`;
 const out=(inp)=>{ const s=S.sliders.find(x=>x.k===inp.dataset.k); inp.nextElementSibling.textContent=s.fmt?s.fmt(+inp.value):inp.value; inp.style.setProperty('--f',100*(inp.value-inp.min)/(inp.max-inp.min)+'%'); };
 const tok=GM.tok, seen={}; const run=()=>{ if(tok!==GM.tok) return; const C=S.calc(Sx); const els={}; (S.vis||[{id:'a'}]).forEach(v=>els[v.id]=sc.querySelector('#lv_'+v.id)); try{ S.draw(Sx,C,els); }catch(e){ console.error(e); } if(S.ro){ const it=S.ro(Sx,C); sc.querySelector('#lro').innerHTML=it.map(r=>`<div class="${r[3]||''}"><small>${r[0]}</small><span>${r[1]}<u>${r[2]||''}</u></span></div>`).join(''); } if(S.eq){ sc.querySelector('#leq').innerHTML='<b>LIVE CALCULATION</b>'+S.eq(Sx,C).map(e=>`<div class="eq">${e}</div>`).join(''); } if(S.react) S.react(Sx,C,(id,t,m)=>{ if(seen[id]) return; seen[id]=1; A.react&&A.react(id,t,m); }); };
 sc.querySelectorAll('input[type=range]').forEach(i=>{ out(i); i.oninput=()=>{ Sx[i.dataset.k]=+i.value; out(i); run(); }; });
 sc.querySelectorAll('.sw').forEach(w=>w.querySelectorAll('button').forEach(b=>b.onclick=()=>{ Sx[w.dataset.k]=b.dataset.v; w.querySelectorAll('button').forEach(x=>x.classList.toggle('on',x===b)); run(); }));
 sc.querySelectorAll('.pres button').forEach(b=>b.onclick=()=>{ const p=S.presets[+b.dataset.i]; Object.assign(Sx,p.v); sc.querySelectorAll('input[type=range]').forEach(i=>{ if(p.v[i.dataset.k]!=null){ i.value=p.v[i.dataset.k]; out(i); } }); sc.querySelectorAll('.sw').forEach(w=>{ if(p.v[w.dataset.k]!=null) w.querySelectorAll('button').forEach(x=>x.classList.toggle('on',x.dataset.v===p.v[w.dataset.k])); }); run(); if(p.say&&A.react) A.react('pr'+b.dataset.i+S.title,p.say,'think'); });
 setTimeout(run,30); window.addEventListener('resize',run,{once:true}); };
// ---------------- insertion helper
DP.add=(id,scenes,where)=>{ const L=(window.LEVELS||[]).find(l=>l.id===id); if(!L) return; scenes.forEach(s=>{ s.say=s.say||['Take your time with this one.']; s.mood=s.mood||['think']; });
 let i=L.scenes.findIndex(s=>s.t==='quiz'); if(where==='end'||i<0){ i=L.scenes.findIndex(s=>s.t==='badge'); if(i<0) i=L.scenes.length; } L.scenes.splice(i,0,...scenes); };
})();
