/* Copyright (c) 2026 Abie Badhurahman - CoRE MEMC. All rights reserved. See ../LICENSE.txt */
/* Mine water beaker: chemistry and settling engine. 1 L batch, 25 °C, so mg/L = mg.
   pH comes from charge balance. Constants: phreeqc.dat (Ni, Cr, Fe(OH)2 from minteq.v4). */
(function (root) {
const MW = {Na:22.99,Ca:40.08,Mg:24.305,Cl:35.453,S:96.06,C:61.017,Fe2:55.845,Fe3:55.845,Al:26.982,Mn:54.938,Ni:58.693,Cr6:51.996,Cr3:51.996,Ba:137.33,MnO4:54.938};
const EL = Object.keys(MW), p10 = x => Math.pow(10, x);
// oh:[log beta, charge]; so4: log K of the MSO4 pair; ks,n: M(OH)n + nH+ = M; w: g/mol of the solid
const MET = {
 Na:{z:1,oh:[],so4:.7}, Ca:{z:2,oh:[[-12.78,1]],so4:2.25,co3:3.224,hco3:11.435}, Mg:{z:2,oh:[[-11.44,1]],so4:2.37,co3:2.98,hco3:11.399,ks:16.84,n:2,w:58.32},
 Fe2:{z:2,oh:[[-9.5,1]],so4:2.25,ks:13.49,n:2,w:89.86}, Fe3:{z:3,oh:[[-2.19,2],[-5.67,1],[-12.56,0],[-21.6,-1]],so4:4.04,ks:4.891,n:3,w:106.87},
 Al:{z:3,oh:[[-5,2],[-10.1,1],[-16.9,0],[-22.7,-1]],so4:3.5,ks:10.8,n:3,w:78}, Mn:{z:2,oh:[[-10.59,1]],so4:2.25,ks:15.2,n:2,w:88.95},
 Ni:{z:2,oh:[[-9.9,1]],so4:2.3,ks:12.8,n:2,w:92.7}, Cr3:{z:3,oh:[[-4,2],[-9.65,1],[-16.2,0],[-27.4,-1]],so4:3,ks:9.35,n:3,w:103}, Ba:{z:2,oh:[],so4:2.7}};
const MK = Object.keys(MET);
const gam = (z, I) => { const s = Math.sqrt(I); return p10(-.509*z*z*(s/(1+s)-.3*Math.min(I,.7))); };

function spec(T, pH, I) {
  const g = [1,gam(1,I),gam(2,I),gam(3,I)], G = z => g[Math.abs(z)], H = p10(-pH);
  let aS = T.S*g[2]*.6, aC = 0, a = {}, d = {}, q = 0, ionic = 0;
  for (let k = 0; k < 40; k++) {
    for (const m of MK) { const t = MET[m]; if (!T[m]) { a[m]=0; d[m]=0; continue; }
      let s = 1/G(t.z); for (let i=0;i<t.oh.length;i++) { const [b,z]=t.oh[i], n=t.z-z; s += p10(b)/Math.pow(H,n)/G(z); }
      s += p10(t.so4)*aS/G(t.z-2); if (t.co3) s += p10(t.co3)*aC + p10(t.hco3)*H*aC/g[1];
      let x = T[m]/s; if (t.ks) x = Math.min(x, p10(t.ks)*Math.pow(H,t.n)); a[m]=x; d[m]=x*s; }
    let s = 1/g[2] + H*p10(1.988)/g[1]; for (const m of MK) s += a[m]*p10(MET[m].so4)/G(MET[m].z-2);
    const nS = T.S/s; let c = 1/g[2]+H*p10(10.329)/g[1]+H*H*p10(16.681);
    for (const m of ['Ca','Mg']) c += a[m]*(p10(MET[m].co3)+H*p10(MET[m].hco3)/g[1]);
    const nC = T.C/c, e = Math.abs(nS-aS)/(nS+1e-12)+Math.abs(nC-aC)/(nC+1e-12); aS = Math.sqrt(aS*nS)||nS; aC = aC?Math.sqrt(aC*nC):nC; if (e<1e-5) break;
  }
  let L = 0; const add = (c,z,l) => { q += c*z; ionic += c*z*z/2; L += c*Math.abs(z)*(l||60); };
  add(H/g[1],1,350); add(p10(-14)/H/g[1],-1,198); add(T.Cl,-1,76); add(T.MnO4,-1,61);
  add(aS/g[2],-2,80); add(H*p10(1.988)*aS/g[1],-1,52); add(aC/g[2],-2,72); add(H*p10(10.329)*aC/g[1],-1,44.5);
  const h6 = H*p10(6.51)*g[2]/g[1]; add(T.Cr6/(1+h6),-2,85); add(T.Cr6*h6/(1+h6),-1,40);
  for (const m of MK) { const t = MET[m], x = a[m]; if (!x) continue; add(x/G(t.z),t.z,m==='Na'?50:60);
    for (const [b,z] of t.oh) add(x*p10(b)/Math.pow(H,t.z-z)/G(z),z,40);
    add(x*p10(t.so4)*aS/G(t.z-2),t.z-2,35); if (t.co3) add(p10(t.hco3)*H*aC*x/g[1],1,40); }
  return {q, I:ionic, a, d, aS, aC, co2:H*H*p10(16.681)*aC, EC:L*1000*p10(-.62*Math.sqrt(ionic)/(1+Math.sqrt(ionic))), H};
}
function atPH(T, pH) { let I = .02, r; for (let i=0;i<8;i++) { r = spec(T,pH,I); if (Math.abs(r.I-I)<1e-5) break; I = r.I; } r.pH = pH; return r; }
function solve(T, guess) {
  let lo = 0, hi = 14; if (guess != null) { const l=Math.max(0,guess-.3),h=Math.min(14,guess+.3); if (atPH(T,l).q>0) lo=l; else hi=l; if (atPH(T,h).q<0) hi=Math.min(hi,h); else lo=Math.max(lo,h); }
  while (hi-lo > .0015) { const m=(lo+hi)/2; if (atPH(T,m).q>0) lo=m; else hi=m; }
  return atPH(T,(lo+hi)/2);
}
/* oxygen saturation, mg/L, fresh water at 1 atm, with a small salt correction */
const sat = (t,tds) => (14.652-.41022*t+.007991*t*t-.000077774*t*t*t)*Math.exp(-.0057*(tds||0)/1000);
const zero = () => Object.fromEntries(EL.map(k=>[k,0]));

/* Build a balanced water from what a person measures. Cations fill the gap; if anions are short, sulfate is raised. */
function make(w) {
  const T = zero(); T.Fe2=w.fe*w.fe2/100/MW.Fe2; T.Fe3=w.fe*(1-w.fe2/100)/MW.Fe3; T.Al=w.al/MW.Al; T.Mn=w.mn/MW.Mn; T.Ni=w.ni/MW.Ni; T.Cr6=w.cr/MW.Cr6;
  for (const k of EL) T[k]/=1000;
  T.S=w.so4/96060; const salt=w.nacl/58443; T.Na=salt; T.Cl=salt; const H=p10(-w.ph);
  const alk=w.ph>4.5?w.alk/50000:0; T.C = alk>0 ? Math.max(1e-5,alk-p10(w.ph-14))*(1+H/p10(-6.35)+p10(-10.33)/H)/(1+2*p10(-10.33)/H) : 1.5e-5;
  let raised=false, r, base=T.Na, add=0;
  let cap=.0125; const set=x=>{ T.Ca=Math.min(cap,x*.5/2); T.Mg=Math.min(.02,x*.3/2); T.Na=base+Math.max(0,x-2*T.Ca-2*T.Mg); };
  set(0); r=atPH(T,w.ph);
  if (r.q>0) { raised=true; let lo=T.S,hi=T.S+.3; for(let i=0;i<40;i++){T.S=(lo+hi)/2; if(atPH(T,w.ph).q>0)lo=T.S;else hi=T.S;} }
  else for (let j=0;j<8;j++) { let lo=0,hi=1.5; for(let i=0;i<34;i++){add=(lo+hi)/2;set(add); if(atPH(T,w.ph).q<0)lo=add;else hi=add;}
    r=atPH(T,w.ph); const o=Math.max(r.a.Ca*r.aC/p10(-8.48)/5, r.a.Ca*r.aS/p10(-4.58)); if(o<=1.02) break; cap=T.Ca/o; }
  const temp=w.temp??25, o2=Math.min(w.do??8,sat(temp,w.nacl));
  const s={T, temp, o2, salt:w.nacl, t:0, rpm:0, air:false, und:{}, h2o2:0, gyp:0, cal:0, bar:0, mno2:0, grit:0, S:w.tss*.45, C:w.tss*.55, C0:w.tss*.55, tss0:w.tss, F:0, X:0, q:1, pm:0, pac:0, alum:0, pam:0, raised, ro:false};
  s.w=solve(T,w.ph); s.pm=precip(s).mass; s.pH=s.w.pH; return s;
}
/* solids now present, mg/L, by element and as total mass */
function precip(s) { const o={}; let m=0; for (const k of MK) { const t=MET[k]; if(!t.ks) continue; const x=Math.max(0,s.T[k]-s.w.d[k]); o[k]=x; m+=x*t.w*1000; }
  m += (s.gyp*172.17+s.cal*100.09+s.bar*233.4+s.mno2*86.94)*1000; o.mass=m; return o; }

/* Reagents. ion: mol of each component per mol; mw: g/mol of the product; eff: share that reacts; k: dissolving rate, 1/min at full mixing */
const REA = {
 lime:{n:'Hydrated lime',f:'Ca(OH)₂',g:'Raise pH',mw:74.09,ion:{Ca:1},eff:.5,k:2},
 naoh:{n:'Caustic soda',f:'NaOH',g:'Raise pH',mw:40,ion:{Na:1},eff:1,k:8},
 soda:{n:'Soda ash',f:'Na₂CO₃',g:'Raise pH',mw:105.99,ion:{Na:2,C:1},eff:.6,k:4},
 cao:{n:'Quicklime',f:'CaO',g:'Raise pH',mw:56.08,ion:{Ca:1},eff:.5,k:1},
 caco3:{n:'Limestone powder',f:'CaCO₃',g:'Raise pH',mw:100.09,ion:{Ca:1,C:1},eff:.5,k:.12},
 h2so4:{n:'Sulfuric acid',f:'H₂SO₄',g:'Lower pH',mw:98.08,ion:{S:1},eff:1,k:8},
 co2:{n:'Carbon dioxide',f:'CO₂ gas',g:'Lower pH',mw:44.01,ion:{C:1},eff:.8,k:4},
 pac:{n:'PAC',f:'30% Al₂O₃ powder',g:'Settle solids',mw:169.9,ion:{Al:1,Cl:.9},eff:1,k:8},
 alum:{n:'Alum',f:'Al₂(SO₄)₃·14H₂O',g:'Settle solids',mw:594.4,ion:{Al:2,S:3},eff:1,k:6},
 pam:{n:'Polymer',f:'PAM flocculant',g:'Settle solids',mw:1,ion:{},eff:1,k:3},
 h2o2:{n:'Hydrogen peroxide',f:'H₂O₂, as 100%',g:'Oxidise',mw:34.01,ion:{},eff:1,k:8},
 kmno4:{n:'Permanganate',f:'KMnO₄',g:'Oxidise',mw:158.03,ion:{MnO4:1,Na:1},eff:1,k:4},
 bacl2:{n:'Barium chloride',f:'BaCl₂·2H₂O',g:'Remove sulfate',mw:244.3,ion:{Ba:1,Cl:2},eff:1,k:5}};
function put(s, id, mg) { const r=REA[id]; for (const k in r.ion) s.T[k]+=mg/r.mw/1000*r.ion[k];
  if(id==='pac')s.pac+=mg; if(id==='alum')s.alum+=mg; if(id==='pam')s.pam+=mg; if(id==='h2o2')s.h2o2+=mg/34010; }
function add(s, id, mg) { const e=REA[id].eff; s.und[id]=(s.und[id]||0)+mg*e; if(id!=='co2') s.grit+=mg*(1-e); s.S+=id!=='co2'?mg*(1-e):0; }

const need = (s,k) => (k==='pac'||k==='alum'?100:1)*Math.sqrt(Math.max(s.tss0,20)/477);   // jar-test optimum near 100 mg/L at TSS 477
function coag(s, P) { // share of clay that can be caught
  const al=P.Al*26982, sweep=Math.min(1.4,(al+P.Fe3*55845*.4)/9.1/need(s,'pac'));
  const okA=s.w.pH>4.8&&s.w.pH<8.6?1:.25, okP=s.w.pH>4.3&&s.w.pH<9.3?1:.3, xp=s.pac/need(s,'pac')*okP, xa=s.alum/need(s,'alum')*okA;
  const x=Math.max(xp+xa, sweep*.9), r=xp>=xa&&xp>0?.007:.045; let f=(1-r)*(1-Math.exp(-15*x)); if(x>1.6) f*=Math.exp(-.22*(x-1.6)); return f; }

function step(s, dt) {
  const T=s.T, r=s.rpm, mix=.03+.97*Math.min(1,r/120), ph=s.w.pH; s.t+=dt;
  for (const id in s.und) { let u=s.und[id]; if(u<=0){delete s.und[id];continue;} let k=REA[id].k*(id==='co2'?Math.max(.6,mix):mix);
    if(id==='caco3'){ const om=s.w.a.Ca*s.w.aC/p10(-8.48); k*=Math.max(0,1-om)*(1+3*Math.max(0,5-ph)); } const x=u<.02&&k>.1?u:u*(1-Math.exp(-k*dt)); put(s,id,x); s.und[id]=u-x; }
  const kla=s.air?.7:.008+.07*Math.min(2,r/120);
  let c=Math.min(T.Fe2/3,T.Cr6)*(1-Math.exp(-4*dt)); T.Fe2-=3*c; T.Fe3+=3*c; T.Cr6-=c; T.Cr3+=c;
  c=Math.min(T.Fe2,2*s.h2o2)*(1-Math.exp(-6*dt)); T.Fe2-=c; T.Fe3+=c; s.h2o2-=c/2;
  c=Math.min(T.Fe2/3,T.MnO4)*(1-Math.exp(-6*dt)); T.Fe2-=3*c; T.Fe3+=3*c; T.MnO4-=c; s.mno2+=c;
  c=Math.min(T.Mn/3,T.MnO4/2)*(1-Math.exp(-.6*Math.min(1,p10(.5*(ph-7)))*dt)); T.Mn-=3*c; T.MnO4-=2*c; s.mno2+=5*c;
  // oxygen: in from air or bubbles, out to iron(II), 1 mg O2 per 7 mg Fe. Oxidation is about 10 times faster per 15 °C.
  const oh=p10(ph-14), cs=sat(s.temp,s.salt), kf=8e13*oh*oh*.21*p10((s.temp-25)/15)*s.o2/cs; s.o2=cs-(cs-s.o2)*Math.exp(-kla*dt);
  c=Math.min(T.Fe2*(1-Math.exp(-Math.min(60,kf)*dt)),s.o2*.98/8000); T.Fe2-=c; T.Fe3+=c; s.o2-=c*8000;
  T.C=Math.max(1e-6,T.C-(s.w.co2-1.35e-5)*(1-Math.exp(-kla*.6*dt)));
  // salts that precipitate at a finite rate
  const salt=(A,B,om,key,k,lim)=>{ if(om<=lim&&(om>=1||s[key]<=0)) return; const Kc=T[A]*T[B]/om,b=T[A]+T[B],q=T[A]*T[B]-Kc,ds=b*b-4*q; let x=(b-Math.sqrt(Math.max(0,ds)))/2; x*=1-Math.exp(-k*dt); if(x<0)x=Math.max(x,-s[key]); T[A]-=x;T[B]-=x;s[key]+=x; };
  salt('Ca','S',s.w.a.Ca*s.w.aS/p10(-4.58),'gyp',.25,1.15); salt('Ca','C',s.w.a.Ca*s.w.aC/p10(-8.48),'cal',.08,6); salt('Ba','S',s.w.a.Ba*s.w.aS/p10(-9.97),'bar',6,1);
  const P0=s.pm; s.w=solve(T,ph); const P=precip(s); s.P=P;
  if(P.mass>P0) s.q=(s.q*P0+P.mass-P0)/P.mass; s.pm=P.mass; if(P.mass<1e-6)s.q=1;
  // solids: S silt, C clay colloid, F floc, X settled; q = suspended share of precipitate
  const G=r<5?.04:Math.exp(-Math.pow(Math.log(r/55)/1.0,2)), pam=Math.min(1,s.pam/2)*(s.pam>12?.6:1), f=coag(s,P), stay=s.C0*(1-f);
  c=Math.max(0,s.C-stay)*(1-Math.exp(-(.35+.5*pam)*G*dt)); s.C-=c; s.F+=c; c=s.S*f*(1-Math.exp(-(.35+.5*pam)*G*dt)); s.S-=c; s.F+=c;
  if(r>180){ c=s.F*(1-Math.exp(-.004*(r-180)*(1-.5*pam)*dt)); s.F-=c; s.C+=c; }
  const down=1/(1+Math.pow(r/22,2)), up=r>90?.012*(r-90):0; const st=(k)=>1-Math.exp(-k*down*dt);
  c=s.S*st(.16); s.S-=c; s.X+=c; c=s.C*st(.0015); s.C-=c; s.C0-=c; s.X+=c; c=s.F*st(.5+.8*pam); s.F-=c; s.X+=c;
  s.q=s.q>.006?s.q-(s.q-.006)*st(.22+.6*pam):s.q;
  if(up){ const e=1-Math.exp(-up*dt); c=s.X*e; s.X-=c; s.F+=c; s.q+=(1-s.q)*e; }
  s.pH+=(s.w.pH-s.pH)*(1-Math.exp(-3*dt)); // electrode lag
}
function read(s) { const w=s.w,T=s.T,P=s.P||(s.P=precip(s)), q=s.q, u=1000; let tds=0; for(const k of EL) tds+=(k in w.d?w.d[k]:T[k])*(k==='MnO4'?118.9:k==='Cr6'?116:MW[k])*u; let und=0; for(const k in s.und) if(k==='lime'||k==='cao'||k==='caco3')und+=s.und[k];
  const tss=s.S+s.C+s.F+q*P.mass+und;
  return {pH:s.pH, temp:s.temp, DO:s.o2, EC:w.EC, TDS:tds, TSS:tss, NTU:.35*s.S+2*s.C+.8*s.F+.9*q*P.mass+.5*und,
   Fe:(w.d.Fe2+w.d.Fe3+q*(P.Fe2+P.Fe3))*55845, FeD:(w.d.Fe2+w.d.Fe3)*55845, Mn:(w.d.Mn+T.MnO4+q*(P.Mn+s.mno2))*54938, MnD:(w.d.Mn+T.MnO4)*54938, Al:w.d.Al*26982, AlT:(w.d.Al+q*P.Al)*26982,
   Ni:w.d.Ni*58693, Cr:T.Cr6*51996, SO4:T.S*96060, Cl:T.Cl*35453, Ba:T.Ba*137330, sludge:s.X+(1-q)*P.mass,
   acid:Math.max(0,50*(p10(-w.pH)+3*(w.d.Fe3+(w.pH<6.5?w.d.Al:0))+2*(w.d.Fe2+w.d.Mn))*1000), alk:Math.max(0,50*(w.aC?1:0)*alkOf(s)*1000)}; }
function alkOf(s){ const w=s.w,g1=gam(1,w.I),g2=gam(2,w.I); return p10(w.pH-14)/g1-w.H/g1+w.H*p10(10.329)*w.aC/g1+2*w.aC/g2; }
function decant(s){ const k=1-s.q,P=precip(s); for(const m in P) if(m!=='mass') s.T[m]-=P[m]*k; for(const m of['gyp','cal','bar','mno2']) s[m]*=s.q; s.X=0; s.q=1; s.w=solve(s.T,s.w.pH); s.P=precip(s); s.pm=s.P.mass; }
function ro(s){ for(const k of EL) s.T[k]*=k==='C'?.1:(k==='Na'||k==='Cl')?.03:.01; // keep the permeate electroneutral on Na or Cl
  for(const m of['gyp','cal','bar','mno2','S','C','C0','F','X','grit'])s[m]=0; s.pac=s.alum=s.pam=0; s.h2o2=0; s.und={}; s.tss0=0; s.salt=0;
  const d=atPH(s.T,6.2).q; if(d>0)s.T.Cl+=d; else s.T.Na-=d; s.w=solve(s.T); s.pH=s.w.pH; s.P=precip(s); s.pm=0; s.q=1; s.ro=true; }
const copy = s => JSON.parse(JSON.stringify(s));
/* bench titration in the head: everything dissolved, iron(II) oxidised if asked */
function titr(s, id, mg, ox) { const c=copy(s); for(const k in c.und) put(c,k,c.und[k]); c.und={}; put(c,id,mg*REA[id].eff); if(ox){c.T.Fe3+=c.T.Fe2;c.T.Fe2=0;} return solve(c.T); }
function doseFor(s, id, target, ox) { let lo=0,hi=20000; const upw=REA[id].g==='Raise pH'; if(upw? titr(s,id,0,ox).pH>=target : titr(s,id,0,ox).pH<=target) return 0;
  const e=titr(s,id,hi,ox).pH; if(upw?e<target:e>target) return null; for(let i=0;i<22;i++){const m=(lo+hi)/2,p=titr(s,id,m,ox).pH; if(upw?p<target:p>target)lo=m;else hi=m;} return hi; }
/* What to do next: used by the hints and by the automatic run. L = limits {lo,hi,TSS,Fe,FeD,Mn,Ni,Cr,SO4,TDS} */
function fails(s,L){ const r=read(s),o=[]; if(s.w.pH<L.lo)o.push('low'); if(s.w.pH>L.hi)o.push('high'); for(const k of['TSS','Fe','FeD','Mn','Ni','Cr','SO4','TDS']) if(L[k]!=null&&r[k]>L[k]) o.push(k); return o; }
/* alkalinity a coagulant or oxidant uses, mg CaCO3 per mg of product */
const USE = {pac:.9*50/169.9, alum:6*50/594.4, feso4:3*50/278};
function after(s,id,mg){ const c=copy(s); for(const k in c.und) put(c,k,c.und[k]); c.und={}; if(id==='feso4'){const x=Math.min(mg/278000/3,c.T.Cr6);put(c,id,mg);c.T.Cr6-=x;c.T.Cr3+=x;c.T.Fe3+=c.T.Fe2;c.T.Fe2=0;} else put(c,id,mg*REA[id].eff); return c; }
function next(s,L){ const f=fails(s,L),r=read(s),h=k=>f.includes(k); if(!f.length) return null;
  const solids=(s.q>.05&&s.pm>20)||s.F>20, settle=[[50,20],[0,30]];
  if(h('Cr')) return {id:'feso4',mg:21*r.Cr,run:[[120,5]],why:'cr'};
  const feD=(h('Fe')||h('FeD'))&&r.FeD>.5*(L.Fe||L.FeD), mnD=h('Mn')&&r.MnD>.8*L.Mn, niD=h('Ni'), lim=(ks,l,w)=>(ks-Math.log10(.3*l/w/1000))/2;
  const n=need(s,'pac'), own=s.q*s.pm+s.F>.5*r.TSS, mud=h('TSS')&&!own&&s.pac<.8*n;
  if(h('low')||feD||((mnD||niD)&&!mud)) { const t=mnD?lim(15.2,L.Mn,54.94)+.1:niD?lim(12.8,L.Ni,58.69)+.1:feD&&s.T.Fe2*55845>3?8.5:7.6;
    if(s.w.pH<t-.08) { const mg=doseFor(s,'lime',t,true); if(mg>2) return {id:'lime',mg:mg*1.02,air:s.T.Fe2*55845>5,run:[[120,s.T.Fe2*55845>5?10:4]],why:mnD?'mn':niD?'ni':feD?'fe':'acid',t}; }
    if(feD) return {air:true,run:[[120,15]],why:'air'}; }
  if(mud) { const c=after(s,'pac',n); if(solve(c.T).pH<6.5) return {id:'lime',mg:doseFor(c,'lime',7.1,false),run:[[120,3]],why:'alk',use:n*USE.pac};
    return {id:'pac',mg:n,id2:'pam',mg2:5,run:[[120,1],[50,15],[0,20]],why:'tss'}; }
  if(solids&&(h('high')||h('TSS')||h('Fe')||h('Mn')||h('TDS'))) return {run:settle,decant:true,why:'settle'};
  if(h('high')) { const mg=doseFor(s,'co2',7.8,false); return mg==null?{id:'h2so4',mg:doseFor(s,'h2so4',7.8,false),run:[[120,3]],why:'base'}:{id:'co2',mg,run:[[120,3]],why:'base'}; }
  if(h('TSS')||h('Fe')||h('Mn')) return {run:[[50,10],[0,40]],why:'wait'};
  if(h('TDS')) return {ro:true,run:[],why:'salt'};
  if(h('SO4')) return {id:'bacl2',mg:2.55*(r.SO4-.8*L.SO4),run:[[120,5],[50,10],[0,30]],why:'so4'};
  return null; }
root.Beaker={sat,fails,next,after,USE,MW,REA,make,step,add,read,copy,titr,doseFor,decant,ro,solve,atPH,need,precip};
})(typeof window==='undefined'?module.exports:window);
