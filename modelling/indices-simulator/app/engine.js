// Simulation engine: linear surface mixing, observing conditions, synthetic mine scene, detection test.
const EM=Object.fromEntries(DB.em.map(e=>[e.id,e])),K=DB.keys,KI=Object.fromEntries(K.map((k,i)=>[k,i]));
const NAMES={canopy:'Green canopy',water:'Sediment-laden water',...Object.fromEntries(DB.em.map(e=>[e.id,e.n]))};
const COLORS={canopy:'#2f8f3a',water:'#b08a55',...Object.fromEntries(DB.em.map(e=>[e.id,e.c]))};
function rng(s){return()=>{s=s+0x6D2B79F5|0;let t=Math.imul(s^s>>>15,1|s);t=t+Math.imul(t^t>>>7,61|t)^t;return((t^t>>>14)>>>0)/4294967296}}
function gauss(r){return Math.sqrt(-2*Math.log(1-r()))*Math.cos(6.283185307*r())}
function loc(a,x){x=Math.min(a[a.length-1],Math.max(a[0],x));let i=0;while(i<a.length-2&&x>a[i+1])i++;return[i,(x-a[i])/(a[i+1]-a[i])]}
// Canopy: trilinear interpolation in the PROSAIL table (LAI, chlorophyll, leaf water)
function canopy(p,key){const V=DB.veg,[i,a]=loc(V.lai,p.lai),[j,b]=loc(V.cab,p.cab),[k,c]=loc(V.cw,p.cw),nj=V.cab.length,nk=V.cw.length,n=V.v[0][key].length,o=new Float64Array(n);
 for(let q=0;q<8;q++){const di=q&1,dj=q>>1&1,dk=q>>2,w=(di?a:1-a)*(dj?b:1-b)*(dk?c:1-c);if(!w)continue;const s=V.v[((i+di)*nj+j+dj)*nk+k+dk][key];for(let m=0;m<n;m++)o[m]+=w*s[m]}return o}
// Water: measured clay suspensions, interpolated in log concentration
function water(t,key){const x=DB.tss.x.map(Math.log),[i,a]=loc(x,Math.log(t)),A=DB.tss.v[i][key],B=DB.tss.v[i+1][key];return A.map((v,m)=>v*(1-a)+B[m]*a)}
function spec(id,p,key){return id==='canopy'?canopy(p,key):id==='water'?water(p.tss,key):EM[id][key]}
function mix(p,key='b'){let S=0,o=null;for(const[id,w]of p.m){if(w<=0)continue;S+=w;const s=spec(id,p,key);o=o||new Float64Array(s.length);for(let i=0;i<s.length;i++)o[i]+=w*s[i]}
 if(!o)return new Float64Array(key==='b'?12:DB.wl[2]);for(let i=0;i<o.length;i++)o[i]/=S*1e4;return o}
const HZ=DB.centre.map(l=>(492/l)**2);
// Conditions: il illumination, haze residual at B2, noise multiplier, off = forgotten BOA_ADD_OFFSET
function observe(r,c,il,g){const o=new Float64Array(12);for(let i=0;i<12;i++){let v=r[i]*il;v+=c.haze*HZ[i];if(g)v+=g[i]*c.noise*(.003+.02*v);if(c.off)v+=.1;o[i]=Math.max(1e-4,v)}return o}
for(const x of IX)x.a=x.u.map(k=>KI[k]);
function ev(x,o){const v=x.fn(...x.a.map(i=>o[i]));return Number.isFinite(v)?v:NaN}
const med=a=>{a.sort((x,y)=>x-y);const n=a.length;return n?(n%2?a[n>>1]:(a[n/2-1]+a[n/2])/2):NaN};
// Synthetic scene
const SW=150,SH=100;
const SCENE=(()=>{const r=rng(11),G=[];for(let i=0;i<4096;i++)G.push(r());
 const vn=(x,y)=>{const i=Math.floor(x),j=Math.floor(y),f=x-i,g=y-j,u=f*f*(3-2*f),v=g*g*(3-2*g),h=(a,b)=>G[(a&63)+(b&63)*64];return(h(i,j)*(1-u)+h(i+1,j)*u)*(1-v)+(h(i,j+1)*(1-u)+h(i+1,j+1)*u)*v};
 const fb=(x,y)=>.55*vn(x,y)+.3*vn(2*x+7,2*y+3)+.15*vn(4*x+1,4*y+9);
 const ell=(u,v,a,b,p,q)=>Math.hypot((u-a)/p,(v-b)/q);
 const seg=(u,v,L)=>{let d=9;for(let i=0;i<L.length-1;i++){const[a,b]=L[i],[c,e]=L[i+1],k=Math.max(0,Math.min(1,((u-a)*(c-a)+(v-b)*(e-b))/((c-a)**2+(e-b)**2)));d=Math.min(d,Math.hypot((u-a-k*(c-a))*1.5,v-b-k*(e-b)))}return d};
 const out=[],strips=[.25,.5,1,1.5,2.5,4];
 for(let y=0;y<SH;y++)for(let x=0;x<SW;x++){const u=x/SW,v=y/SH,n=fb(u*9,v*6),n2=fb(u*22+5,v*15),w=(n-.5)*.35;
  let h=(fb(u*9+.12,v*6+.1)-n)*7,il=1+Math.max(-.35,Math.min(.25,h)),p={m:[['canopy',1]],lai:3.5+4*n,cab:38+30*n2,cw:.012+.012*n,tss:.5},z='Forest';
  const pit=ell(u,v,.33,.42,.2,.28)+w,dump=ell(u,v,.68,.3,.19,.2)+w,lat=ell(u,v,.13,.78,.115,.13)+w,burn=ell(u,v,.92,.1,.09,.12)+w,paf=ell(u,v,.74,.26,.07,.08)+w;
  if(burn<1){z='Burnt area';p.m=[['burn',.8],['drygrass',.2*n2+.05],['canopy',.1]];p.lai=1}
  if(lat<1){z='Laterite stripping';p.m=lat<.45?[['serp',.6],['red',.3],['goe',.1]]:[['red',.6],['goe',.25],['hem',.1+.1*n2]]}
  if(dump<1){z='Overburden dump';p.m=[['brown',.35+.4*n2],['shale',.5],['kao',.05]];il*=1+.22*Math.sin(dump*22)}
  if(paf<1){z='Acid-forming patch';p.m=[['jar',.35*(1.1-paf)+.05],['schw',.12],['shale',.5],['brown',.25]]}
  if(seg(u,v,[[.76,.3],[.8,.42],[.79,.57]])<.016){z='Iron-stained seep';p.m=[['schw',.5],['goe',.2],['shale',.3]]}
  if(pit<1){z='Pit wall';p.m=[['shale',.65],['brown',.3],['tail',.15]];il*=1+.3*Math.sin(pit*26)*(u<.33?1:-.8);if(pit<.42){z='Pit rim';p.m=[['shale',.6],['jar',.15],['goe',.15]];il=1}if(pit<.36){z='Pit lake';p.m=[['clear',.7],['water',.3]];p.tss=.6;il=1}}
  if(u>.47&&u<.71&&v>.56&&v<.78){const i=Math.floor((u-.47)/.04);z='Reclamation, LAI '+strips[i];p={m:[['canopy',.9],['drygrass',.1]],lai:strips[i],cab:35+15*n2,cw:.013,tss:.5};il=1}
  if(seg(u,v,[[.5,.42],[.58,.5],[.44,.52],[.4,.62]])<.012||seg(u,v,[[.52,.2],[.5,.42]])<.012){z='Haul road';p.m=[['brown',.7],['kao',.1],['shale',.2]];il=1}
  if(u>.49&&u<.565&&v>.08&&v<.2){z='Plant site';p.m=[[(x>>2)+(y>>2)&1?'conc':'asph',1]];il=1}
  for(let i=0;i<3;i++){const a=.755+i*.075;if(u>a&&u<a+.06&&v>.58&&v<.7){z='Settling pond '+(i+1);p.m=[['water',1]];p.tss=[14,4,.8][i];il=1}}
  if(Math.abs(v-(.9+.035*Math.sin(u*9)))<.022){z='River';const s=u>.9?.6:.12;p.m=[['clear',1-s],['water',s]];p.tss=u>.9?.8:.5;il=1}
  p.il=il;p.z=z;out.push(p)}
 return out})();
const CLEAN=SCENE.map(p=>mix(p));
const NOISE=(()=>{const r=rng(5);return SCENE.map(()=>Float64Array.from({length:12},()=>gauss(r)))})();
// Families: Spearman |rho| >= 0.99 across the noise-free scene
const FAM=(()=>{const r=rng(3),S=[];for(let i=0;i<450;i++)S.push(Math.floor(r()*SCENE.length));const O=S.map(i=>CLEAN[i]);
 const R=IX.map(x=>{const v=O.map(o=>ev(x,o));if(v.some(q=>q!==q))v.forEach((q,i)=>{if(q!==q)v[i]=-1e9});const id=v.map((_,i)=>i).sort((a,b)=>v[a]-v[b]),k=new Float64Array(v.length);for(let i=0;i<id.length;){let j=i;while(j<id.length&&v[id[j]]===v[id[i]])j++;for(let q=i;q<j;q++)k[id[q]]=(i+j-1)/2;i=j}
  let m=0,s=0;for(const q of k)m+=q/k.length;for(const q of k)s+=(q-m)**2;s=Math.sqrt(s)||1;return k.map(q=>(q-m)/s)});
 const rho=(a,b)=>{let s=0;for(let i=0;i<R[a].length;i++)s+=R[a][i]*R[b][i];return s};
 const tw=IX.map((_,i)=>IX.map((_,j)=>j).filter(j=>j!==i&&Math.abs(rho(i,j))>=.99)),lead=[];IX.forEach((_,i)=>{if(!lead.some(l=>Math.abs(rho(i,l))>=.99))lead.push(i)});
 return{tw,n:lead.length,rho}})();
// Detection: can index x tell "pixel + f target" from "pixel"? Robust d' over repeated looks.
const DN=120,DG=(()=>{const r=rng(9);return[0,1].map(()=>Array.from({length:DN},()=>({g:Float64Array.from({length:12},()=>gauss(r)),i:gauss(r)})))})();
const FR=[.01,.02,.03,.05,.075,.1,.15,.2,.3,.5,.75,1];
function target(id){return id==='muddy'?mix({m:[['water',1]],tss:5}):id==='canopy'?mix({m:[['canopy',1]],lai:4,cab:45,cw:.015}):mix({m:[[id,1]]})}
function detect(p,tid,c){const b=mix(p),t=target(tid);
 const look=(r,S)=>S.map(d=>observe(r,c,p.il*c.sun*Math.max(.3,1+c.shade*d.i),d.g));
 const st=(x,O)=>{const v=[];for(const o of O){const q=ev(x,o);if(q===q)v.push(q)}if(v.length<DN*.9)return[NaN,NaN];const m=med(v);return[m,1.4826*med(v.map(q=>Math.abs(q-m)))]};
 const B=look(b,DG[0]),T=FR.map(f=>look(b.map((v,i)=>v*(1-f)+t[i]*f),DG[1]));
 return IX.map(x=>{const[m0,s0]=st(x,B),d=T.map(O=>{const[m,s]=st(x,O),sd=Math.sqrt((s*s+s0*s0)/2);return m!==m||m0!==m0||sd<1e-12?0:Math.min(999,Math.abs(m-m0)/sd)});
  let lim=NaN;for(let i=FR.length-1;i>=0&&d[i]>=3;i--)lim=FR[i];return{d,lim}})}
