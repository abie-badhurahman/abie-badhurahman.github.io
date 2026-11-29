(function(){
const g=9.81,gw=9810,$=id=>document.getElementById(id);
const ID=(document.documentElement.lang||'').slice(0,2)==='id',tr=(en,id)=>ID?id:en,dn=v=>ID?String(v).replace('.',','):String(v);
const MAT=[
 [tr("Concrete, trowel finish","Beton, finishing roskam"),0.013,4.6],[tr("Concrete, unfinished","Beton, tanpa finishing"),0.017,4.6],[tr("Shotcrete (gunite), good section","Shotcrete (gunite), penampang baik"),0.019,4.6],
 [tr("Cement rubble masonry (no V limit set)","Pasangan batu kali dengan semen (tanpa batas V)"),0.025,null],[tr("Earth, straight, uniform, clean (recent)","Tanah, lurus, seragam, bersih (baru)"),0.018,0.76],[tr("Earth, clean, after weathering","Tanah, bersih, setelah lapuk"),0.022,0.76],
 [tr("Earth with short grass, few weeds","Tanah dengan rumput pendek, sedikit gulma"),0.027,0.76],[tr("Earth, gravel, uniform section, clean","Tanah, kerikil, penampang seragam, bersih"),0.025,0.76],[tr("Dragline-excavated, no vegetation","Galian dragline, tanpa vegetasi"),0.028,0.76],
 [tr("Rock cut, smooth and uniform","Galian batuan, halus dan seragam"),0.035,3.0],[tr("Rock cut, jagged and irregular","Galian batuan, bergerigi dan tidak teratur"),0.040,3.0],
 [tr("Unmaintained, dense weeds as high as flow","Tidak dirawat, gulma lebat setinggi aliran"),0.080,0.76],[tr("Custom (type n and V max)","Manual (isi n dan V maks)"),null,null]];
const ms=$('ocMat');MAT.forEach((m,i)=>{const o=document.createElement('option');o.value=i;o.textContent=m[0]+(m[1]?` (n ${dn(m[1].toFixed(3))})`:'');ms.appendChild(o)});ms.value=5;
let mode='an';
function geom(sh,y,b,z,D){
 if(sh==='circ'){y=Math.min(y,D);const th=2*Math.acos(1-2*y/D);const A=D*D/8*(th-Math.sin(th));const P=D*th/2;const T=D*Math.sin(th/2);return{A,P,T:Math.max(T,1e-9)}}
 if(sh==='rect')z=0; if(sh==='tri')b=0;
 return{A:(b+z*y)*y,P:b+2*y*Math.sqrt(1+z*z),T:b+2*z*y}}
function flow(sh,y,b,z,D,n,S){const G=geom(sh,y,b,z,D);const R=G.A/G.P;const V=Math.pow(R,2/3)*Math.sqrt(S)/n;return{...G,R,V,Q:V*G.A,Fr:V/Math.sqrt(g*G.A/G.T),Dh:G.A/G.T,tau:gw*R*S,E:y+V*V/(2*g)}}
function bis(f,lo,hi){let flo=f(lo);for(let i=0;i<200;i++){const m=(lo+hi)/2,fm=f(m);if((fm>0)===(flo>0)){lo=m;flo=fm}else hi=m;if(hi-lo<1e-7)break}return(lo+hi)/2}
function normal(sh,Q,b,z,D,n,S){
 let hi=sh==='circ'?0.938*D:1;
 if(sh==='circ'){if(flow(sh,hi,b,z,D,n,S).Q<Q)return null}
 else{let k=0;while(flow(sh,hi,b,z,D,n,S).Q<Q&&k<60){hi*=2;k++}}
 return bis(y=>flow(sh,y,b,z,D,n,S).Q-Q,1e-6,hi)}
function critical(sh,Q,b,z,D){const hi=sh==='circ'?0.999*D:50;const f=y=>{const G=geom(sh,y,b,z,D);return Q*Q*G.T/(g*G.A**3)-1};if(f(hi)>0)return null;return bis(f,1e-6,hi)}
function freeboard(y,Q){const t=$('ocFb').value;if(t==='fix')return +$('ocFbv').value;if(t==='pct')return 0.25*y;
 const lq=Math.log(Math.max(Q,1e-6)),a=Math.log(0.57),c=Math.log(85);let C=1.5+(lq-a)/(c-a);C=Math.min(2.5,Math.max(1.5,C));
 const yft=y/0.3048;return Math.sqrt(C*yft)*0.3048}
const f=(v,d=3)=>isFinite(v)?(+v).toLocaleString(ID?'id-ID':'en-US',{maximumFractionDigits:d,minimumFractionDigits:d}):'–';
function regime(Fr){return Fr<0.8?`<span class="ok">${tr('subcritical','subkritis')}</span>`:Fr<1?`<span class="bad">${tr('near-critical (unstable surface)','mendekati kritis (muka air tidak stabil)')}</span>`:`<span class="bad">${tr('supercritical','superkritis')}</span>`}
function rows(r,extra){let h='';for(const [k,v,u] of r)h+=`<tr><td>${k}</td><td class="v">${v}</td><td>${u||''}</td></tr>`;$('ocTab').innerHTML=h+(extra||'')}
function drawSec(sh,y,b,z,D,F){
 const s=$('ocSec');const H=y+(F||0);let W,Hh;
 if(sh==='circ'){W=D;Hh=D}else{const zz=sh==='rect'?0:z,bb=sh==='tri'?0:b;W=bb+2*zz*H;Hh=H}
 const sc=Math.min(360/Math.max(W,0.01),180/Math.max(Hh,0.01));const ox=210,oy=210;
 let svg=`<line x1="10" y1="${oy}" x2="410" y2="${oy}" stroke="#ccc"/>`;
 if(sh==='circ'){const R=D/2*sc,cy=oy-R;const th=2*Math.acos(1-2*Math.min(y,D)/D),half=Math.sin(th/2)*R,yw=oy-Math.min(y,D)*sc;
  svg+=`<circle cx="${ox}" cy="${cy}" r="${R}" fill="none" stroke="#555" stroke-width="2"/>`;
  svg+=`<path d="M ${ox-half} ${yw} A ${R} ${R} 0 ${y>D/2?1:0} 0 ${ox+half} ${yw} Z" fill="#1f5f5b" opacity=".45"/>`;
  svg+=`<text x="${ox+R+6}" y="${cy}" font-size="12" fill="#555">D ${f(D,2)} m</text><text x="${ox}" y="${yw-6}" font-size="12" text-anchor="middle" fill="#1f5f5b">y ${f(y,2)} m</text>`}
 else{const zz=sh==='rect'?0:z,bb=sh==='tri'?0:b;const xb=bb/2*sc,xt=(bb/2+zz*H)*sc,xw=(bb/2+zz*y)*sc,yt=oy-H*sc,yw=oy-y*sc;
  svg+=`<polygon points="${ox-xw},${yw} ${ox+xw},${yw} ${ox+xb},${oy} ${ox-xb},${oy}" fill="#1f5f5b" opacity=".45"/>`;
  svg+=`<polyline points="${ox-xt-20},${yt} ${ox-xt},${yt} ${ox-xb},${oy} ${ox+xb},${oy} ${ox+xt},${yt} ${ox+xt+20},${yt}" fill="none" stroke="#555" stroke-width="2"/>`;
  if(F)svg+=`<line x1="${ox-xt}" y1="${yt}" x2="${ox+xt}" y2="${yt}" stroke="#c9a227" stroke-dasharray="5 4"/><text x="${ox}" y="${yt-6}" font-size="12" text-anchor="middle" fill="#9a7b12">${tr('freeboard','jagaan')} ${f(F,2)} m · ${tr('top width','lebar atas')} ${f(bb+2*zz*H,2)} m</text>`;
  svg+=`<text x="${ox}" y="${oy+16}" font-size="12" text-anchor="middle" fill="#555">${bb>0?'b '+f(bb,2)+' m':''}${zz>0?(bb>0?' · ':'')+'z '+f(zz,2)+':1':''}</text><text x="${ox+xw+6}" y="${(yw+oy)/2}" font-size="12" fill="#1f5f5b">y ${f(y,2)} m</text>`}
 s.innerHTML=svg}
function vlim(){const m=MAT[+ms.value];return m[1]===null?(+$('ocVmax').value||null):m[2]}
function analyse(sh,b,z,D,n,S){
 const y=+$('ocY').value;if(!(y>0)){msg(tr('Enter a flow depth above zero.','Masukkan kedalaman aliran di atas nol.'),1);return}
 const r=flow(sh,y,b,z,D,n,S);const yc=critical(sh,r.Q,b,z,D);const vm=vlim();
 msg(tr(`At y = ${f(y,2)} m the channel carries <b>${f(r.Q,3)} m³/s</b> at ${f(r.V,2)} m/s; flow is ${regime(r.Fr)}.`,`Pada y = ${f(y,2)} m saluran mengalirkan <b>${f(r.Q,3)} m³/s</b> dengan kecepatan ${f(r.V,2)} m/s; aliran ${regime(r.Fr)}.`)+(vm&&r.V>vm?tr(` <span class="bad">Velocity exceeds the ${f(vm,2)} m/s limit for this lining.</span>`,` <span class="bad">Kecepatan melampaui batas ${f(vm,2)} m/s untuk lapisan ini.</span>`):''),vm&&r.V>vm||r.Fr>0.8);
 rows([[tr("Discharge Q","Debit Q"),f(r.Q,3),"m³/s"],[tr("Velocity V","Kecepatan V"),f(r.V,2),"m/s"],[tr("Flow area A","Luas aliran A"),f(r.A,3),"m²"],[tr("Wetted perimeter P","Keliling basah P"),f(r.P,3),"m"],[tr("Hydraulic radius R","Jari-jari hidraulik R"),f(r.R,3),"m"],[tr("Top width T","Lebar atas T"),f(r.T,2),"m"],[tr("Froude number","Bilangan Froude"),f(r.Fr,2),""],[tr("Critical depth y<sub>c</sub>","Kedalaman kritis y<sub>c</sub>"),yc?f(yc,3):'–',"m"],[tr("Bed shear stress τ = γRS","Tegangan geser dasar τ = γRS"),f(r.tau,1),"N/m²"],[tr("Specific energy E","Energi spesifik E"),f(r.E,3),"m"]]);
 drawSec(sh,y,b,z,D,0)}
function normalMode(sh,b,z,D,n,S){
 const Q=+$('ocQ').value;if(!(Q>0)){msg(tr('Enter a design flow above zero.','Masukkan debit rencana di atas nol.'),1);return}
 const y=normal(sh,Q,b,z,D,n,S);if(y===null){msg(tr(`<span class="bad">The pipe cannot carry ${f(Q,2)} m³/s partly full at this slope (maximum ${f(flow(sh,0.938*D,b,z,D,n,S).Q,2)} m³/s). Use a larger diameter or steeper slope.</span>`,`<span class="bad">Pipa tidak dapat mengalirkan ${f(Q,2)} m³/s dalam keadaan terisi sebagian pada kemiringan ini (maksimum ${f(flow(sh,0.938*D,b,z,D,n,S).Q,2)} m³/s). Gunakan diameter lebih besar atau kemiringan lebih curam.</span>`),1);$('ocTab').innerHTML='';return}
 const r=flow(sh,y,b,z,D,n,S);const yc=critical(sh,Q,b,z,D);const F=sh==='circ'?0:freeboard(y,Q);const vm=vlim();
 const slope=yc&&y<yc?tr('steep (normal depth below critical)','curam (kedalaman normal di bawah kritis)'):tr('mild (normal depth above critical)','landai (kedalaman normal di atas kritis)');
 msg(tr(`Normal depth <b>${f(y,3)} m</b>, velocity ${f(r.V,2)} m/s, ${regime(r.Fr)}. The slope is hydraulically ${slope}.`,`Kedalaman normal <b>${f(y,3)} m</b>, kecepatan ${f(r.V,2)} m/s, ${regime(r.Fr)}. Secara hidraulik kemiringannya ${slope}.`)+(vm&&r.V>vm?tr(` <span class="bad">Velocity exceeds the ${f(vm,2)} m/s limit for this lining.</span>`,` <span class="bad">Kecepatan melampaui batas ${f(vm,2)} m/s untuk lapisan ini.</span>`):''),vm&&r.V>vm||r.Fr>0.8);
 const rr=[[tr("Normal depth y<sub>n</sub>","Kedalaman normal y<sub>n</sub>"),f(y,3),"m"],[tr("Critical depth y<sub>c</sub>","Kedalaman kritis y<sub>c</sub>"),yc?f(yc,3):'–',"m"],[tr("Velocity V","Kecepatan V"),f(r.V,2),"m/s"],[tr("Froude number","Bilangan Froude"),f(r.Fr,2),""],[tr("Flow area A","Luas aliran A"),f(r.A,3),"m²"],[tr("Hydraulic radius R","Jari-jari hidraulik R"),f(r.R,3),"m"],[tr("Top width T","Lebar atas T"),f(r.T,2),"m"],[tr("Bed shear stress τ","Tegangan geser dasar τ"),f(r.tau,1),"N/m²"]];
 if(sh!=='circ')rr.push([tr("Freeboard (selected rule)","Tinggi jagaan (aturan terpilih)"),f(F,2),"m"],[tr("Total channel depth","Kedalaman total saluran"),f(y+F,2),"m"]);else rr.push([tr("Relative depth y/D","Kedalaman relatif y/D"),f(y/D,2),""]);
 rows(rr);drawSec(sh,y,b,z,D,F)}
function optimise(sh,n,S){
 const Q=+$('ocQ').value;if(!(Q>0)){msg(tr('Enter a design flow above zero.','Masukkan debit rencana di atas nol.'),1);return}
 if(sh==='circ'){msg(tr('Optimisation is for open sections. Choose trapezoidal, rectangular or triangular.','Optimasi untuk penampang terbuka. Pilih trapesium, persegi atau segitiga.'),1);$('ocTab').innerHTML='';$('ocPlot').innerHTML='';return}
 const vmin=+$('ocVmin').value,vmax=+$('ocVmax').value,frm=+$('ocFr').value,Hm=+$('ocHmax').value,Tm=+$('ocBmax').value,ce=+$('ocCe').value,cl=+$('ocCl').value;
 let zs=[];if(sh==='rect')zs=[0];else{const z0=Math.max(0,+$('ocZ0').value),z1=Math.max(z0,+$('ocZ1').value);for(let z=z0;z<=z1+1e-9;z+=0.25)zs.push(+z.toFixed(2))}
 let bs=[];if(sh==='tri')bs=[0];else{const b0=Math.max(0.05,+$('ocB0').value),b1=Math.max(b0+0.05,+$('ocB1').value);for(let i=0;i<=240;i++)bs.push(b0+(b1-b0)*i/240)}
 let best=null,bestAny=null;const curves=[];
 for(const z of zs){const cv=[];for(const b of bs){const y=normal(sh,Q,b,z,0,n,S);const r=flow(sh,y,b,z,0,n,S);const F=freeboard(y,Q);const H=y+F;const zz=sh==='rect'?0:z;
   const Ae=(b+zz*H)*H,Pl=b+2*H*Math.sqrt(1+zz*zz),T=b+2*zz*H,cost=ce*Ae+cl*Pl;
   const why=[];if(r.V<vmin)why.push('V < min');if(r.V>vmax)why.push(tr('V > max','V > maks'));if(r.Fr>frm)why.push('Froude');if(H>Hm)why.push(tr('depth','kedalaman'));if(T>Tm)why.push(tr('top width','lebar atas'));
   const c={z,b,y,F,H,T,V:r.V,Fr:r.Fr,Ae,Pl,cost,tau:r.tau,ok:!why.length,why};cv.push(c);
   if(!bestAny||cost<bestAny.cost)bestAny=c;if(c.ok&&(!best||cost<best.cost))best=c}curves.push({z,cv})}
 // best hydraulic section for comparison (closed form)
 const zb=sh==='rect'?0:(sh==='tri'?1:1/Math.sqrt(3));const k=sh==='tri'?0:2*(Math.sqrt(1+zb*zb)-zb);
 const yh=Math.pow(Q*n*Math.pow(2,2/3)/((k+zb)*Math.sqrt(S)),3/8),bh=k*yh,rh=flow(sh,yh,bh,zb,0,n,S);
 const fmt=c=>c?[`${f(c.b,2)} m`,`${f(c.z,2)}:1`,`${f(c.y,3)} m`,`${f(c.H,2)} m`,`${f(c.T,2)} m`,`${f(c.V,2)} m/s`,f(c.Fr,2),`${f(c.Ae,2)} m²`,f(c.cost,0)]:Array(9).fill('–');
 const lab=ID?["Lebar dasar b","Kemiringan talud z","Kedalaman aliran y","Kedalaman total dengan jagaan","Lebar atas","Kecepatan","Bilangan Froude","Luas galian per meter","Biaya per meter"]:["Bottom width b","Side slope z","Flow depth y","Total depth with freeboard","Top width","Velocity","Froude number","Excavation area per metre","Cost per metre"];
 const A=fmt(best),B=fmt(bestAny);let h=tr('<tr><td></td><td class="v">Constrained optimum</td><td class="v" style="opacity:.6">Cheapest ignoring limits</td></tr>','<tr><td></td><td class="v">Optimum terkendala</td><td class="v" style="opacity:.6">Termurah tanpa batasan</td></tr>');
 lab.forEach((l,i)=>h+=`<tr><td>${l}</td><td class="v">${A[i]}</td><td class="v" style="opacity:.6">${B[i]}${i===5&&bestAny&&!bestAny.ok?' ✗':''}</td></tr>`);
 h+=`<tr><td colspan="3" style="font-size:12.5px;opacity:.8">${tr('Best hydraulic section for comparison','Penampang hidraulik terbaik sebagai pembanding')}${sh==='trap'?tr(' (z = 0.58, half-hexagon)',' (z = 0,58, setengah heksagon)'):sh==='rect'?' (b = 2y)':' (z = 1)'}: b ${f(bh,2)} m, y ${f(yh,3)} m, V ${f(rh.V,2)} m/s, Fr ${f(rh.Fr,2)}.</td></tr>`;
 $('ocTab').innerHTML=h;
 if(best){msg(tr(`Cheapest section meeting every limit: <b>b ${f(best.b,2)} m, z ${f(best.z,2)}:1, y ${f(best.y,2)} m</b> (total depth ${f(best.H,2)} m), velocity ${f(best.V,2)} m/s.`,`Penampang termurah yang memenuhi semua batasan: <b>b ${f(best.b,2)} m, z ${f(best.z,2)}:1, y ${f(best.y,2)} m</b> (kedalaman total ${f(best.H,2)} m), kecepatan ${f(best.V,2)} m/s.`)+(bestAny&&!bestAny.ok?tr(` The unconstrained minimum breaks: ${bestAny.why.join(', ')}.`,` Minimum tanpa batasan melanggar: ${bestAny.why.join(', ')}.`):''),0);drawSec(sh,best.y,best.b,best.z,0,best.F)}
 else{const tally={};curves.forEach(c=>c.cv.forEach(p=>p.why.forEach(w=>tally[w]=(tally[w]||0)+1)));const top=Object.entries(tally).sort((a,b)=>b[1]-a[1]).map(e=>e[0]);
  msg(tr(`<span class="bad">No section in the search range meets every limit.</span> Most often violated: ${top.slice(0,3).join(', ')}. Widen the ranges, relax a limit, or change the lining (a lined channel tolerates higher velocity). Drawing shows the cheapest section ignoring limits.`,`<span class="bad">Tidak ada penampang dalam rentang pencarian yang memenuhi semua batasan.</span> Paling sering dilanggar: ${top.slice(0,3).join(', ')}. Perlebar rentang, longgarkan batasan, atau ganti lapisan (saluran berlapis tahan kecepatan lebih tinggi). Gambar menunjukkan penampang termurah tanpa batasan.`),1);drawSec(sh,bestAny.y,bestAny.b,bestAny.z,0,bestAny.F)}
 plotCost(curves,best,sh)}
function plotCost(curves,best,sh){
 const s=$('ocPlot');if(sh==='tri'){s.innerHTML='';return}
 const all=curves.flatMap(c=>c.cv);const bmin=Math.min(...all.map(p=>p.b)),bmax=Math.max(...all.map(p=>p.b));
 const cmin=Math.min(...all.map(p=>p.cost)),cmax=Math.max(...all.map(p=>p.cost));
 const L=58,R=10,T=14,B=58,W=420,H=280,w=W-L-R,h=H-T-B;const X=v=>L+(v-bmin)/(bmax-bmin||1)*w,Y=v=>T+h-(v-cmin)/(cmax-cmin||1)*h;
 let g=`<line x1="${L}" y1="${T+h}" x2="${W-R}" y2="${T+h}" stroke="#777"/><line x1="${L}" y1="${T}" x2="${L}" y2="${T+h}" stroke="#777"/>`;
 for(let i=0;i<=4;i++){const v=cmin+(cmax-cmin)*i/4;g+=`<text x="${L-5}" y="${Y(v)+4}" font-size="10.5" text-anchor="end" fill="#777">${v>=1e6?dn((v/1e6).toFixed(2))+tr('M','jt'):v>=1e3?(v/1e3).toFixed(0)+tr('k','rb'):v.toFixed(0)}</text>`}
 for(let i=0;i<=4;i++){const v=bmin+(bmax-bmin)*i/4;g+=`<text x="${X(v)}" y="${T+h+14}" font-size="10.5" text-anchor="middle" fill="#777">${dn(v.toFixed(1))}</text>`}
 g+=`<text x="${L+w/2}" y="${T+h+30}" font-size="11.5" text-anchor="middle" fill="#555">${tr('bottom width b (m) · solid = meets all limits','lebar dasar b (m) · garis tebal = memenuhi semua batasan')}</text>`;
 const pal=['#1f5f5b','#c9a227','#b5523b','#6c8f8a','#8c6bb1','#555'];
 curves.forEach((c,i)=>{const col=pal[i%pal.length];let seg='',d='';c.cv.forEach((p,j)=>{d+=(j?'L':'M')+X(p.b)+' '+Y(p.cost)});g+=`<path d="${d}" fill="none" stroke="${col}" stroke-width="1.2" stroke-dasharray="3 3" opacity=".7"/>`;
  let run=[];const flush=()=>{if(run.length>1)g+=`<path d="${run.map((p,j)=>(j?'L':'M')+X(p.b)+' '+Y(p.cost)).join('')}" fill="none" stroke="${col}" stroke-width="2.6"/>`;run=[]};
  c.cv.forEach(p=>{if(p.ok)run.push(p);else flush()});flush();
  if(sh!=='rect'){const lx=L+i*Math.min(64,w/curves.length);g+=`<line x1="${lx}" x2="${lx+14}" y1="${H-8}" y2="${H-8}" stroke="${col}" stroke-width="2.6"/><text x="${lx+18}" y="${H-4}" font-size="10.5" fill="${col}">z ${c.z}</text>`}});
 if(best)g+=`<circle cx="${X(best.b)}" cy="${Y(best.cost)}" r="5" fill="#fff" stroke="#000" stroke-width="2"/>`;
 g+=`<text x="${L+4}" y="${T+10}" font-size="11" fill="#555">${tr('cost per metre of channel','biaya per meter saluran')}</text>`;s.innerHTML=g}
function designQ(){const src=$('ocQsrc').value,C=+$('ocC').value,A=+$('ocA').value;
 if(src==='rat'){const I=+$('ocI').value;return{Q:0.278*C*I*A,txt:`Q = ${dn(0.278)} × ${dn(C)} × ${dn(I)} ${tr('mm/h','mm/jam')} × ${dn(A)} km² = `}}
 if(src==='mono'){const R=+$('ocR24').value,tc=+$('ocTc').value;const I=R/24*Math.pow(24/tc,2/3);return{Q:0.278*C*I*A,txt:`I = (${dn(R)}/24)(24/${dn(tc)})<sup>2/3</sup> = ${f(I,1)} ${tr('mm/h','mm/jam')}; Q = ${dn(0.278)} × ${dn(C)} × ${f(I,1)} × ${dn(A)} = `}}
 return{Q:+$('ocQ').value,txt:''}}
let dfRows=[];
function finder(sh,n,S){
 $('ocPlot').innerHTML='';
 if(sh==='circ'){msg(tr('The dimension finder is for open sections. Choose trapezoidal, rectangular or triangular.','Pencari dimensi untuk penampang terbuka. Pilih trapesium, persegi atau segitiga.'),1);$('ocTab').innerHTML='';return}
 const dq=designQ(),Q=dq.Q;if(!(Q>0)){msg(tr('The design flow must be above zero.','Debit rencana harus di atas nol.'),1);return}
 const inc=+$('ocInc').value,top=+$('ocTop').value,up=v=>Math.ceil(v/inc-1e-9)*inc,fb=$('ocFb4').value;
 const z=sh==='rect'?0:Math.max(0,+$('ocZ').value);if(sh==='tri'&&!(z>0)){msg(tr('Enter a side slope z above zero for a V-drain.','Masukkan kemiringan talud z di atas nol untuk saluran V.'),1);return}
 const fbf=y=>fb==='none'?0:fb==='pct'?0.25*y:(function(){const lq=Math.log(Q),a=Math.log(0.57),c=Math.log(85);let C=Math.min(2.5,Math.max(1.5,1.5+(lq-a)/(c-a)));return Math.sqrt(C*y/0.3048)*0.3048})();
 const vm=$('ocVchk').checked?vlim():null;
 // best hydraulic section for this z, used to set the search range and as a reference
 const k=sh==='tri'?0:2*(Math.sqrt(1+z*z)-z);const yh=Math.pow(Q*n*Math.pow(2,2/3)/((k+z)*Math.sqrt(S)),3/8),bh=k*yh;
 let bs=[];if(sh==='tri')bs=[0];else{const bmax=Math.max(4*bh+2,3);for(let b=inc;b<=bmax+1e-9;b+=inc)bs.push(+b.toFixed(3))}
 const out=[],why={};
 for(const b of bs){const y=normal(sh,Q,b,z,0,n,S);const r=flow(sh,y,b,z,0,n,S);const F=fbf(y);const H=+up(y+F).toFixed(3);
  const T=b+2*z*H,Atot=(b+z*H)*H,Fa=H-y,cap=flow(sh,fb==='none'?H:H-F,b,z,0,n,S).Q;
  const w=[];if(r.Fr>0.8)w.push(tr('Froude > 0.8','Froude > 0,8'));if(vm&&r.V>vm)w.push(tr('velocity above lining limit','kecepatan di atas batas lapisan'));w.forEach(x=>why[x]=(why[x]||0)+1);
  if(!w.length)out.push({b,z,y,H,T,A:r.A,Atot,V:r.V,Fr:r.Fr,ratio:b>0?b/y:0,cap,F:Fa})}
 out.sort((p,q)=>p.Atot-q.Atot||p.T-q.T);dfRows=out.slice(0,top);
 const qtxt=dq.txt?`${dq.txt}<b>${f(Q,2)} m³/s</b>. `:`${tr('Design flow','Debit rencana')} <b>${f(Q,2)} m³/s</b>. `;
 if(!dfRows.length){const t=Object.entries(why).sort((a,c)=>c[1]-a[1]).map(e=>e[0]);msg(qtxt+tr(`<span class="bad">No ${sh==='tri'?'V-drain':'section'} of this type works at this slope:</span> ${t.join(', ')}. Flatten the slope, untick the velocity limit, or choose a lining that tolerates higher velocity.`,`<span class="bad">Tidak ada ${sh==='tri'?'saluran V':'penampang'} jenis ini yang berfungsi pada kemiringan ini:</span> ${t.join(', ')}. Landaikan kemiringan, hapus centang batas kecepatan, atau pilih lapisan yang tahan kecepatan lebih tinggi.`),1);$('ocTab').innerHTML='';$('ocSec').innerHTML='';return}
 const best=sh==='tri'?'':tr(` For reference, the best hydraulic section with z = ${f(z,2)} has b ≈ ${f(bh,2)} m and y ≈ ${f(yh,2)} m (b/y = ${f(k,2)}).`,` Sebagai acuan, penampang hidraulik terbaik dengan z = ${f(z,2)} memiliki b ≈ ${f(bh,2)} m dan y ≈ ${f(yh,2)} m (b/y = ${f(k,2)}).`);
 msg(qtxt+tr(`Listed: the ${dfRows.length} buildable ${sh==='rect'?'rectangular':sh==='tri'?'V-shaped':'trapezoidal'} sections with the smallest total cross-section (flow plus freeboard), dimensions rounded up to ${inc} m.${best} Click a row to draw it.`,`Daftar: ${dfRows.length} penampang ${sh==='rect'?'persegi':sh==='tri'?'berbentuk V':'trapesium'} yang dapat dibangun dengan penampang total terkecil (aliran ditambah jagaan), dimensi dibulatkan ke atas ke ${dn(inc)} m.${best} Klik satu baris untuk menggambarnya.`),0);
 let h=tr('<tr style="font-size:12px"><td>#</td><td class="v">b (m)</td><td class="v">z</td><td class="v">Flow depth y (m)</td><td class="v">Total depth H (m)</td><td class="v">Top width (m)</td><td class="v">Total area (m²)</td><td class="v">V (m/s)</td><td class="v">Fr</td><td class="v">b/y</td><td class="v">Capacity (m³/s)</td></tr>','<tr style="font-size:12px"><td>#</td><td class="v">b (m)</td><td class="v">z</td><td class="v">Kedalaman aliran y (m)</td><td class="v">Kedalaman total H (m)</td><td class="v">Lebar atas (m)</td><td class="v">Luas total (m²)</td><td class="v">V (m/s)</td><td class="v">Fr</td><td class="v">b/y</td><td class="v">Kapasitas (m³/s)</td></tr>');
 dfRows.forEach((c,i)=>h+=`<tr data-i="${i}" style="cursor:pointer${i===0?';background:rgba(31,95,91,.08)':''}"><td>${i+1}</td><td class="v">${f(c.b,2)}</td><td class="v">${f(c.z,2)}</td><td class="v">${f(c.y,2)}</td><td class="v">${f(c.H,2)}</td><td class="v">${f(c.T,2)}</td><td class="v">${f(c.Atot,2)}</td><td class="v">${f(c.V,2)}</td><td class="v">${f(c.Fr,2)}</td><td class="v">${sh==='tri'?'–':f(c.ratio,2)}</td><td class="v">${f(c.cap,2)}</td></tr>`);
 $('ocTab').innerHTML=h;
 $('ocTab').querySelectorAll('tr[data-i]').forEach(tr=>tr.addEventListener('click',()=>{$('ocTab').querySelectorAll('tr[data-i]').forEach(x=>x.style.background='');tr.style.background='rgba(31,95,91,.08)';const c=dfRows[+tr.dataset.i];drawSec(sh,c.y,c.b,c.z,0,c.F);work(sh,c,n,S,Q,fb,+tr.dataset.i+1)}));
 const c=dfRows[0];drawSec(sh,c.y,c.b,c.z,0,c.F);work(sh,c,n,S,Q,fb,1)}
function work(sh,c,n,S,Q,fb,i){
 const r=flow(sh,c.y,c.b,c.z,0,n,S),sq=Math.sqrt(1+c.z*c.z);
 const Atx=sh==='rect'?`b·y = ${f(c.b,2)} × ${f(c.y,3)}`:sh==='tri'?`z·y² = ${f(c.z,2)} × ${f(c.y,3)}²`:`(b + z·y)·y = (${f(c.b,2)} + ${f(c.z,2)} × ${f(c.y,3)}) × ${f(c.y,3)}`;
 const Ptx=sh==='rect'?`b + 2y = ${f(c.b,2)} + 2 × ${f(c.y,3)}`:sh==='tri'?`2y·√(1+z²) = 2 × ${f(c.y,3)} × ${f(sq,3)}`:`b + 2y·√(1+z²) = ${f(c.b,2)} + 2 × ${f(c.y,3)} × ${f(sq,3)}`;
 const lq=Math.log(Q),C=Math.min(2.5,Math.max(1.5,1.5+(lq-Math.log(0.57))/(Math.log(85)-Math.log(0.57))));
 const Ftx=fb==='none'?tr('No freeboard: H = y rounded up.','Tanpa jagaan: H = y dibulatkan ke atas.'):fb==='pct'?`F = ${dn(0.25)}·y = ${f(0.25*c.y,3)} m`:tr(`USBR: C = ${f(C,2)} (interpolated on Q between 0.57 and 85 m³/s), F = √(C·y[ft]) = ${f(Math.sqrt(C*c.y/0.3048)*0.3048,3)} m`,`USBR: C = ${f(C,2)} (diinterpolasi terhadap Q antara 0,57 dan 85 m³/s), F = √(C·y[ft]) = ${f(Math.sqrt(C*c.y/0.3048)*0.3048,3)} m`);
 const T_=ID?{w:'Perhitungan untuk opsi',nd:'Kedalaman normal: selesaikan',fory:'untuk y dengan biseksi',A:'Luas aliran',P:'Keliling basah',R:'Jari-jari hidraulik',V:'Kecepatan',chk:'cek',Fr:'Bilangan Froude',frn:'(subkritis bila di bawah 1; dipakai bila ≤ 0,8)',F:'Tinggi jagaan',H:'Kedalaman total H = y + F dibulatkan ke atas ke inkremen konstruksi',top:'lebar atas di tepi',tot:'penampang total',cap:'Kapasitas pada muka air rencana penampang terbangun',ge:'(≥ Q rencana)'}
  :{w:'Working for option',nd:'Normal depth: solve',fory:'for y by bisection',A:'Flow area',P:'Wetted perimeter',R:'Hydraulic radius',V:'Velocity',chk:'check',Fr:'Froude number',frn:'(subcritical if below 1; kept if ≤ 0.8)',F:'Freeboard',H:'Total depth H = y + F rounded up to the build increment',top:'top width at bank level',tot:'total cross-section',cap:'Capacity at the design water level of the built section',ge:'(≥ design Q)'};
 $('ocWork').innerHTML=`<h4>${T_.w} ${i}: b = ${f(c.b,2)} m${sh==='rect'?'':`, z = ${f(c.z,2)}`}</h4><ol>
<li>${T_.nd} Q = (1/n)·A·R<sup>2/3</sup>·S<sup>1/2</sup> = ${f(Q,3)} m³/s ${T_.fory} → <b>y = ${f(c.y,3)} m</b></li>
<li>${T_.A} A = ${Atx} = <b>${f(r.A,3)} m²</b></li>
<li>${T_.P} P = ${Ptx} = <b>${f(r.P,3)} m</b></li>
<li>${T_.R} R = A/P = ${f(r.A,3)} / ${f(r.P,3)} = <b>${f(r.R,3)} m</b></li>
<li>${T_.V} V = (1/${dn(n)})·${f(r.R,3)}<sup>2/3</sup>·${dn(S)}<sup>1/2</sup> = <b>${f(r.V,3)} m/s</b>; ${T_.chk} Q = V·A = ${f(r.V*r.A,3)} m³/s</li>
<li>${T_.Fr} Fr = V/√(g·A/T) = ${f(r.V,3)} / √(${dn(9.81)} × ${f(r.A,3)} / ${f(r.T,3)}) = <b>${f(r.Fr,2)}</b> ${T_.frn}</li>
<li>${T_.F}: ${Ftx}</li>
<li>${T_.H} = <b>${f(c.H,2)} m</b>; ${T_.top} = <b>${f(c.T,2)} m</b>; ${T_.tot} = <b>${f(c.Atot,2)} m²</b></li>
<li>${T_.cap} = <b>${f(c.cap,2)} m³/s</b> ${T_.ge}</li></ol>`}

function msg(t,w){const m=$('ocMsg');m.innerHTML=t;m.className='msg'+(w?' warn':'')}
function run(){
 $('oc').classList.toggle('wide',mode==='df');
 const sh=$('ocShape').value,n=+$('ocN').value,S=+$('ocS').value,b=+$('ocB').value,z=+$('ocZ').value,D=+$('ocD').value;
 document.querySelectorAll('#oc .g-b').forEach(e=>e.classList.toggle('hide',sh==='tri'||sh==='circ'||mode==='op'||mode==='df'));
 document.querySelectorAll('#oc .g-z').forEach(e=>e.classList.toggle('hide',sh==='rect'||sh==='circ'||mode==='op'));
 document.querySelectorAll('#oc .g-d').forEach(e=>e.classList.toggle('hide',sh!=='circ'));
 document.querySelectorAll('#oc .m-an').forEach(e=>e.classList.toggle('hide',mode!=='an'));
 document.querySelectorAll('#oc .m-nd,#oc .m-op,#oc .m-df').forEach(e=>e.classList.add('hide'));
 const qs=$('ocQsrc').value;document.querySelectorAll('#oc .q-rat,#oc .q-mono').forEach(e=>e.classList.add('hide'));if(mode==='df'&&qs!=='q')document.querySelectorAll('#oc .q-'+qs).forEach(e=>e.classList.remove('hide'));
 document.querySelectorAll('#oc .m-'+mode).forEach(e=>e.classList.remove('hide'));
 if(!(n>0&&S>0)){msg(tr('n and slope must be above zero.','n dan kemiringan harus di atas nol.'),1);return}
 if(mode==='an')analyse(sh,b,z,D,n,S);else if(mode==='nd')normalMode(sh,b,z,D,n,S);else if(mode==='op')optimise(sh,n,S);else if(dfLive)finder(sh,n,S);else{msg(tr('Set Q, the lining (n), the slope and the section type, then press <b>Calculate</b>.','Atur Q, lapisan (n), kemiringan dan jenis penampang, lalu tekan <b>Hitung</b>.'),0);$('ocTab').innerHTML='';$('ocSec').innerHTML='';$('ocWork').innerHTML=''}}
let dfLive=false;$('ocCalc').addEventListener('click',()=>{dfLive=true;run()});
$('ocQsrc').addEventListener('change',run);
ms.addEventListener('change',()=>{const m=MAT[+ms.value];if(m[1]){$('ocN').value=m[1];if(m[2])$('ocVmax').value=m[2]}run()});
document.querySelectorAll('#oc input[type=number]').forEach(inp=>{const w=document.createElement('div');w.className='stp';inp.parentNode.insertBefore(w,inp);const dn=document.createElement('button'),upb=document.createElement('button');dn.type=upb.type='button';dn.textContent='−';upb.textContent='+';dn.setAttribute('aria-label',tr('Decrease','Kurangi'));upb.setAttribute('aria-label',tr('Increase','Tambah'));w.append(dn,inp,upb);
 const st=(d)=>{const s=+inp.step||1,dec=(String(inp.step).split('.')[1]||'').length;let v=(+inp.value||0)+d*s;if(v<0)v=0;inp.value=v.toFixed(dec);inp.dispatchEvent(new Event('input'))};dn.addEventListener('click',()=>st(-1));upb.addEventListener('click',()=>st(1))});
document.querySelectorAll('#oc input,#oc select').forEach(e=>{if(e!==ms)e.addEventListener('input',run)});
document.querySelectorAll('#oc .tabs button').forEach(bt=>bt.addEventListener('click',()=>{document.querySelectorAll('#oc .tabs button').forEach(x=>x.classList.remove('on'));bt.classList.add('on');mode=bt.dataset.m;run()}));
$('ocN').value=MAT[5][1];$('ocVmax').value=MAT[5][2];run();
})();
