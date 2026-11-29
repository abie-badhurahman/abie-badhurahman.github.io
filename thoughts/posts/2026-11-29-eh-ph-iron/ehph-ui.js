(function(){
const E=window.EHPH,$=id=>document.getElementById(id);
const ID=(document.documentElement.lang||'').slice(0,2)==='id',tx=(en,id)=>ID?id:en,dec=v=>ID?String(v).replace('.',','):String(v);
const EX=[
 {name:tx('Acid mine drainage','Air asam tambang'),pH:2.8,redox:450,redoxType:'ORP',probe:'Ag/AgCl, 3 M KCl',offset:0,fe:250,so4:2500,alk:0,alkUnit:'CaCO3'},
 {name:tx('Fresh river water','Air sungai tawar'),pH:7.4,redox:180,redoxType:'ORP',probe:'Ag/AgCl, 3 M KCl',offset:0,fe:0.2,so4:12,alk:80,alkUnit:'CaCO3'},
 {name:tx('Contaminated groundwater','Air tanah tercemar'),pH:6.6,redox:-180,redoxType:'ORP',probe:'Ag/AgCl, 3 M KCl',offset:0,fe:18,so4:40,alk:450,alkUnit:'CaCO3'}];
let S=JSON.parse(JSON.stringify(EX)),sel=0;
const COL={'Fe2+':'#9fd0e6','FeOH+':'#5aa9c9','Fe(OH)2(aq)':'#3c7fa8','Fe(OH)3-':'#2a5d86','FeSO4(aq)':'#b7dcc9','FeHSO4+':'#d6ece1','FeHCO3+':'#7cc0a3','FeCO3(aq)':'#4f9c7e',
 'Fe3+':'#f6d36b','FeOH2+':'#f3b05a','Fe(OH)2+':'#e98b46','Fe(OH)3(aq)':'#d4683a','Fe(OH)4-':'#b24d2c','FeSO4+':'#f7e3a1','Fe(SO4)2-':'#efd27f','FeHSO4 2+':'#fbefc8',
 'Ferrihydrite':'#a0522d','Goethite':'#8b4513','Siderite':'#9a8f7a','Pyrite':'#c9b037','FeS(ppt)':'#55524c','Fe(OH)2(s)':'#7f8c8d'};
const LAB={'Fe2+':'Fe²⁺','FeOH+':'FeOH⁺','Fe(OH)2(aq)':'Fe(OH)₂⁰','Fe(OH)3-':'Fe(OH)₃⁻','FeSO4(aq)':'FeSO₄⁰','FeHSO4+':'FeHSO₄⁺','FeHCO3+':'FeHCO₃⁺','FeCO3(aq)':'FeCO₃⁰',
 'Fe3+':'Fe³⁺','FeOH2+':'FeOH²⁺','Fe(OH)2+':'Fe(OH)₂⁺','Fe(OH)3(aq)':'Fe(OH)₃⁰','Fe(OH)4-':'Fe(OH)₄⁻','FeSO4+':'FeSO₄⁺','Fe(SO4)2-':'Fe(SO₄)₂⁻','FeHSO4 2+':'FeHSO₄²⁺',
 'Ferrihydrite':tx('Ferrihydrite','Ferihidrit'),'Goethite':tx('Goethite','Goetit'),'Siderite':tx('Siderite','Siderit'),'Pyrite':tx('Pyrite','Pirit'),'FeS(ppt)':tx('FeS (mackinawite-like)','FeS (mirip makinawit)'),'Fe(OH)2(s)':'Fe(OH)₂(s)'};
const PT=['#000','#1f5f5b','#b5523b','#6b3fa0','#c9a227','#2b6cb0','#444'];
const f=(v,d)=>isFinite(v)?dec((+v).toFixed(d)):'–',fx=(v,d)=>dec(v.toExponential(d));
function solids(){const a=[];const f3=$('epFe3').value;if(f3!=='none')a.push(f3);if($('epFe2s').checked)a.push('Siderite','Pyrite','FeS(ppt)','Fe(OH)2(s)');return a}
// ---------- sample table ----------
function probeOpts(v){return Object.keys(E.PROBES).concat(['Custom offset']).map(p=>`<option value="${p}"${p===v?' selected':''}>${ID?({'Ag/AgCl, 3 M KCl':'Ag/AgCl, KCl 3 M','Ag/AgCl, 4 M KCl':'Ag/AgCl, KCl 4 M','Ag/AgCl, saturated KCl':'Ag/AgCl, KCl jenuh','Calomel (SCE), saturated KCl':'Kalomel (SCE), KCl jenuh','SHE (already Eh)':'SHE (sudah Eh)','Custom offset':'Offset manual'}[p]||p):p}</option>`).join('')}
function renderTable(){
 const tb=$('epT').tBodies[0];tb.innerHTML='';
 S.forEach((s,i)=>{const tr=document.createElement('tr');const eh=E.ehOf(s);
  tr.innerHTML=`<td><input type="radio" name="epSel" ${i===sel?'checked':''}><span class="sw" style="background:${PT[i%PT.length]};margin-left:4px;border-radius:50%"></span></td>
  <td><input class="nm" data-k="name" value="${s.name.replace(/"/g,'&quot;')}"></td>
  <td><input class="n" type="number" step="0.1" data-k="pH" value="${s.pH}"></td>
  <td><input class="n" type="number" step="1" data-k="redox" value="${s.redox}"></td>
  <td><select data-k="redoxType"><option value="ORP"${s.redoxType==='ORP'?' selected':''}>ORP (mV)</option><option value="Eh"${s.redoxType==='Eh'?' selected':''}>Eh (mV)</option><option value="pe"${s.redoxType==='pe'?' selected':''}>pe</option></select></td>
  <td><select data-k="probe"${s.redoxType!=='ORP'?' disabled':''}>${probeOpts(s.probe)}</select></td>
  <td><input class="n" type="number" step="1" data-k="offset" value="${s.offset||0}"${s.probe!=='Custom offset'||s.redoxType!=='ORP'?' disabled':''}></td>
  <td><input class="n" type="number" step="0.1" data-k="fe" value="${s.fe}"></td>
  <td><input class="n" type="number" step="1" data-k="so4" value="${s.so4}"></td>
  <td><input class="n" type="number" step="1" data-k="alk" value="${s.alk}"></td>
  <td><select data-k="alkUnit"><option value="CaCO3"${s.alkUnit==='CaCO3'?' selected':''}>${tx('mg/L as CaCO₃','mg/L sebagai CaCO₃')}</option><option value="HCO3"${s.alkUnit==='HCO3'?' selected':''}>mg/L HCO₃⁻</option></select></td>
  <td class="eh">${f(eh*1000,0)}</td><td class="eh">${f(eh/E.NERNST,2)}</td>
  <td><button title="${tx('Remove','Hapus')}" data-del>✕</button></td>`;
  tr.querySelector('input[type=radio]').addEventListener('change',()=>{sel=i;update()});
  tr.querySelectorAll('[data-k]').forEach(el=>el.addEventListener('change',()=>{const k=el.dataset.k;s[k]=el.type==='number'?+el.value:el.value;renderTable();update()}));
  tr.querySelector('[data-del]').addEventListener('click',()=>{S.splice(i,1);if(sel>=S.length)sel=Math.max(0,S.length-1);renderTable();update()});
  tb.appendChild(tr)})}
$('epAdd').addEventListener('click',()=>{S.push({name:tx('Sample ','Sampel ')+(S.length+1),pH:6,redox:100,redoxType:'ORP',probe:'Ag/AgCl, 3 M KCl',offset:0,fe:1,so4:50,alk:50,alkUnit:'CaCO3'});sel=S.length-1;renderTable();update()});
$('epReset').addEventListener('click',()=>{S=JSON.parse(JSON.stringify(EX));sel=0;renderTable();update()});
['epFe3','epFe2s','epS'].forEach(id=>$(id).addEventListener('change',update));
// ---------- diagram ----------
const PH0=0,PH1=14,EH0=-0.8,EH1=1.2;
function drawDiagram(t){
 const c=$('epC'),x=c.getContext('2d'),W=c.width,H=c.height,L=74,R=56,T=18,B=58,w=W-L-R,h=H-T-B;
 x.clearRect(0,0,W,H);x.fillStyle='#fff';x.fillRect(0,0,W,H);
 const nx=190,ny=150,g=E.gammaFn(t.I),sol=solids(),cat=new Array(nx*ny);
 for(let j=0;j<ny;j++)for(let i=0;i<nx;i++){const pH=PH0+(i+.5)/nx*(PH1-PH0),eh=EH1-(j+.5)/ny*(EH1-EH0);cat[j*nx+i]=E.predominant(pH,eh/E.NERNST,t.FeT,t.ST,t.CT,g,sol)}
 const cw=w/nx,ch=h/ny,cent={};
 for(let j=0;j<ny;j++)for(let i=0;i<nx;i++){const k=cat[j*nx+i];x.fillStyle=COL[k]||'#ddd';x.fillRect(L+i*cw,T+j*ch,cw+.6,ch+.6);
  const o=cent[k]||(cent[k]={sx:0,sy:0,n:0});o.sx+=i;o.sy+=j;o.n++}
 x.fillStyle='rgba(0,0,0,.55)';
 for(let j=0;j<ny;j++)for(let i=0;i<nx;i++){const k=cat[j*nx+i];if((i<nx-1&&cat[j*nx+i+1]!==k)||(j<ny-1&&cat[(j+1)*nx+i]!==k))x.fillRect(L+i*cw+cw-0.7,T+j*ch+ch-0.7,1.4,1.4)}
 const X=p=>L+(p-PH0)/(PH1-PH0)*w,Y=e=>T+(EH1-e)/(EH1-EH0)*h;
 // labels
 x.font='600 18px system-ui,sans-serif';x.textAlign='center';x.textBaseline='middle';
 for(const k in cent){const o=cent[k];if(o.n<70)continue;const px=L+(o.sx/o.n+.5)*cw,py=T+(o.sy/o.n+.5)*ch;const lab=LAB[k]||k;
  x.fillStyle='rgba(255,255,255,.75)';const tw=x.measureText(lab).width;x.fillRect(px-tw/2-3,py-12,tw+6,24);x.fillStyle=/Ferrihydrite|Goethite|FeS|Fe\(OH\)2\(s\)/.test(k)?'#fff':'#111';
  if(/Ferrihydrite|Goethite|FeS|Fe\(OH\)2\(s\)/.test(k)){x.fillStyle='rgba(0,0,0,.45)';x.fillRect(px-tw/2-3,py-12,tw+6,24);x.fillStyle='#fff'}x.fillText(lab,px,py)}
 // water lines
 x.save();x.beginPath();x.rect(L,T,w,h);x.clip();x.setLineDash([7,5]);x.strokeStyle='#1d3557';x.lineWidth=1.6;
 x.beginPath();x.moveTo(X(0),Y(1.229));x.lineTo(X(14),Y(1.229-0.05916*14));x.stroke();
 x.beginPath();x.moveTo(X(0),Y(0));x.lineTo(X(14),Y(-0.05916*14));x.stroke();
 if($('epS').checked&&t.ST>0){x.setLineDash([2,4]);x.strokeStyle='#5b2a86';x.lineWidth=1.8;x.beginPath();
  for(let p=0;p<=14.001;p+=0.1){const pe=p<6.994?(40.644-10*p)/8:(33.65-9*p)/8;const yy=Y(pe*E.NERNST);p===0?x.moveTo(X(p),yy):x.lineTo(X(p),yy)}x.stroke();
  x.setLineDash([]);x.fillStyle='#5b2a86';x.font='16px system-ui,sans-serif';x.textAlign='left';x.fillText('SO₄²⁻',X(10.6),Y((33.65-9*11)/8*E.NERNST)-12);x.fillText('HS⁻ / H₂S',X(10.6),Y((33.65-9*11)/8*E.NERNST)+14)}
 x.restore();x.setLineDash([]);
 x.fillStyle='#1d3557';x.font='15px system-ui,sans-serif';x.textAlign='left';x.fillText('O₂ / H₂O',X(0.3),Y(1.229-0.05916*0.3)-10);x.fillText('H₂O / H₂',X(0.3),Y(-0.05916*0.3)+12);
 // axes
 x.strokeStyle='#333';x.lineWidth=1;x.strokeRect(L,T,w,h);x.fillStyle='#333';x.font='16px system-ui,sans-serif';
 x.textAlign='center';x.textBaseline='top';for(let p=0;p<=14;p+=2){x.fillText(p,X(p),T+h+5);x.beginPath();x.moveTo(X(p),T+h);x.lineTo(X(p),T+h+4);x.stroke()}
 x.fillText('pH',L+w/2,T+h+24);
 x.textAlign='right';x.textBaseline='middle';for(let e=-0.8;e<=1.2001;e+=0.2){x.fillText(dec((Math.abs(e)<1e-9?0:e).toFixed(1)),L-6,Y(e));x.beginPath();x.moveTo(L-4,Y(e));x.lineTo(L,Y(e));x.stroke()}
 x.textAlign='left';for(let pe=-12;pe<=20;pe+=4){const yy=Y(pe*E.NERNST);if(yy<T||yy>T+h)continue;x.fillText(pe,L+w+6,yy);x.beginPath();x.moveTo(L+w,yy);x.lineTo(L+w+4,yy);x.stroke()}
 x.save();x.translate(16,T+h/2);x.rotate(-Math.PI/2);x.textAlign='center';x.fillText(tx('Eh (V vs SHE)','Eh (V terhadap SHE)'),0,0);x.restore();
 x.save();x.translate(W-10,T+h/2);x.rotate(-Math.PI/2);x.textAlign='center';x.fillText('pe',0,0);x.restore();
 // samples
 S.forEach((s,i)=>{const eh=E.ehOf(s);if(!isFinite(eh)||!isFinite(s.pH))return;const px=X(s.pH),py=Y(eh);if(px<L||px>L+w||py<T||py>T+h)return;
  x.beginPath();x.arc(px,py,i===sel?8:6,0,2*Math.PI);x.fillStyle=PT[i%PT.length];x.fill();x.lineWidth=2;x.strokeStyle='#fff';x.stroke();
  x.font=(i===sel?'700 ':'600 ')+'16.5px system-ui,sans-serif';x.textAlign=px>L+w*0.7?'right':'left';x.textBaseline='bottom';
  const lab=s.name,tx=px+(px>L+w*0.7?-10:10);x.fillStyle='rgba(255,255,255,.8)';const tw=x.measureText(lab).width;x.fillRect(px>L+w*0.7?tx-tw-2:tx-2,py-30,tw+4,21);x.fillStyle='#111';x.fillText(lab,tx,py-9)})}
// ---------- speciation of selected sample ----------
function sampleSpec(){
 const s=S[sel];if(!s){$('epSp').innerHTML=tx('<p>Add a sample.</p>','<p>Tambahkan sampel.</p>');return null}
 const t=E.totalsFromSample(s),eh=E.ehOf(s),pe=eh/E.NERNST,r=E.speciate(s.pH,pe,t.FeT,t.ST,t.CT,t.I);
 $('epSpTitle').textContent=tx('Iron speciation: ','Spesiasi besi: ')+s.name;
 let fe2=0,fe3=0;E.SPECIES.forEach((sp,i)=>{if(sp.ox===2)fe2+=r.frac[i];else fe3+=r.frac[i]});
 const rows=E.SPECIES.map((sp,i)=>({id:sp.id,ox:sp.ox,p:r.frac[i]*100,mg:r.conc[i]*55845})).sort((a,b)=>b.p-a.p);
 let h=tx(`<p class="note" style="margin:0 0 6px">pH ${f(s.pH,2)}, Eh ${f(eh*1000,0)} mV (pe ${f(pe,2)}). Totals: Fe ${f(t.FeT*1e3,4)} mmol/L, SO₄ ${f(t.ST*1e3,3)} mmol/L, dissolved inorganic carbon ${f(t.CT*1e3,3)} mmol/L (from alkalinity), estimated ionic strength ${f(t.I,4)} mol/L.</p>`,`<p class="note" style="margin:0 0 6px">pH ${f(s.pH,2)}, Eh ${f(eh*1000,0)} mV (pe ${f(pe,2)}). Total: Fe ${f(t.FeT*1e3,4)} mmol/L, SO₄ ${f(t.ST*1e3,3)} mmol/L, karbon anorganik terlarut ${f(t.CT*1e3,3)} mmol/L (dari alkalinitas), perkiraan kekuatan ion ${f(t.I,4)} mol/L.</p>`);
 h+=`<p style="margin:4px 0 8px"><b>Fe(II) ${f(fe2*100,1)}%</b> · <b>Fe(III) ${f(fe3*100,1)}%</b> ${tx('of dissolved iron','dari besi terlarut')}</p>`;
 h+=tx('<table class="pct"><tr><th>Species</th><th>% of dissolved Fe</th><th>mg/L as Fe</th></tr>','<table class="pct"><tr><th>Spesies</th><th>% dari Fe terlarut</th><th>mg/L sebagai Fe</th></tr>');
 rows.filter(x=>x.p>=0.01).forEach(x=>h+=`<tr><td><span class="sw" style="background:${COL[x.id]}"></span>${LAB[x.id]}</td><td>${x.p<0.1?fx(x.p,1):f(x.p,1)}</td><td>${x.mg<0.001?fx(x.mg,1):f(x.mg,3)}</td></tr>`);
 h+=tx('</table><h4>Saturation index (SI = log IAP/K)</h4><table class="pct"><tr><th>Mineral</th><th>SI</th><th></th></tr>','</table><h4>Indeks kejenuhan (SI = log IAP/K)</h4><table class="pct"><tr><th>Mineral</th><th>SI</th><th></th></tr>');
 Object.keys(E.SOLIDS).forEach(k=>{const si=r.lFe2-E.solidEq(k,s.pH,pe,r.L);const txt=si>0.5?tx('supersaturated: can precipitate','lewat jenuh: dapat mengendap'):si<-0.5?tx('undersaturated','tak jenuh'):tx('near equilibrium','mendekati kesetimbangan');
  h+=`<tr><td>${LAB[k]}</td><td class="${si>0?'pos':'neg'}">${si<-50?'< −50':f(si,2)}</td><td style="text-align:left;font-size:12.5px;white-space:normal">${txt}</td></tr>`});
 h+='</table>';$('epSp').innerHTML=h;return{s,t,eh,pe}}
function drawPH(info){
 const c=$('epA'),x=c.getContext('2d'),W=c.width,H=c.height,L=50,R=170,T=12,B=40,w=W-L-R,h=H-T-B;x.clearRect(0,0,W,H);x.fillStyle='#fff';x.fillRect(0,0,W,H);
 if(!info)return;const {s,t,pe}=info;const N=141,pHs=[],fr=[];
 for(let i=0;i<N;i++){const p=i/10;pHs.push(p);fr.push(E.speciate(p,pe,t.FeT,t.ST,t.CT,t.I).frac)}
 const X=p=>L+p/14*w,Y=v=>T+h-v*h;
 // stacked areas
 const show=E.SPECIES.map((sp,k)=>Math.max(...fr.map(a=>a[k]))>0.01);
 let base=new Array(N).fill(0);
 E.SPECIES.forEach((sp,k)=>{if(!show[k]){fr.forEach((a,i)=>base[i]+=a[k]);return}x.beginPath();
  for(let i=0;i<N;i++){const v=base[i]+fr[i][k];i?x.lineTo(X(pHs[i]),Y(v)):x.moveTo(X(pHs[i]),Y(v))}
  for(let i=N-1;i>=0;i--)x.lineTo(X(pHs[i]),Y(base[i]));x.closePath();x.fillStyle=COL[sp.id];x.fill();
  fr.forEach((a,i)=>base[i]+=a[k])});
 // saturation band
 const sol=solids();const g=E.gammaFn(t.I);x.font='11px system-ui,sans-serif';
 for(let i=0;i<N;i++){const p=pHs[i];const r=E.speciate(p,pe,t.FeT,t.ST,t.CT,t.I);let any=null;for(const k of sol){if(r.lFe2-E.solidEq(k,p,pe,r.L)>0){any=k;break}}
  if(any){x.fillStyle=COL[any];x.globalAlpha=.85;x.fillRect(X(p)-w/280,T+h+2,w/140+.5,7);x.globalAlpha=1}}
 x.strokeStyle='#333';x.strokeRect(L,T,w,h);x.fillStyle='#333';x.font='12px system-ui,sans-serif';x.textAlign='center';x.textBaseline='top';
 for(let p=0;p<=14;p+=1){x.fillText(p,X(p),T+h+11);}
 x.fillText(tx('pH (Eh held at the sample value)','pH (Eh ditahan pada nilai sampel)'),L+w/2,T+h+25);
 x.textAlign='right';x.textBaseline='middle';for(let v=0;v<=1.0001;v+=0.25){x.fillText((v*100).toFixed(0)+'%',L-5,Y(v))}
 // sample marker
 if(isFinite(s.pH)){x.strokeStyle='#000';x.setLineDash([4,3]);x.beginPath();x.moveTo(X(s.pH),T);x.lineTo(X(s.pH),T+h);x.stroke();x.setLineDash([]);x.textAlign='center';x.textBaseline='bottom';x.fillStyle='#000';x.fillText(tx('sample pH','pH sampel'),X(s.pH),T+12)}
 // legend
 let ly=T+4;x.textAlign='left';x.textBaseline='top';x.font='12px system-ui,sans-serif';
 E.SPECIES.forEach((sp,k)=>{if(!show[k])return;x.fillStyle=COL[sp.id];x.fillRect(L+w+12,ly+2,11,11);x.fillStyle='#222';x.fillText(LAB[sp.id],L+w+28,ly);ly+=16});
 ly+=6;x.fillStyle='#555';x.fillText(tx('Bar under axis: first','Batang di bawah sumbu:'),L+w+12,ly);x.fillText(tx('supersaturated solid','padatan lewat jenuh pertama'),L+w+12,ly+14);
 $('epANote').textContent=tx(`Stacked percentages of dissolved Fe for ${s.name}'s totals, holding Eh at ${f(info.eh*1000,0)} mV while pH varies. Where a coloured bar appears under the axis, that solid is supersaturated and dissolved Fe would in reality be limited by precipitation; the percentages still describe whatever iron remains dissolved.`,`Persentase bertumpuk Fe terlarut untuk total ${s.name}, dengan Eh ditahan pada ${f(info.eh*1000,0)} mV sementara pH berubah. Di tempat batang berwarna muncul di bawah sumbu, padatan itu lewat jenuh dan Fe terlarut pada kenyataannya akan dibatasi oleh pengendapan; persentasenya tetap menggambarkan besi yang masih terlarut.`);
 // pct table at integer pH
 const cols=E.SPECIES.map((sp,k)=>k).filter(k=>show[k]);
 let tb='<tr><th>pH</th>'+cols.map(k=>`<th><span class="sw" style="background:${COL[E.SPECIES[k].id]}"></span>${LAB[E.SPECIES[k].id]}</th>`).join('')+tx('<th>Fe(II) total</th><th>Fe(III) total</th></tr>','<th>Total Fe(II)</th><th>Total Fe(III)</th></tr>');
 for(let p=1;p<=13;p++){const a=fr[p*10];let f2=0,f3=0;E.SPECIES.forEach((sp,k)=>sp.ox===2?f2+=a[k]:f3+=a[k]);
  tb+=`<tr${Math.round(s.pH)===p?' style="background:rgba(31,95,91,.08)"':''}><td>${p}</td>`+cols.map(k=>`<td>${a[k]*100<0.05?'·':f(a[k]*100,1)}</td>`).join('')+`<td>${f(f2*100,1)}</td><td>${f(f3*100,1)}</td></tr>`}
 $('epPct').innerHTML=tb}
function update(){
 const s=S[sel];if(!s){$('epBasis').textContent='';return}
 const t=E.totalsFromSample(s);
 $('epBasis').textContent=tx(`Diagram drawn for "${s.name}": Fe ${f(t.FeT*1e6,1)} µmol/L, SO₄ ${f(t.ST*1e3,2)} mmol/L, DIC ${f(t.CT*1e3,2)} mmol/L. Other samples are plotted on the same diagram; their field boundaries would shift with their own concentrations.`,`Diagram digambar untuk "${s.name}": Fe ${f(t.FeT*1e6,1)} µmol/L, SO₄ ${f(t.ST*1e3,2)} mmol/L, DIC ${f(t.CT*1e3,2)} mmol/L. Sampel lain diplot pada diagram yang sama; batas bidangnya akan bergeser sesuai konsentrasi masing-masing.`);
 drawDiagram(t);const info=sampleSpec();drawPH(info)}
renderTable();update();
})();
