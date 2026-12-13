const $ = s => document.querySelector(s);
const charts = { spectrum: $('#spectrumChart'), constants: $('#constantsChart'), absorption: $('#absorptionChart'), residualT: $('#residualTChart'), residualR: $('#residualRChart'), residualX: $('#residualXChart') };
const MATERIAL_DB = window.MATERIAL_DB || {};
const MATERIAL_IDS = Object.keys(MATERIAL_DB).sort((a,b)=>a.localeCompare(b,'en'));
const clamp = (x,a,b) => Math.max(a,Math.min(b,x));
const C = (re,im=0) => ({re,im});
const add = (a,b) => C(a.re+b.re,a.im+b.im);
const sub = (a,b) => C(a.re-b.re,a.im-b.im);
const mul = (a,b) => C(a.re*b.re-a.im*b.im,a.re*b.im+a.im*b.re);
const div = (a,b) => { const q=b.re*b.re+b.im*b.im||1e-30; return C((a.re*b.re+a.im*b.im)/q,(a.im*b.re-a.re*b.im)/q); };
const scale = (a,s) => C(a.re*s,a.im*s);
const abs2 = a => a.re*a.re+a.im*a.im;
const expi = z => { const e=Math.exp(-z.im); return C(e*Math.cos(z.re),e*Math.sin(z.re)); };

function coherentLayer(lambda,n,k,d,nIn,kIn,nOut,kOut){
  const N0=C(nIn,kIn),N1=C(n,k),N2=C(nOut,kOut);
  const r01=div(sub(N0,N1),add(N0,N1)),r12=div(sub(N1,N2),add(N1,N2));
  const t01=div(scale(N0,2),add(N0,N1)),t12=div(scale(N1,2),add(N1,N2));
  const phase=C(2*Math.PI*n*d/lambda,2*Math.PI*k*d/lambda);
  const e1=expi(phase),e2=expi(scale(phase,2));
  const den=add(C(1),mul(mul(r01,r12),e2));
  const r=div(add(r01,mul(r12,e2)),den),t=div(mul(mul(t01,t12),e1),den);
  return {R:abs2(r),T:Math.max(0,nOut/nIn)*abs2(t)};
}

function opticalModel(lambda,n,k,d,ns,ks,substrateUm){
  const front=coherentLayer(lambda,n,k,d,1,0,ns,ks);
  const reverse=coherentLayer(lambda,n,k,d,ns,ks,1,0);
  const Ns=C(ns,ks),one=C(1),rb=div(sub(Ns,one),add(Ns,one)),tb=div(scale(Ns,2),add(Ns,one));
  const Rb=abs2(rb),Tb=(1/ns)*abs2(tb);
  const A=Math.exp(-4*Math.PI*ks*substrateUm*1000/lambda);
  const den=Math.max(1e-9,1-reverse.R*Rb*A*A);
  return {R:clamp(front.R+front.T*reverse.T*Rb*A*A/den,0,1.5),T:clamp(front.T*Tb*A/den,0,1.5)};
}

function resolveMaterialId(value){const q=String(value||'').trim().toUpperCase();return q==='CUSTOM'?'CUSTOM':MATERIAL_IDS.find(id=>id.toUpperCase()===q)||null}
function nkAt(points,lambda){
  if(points.length===1)return{n:points[0][1],k:points[0][2]};
  if(lambda<=points[0][0])return{n:points[0][1],k:points[0][2]};
  if(lambda>=points.at(-1)[0])return{n:points.at(-1)[1],k:points.at(-1)[2]};
  let lo=0,hi=points.length-1;while(hi-lo>1){const m=(lo+hi)>>1;if(points[m][0]<=lambda)lo=m;else hi=m}
  const a=points[lo],b=points[hi],t=(lambda-a[0])/(b[0]-a[0]);return{n:a[1]+(b[1]-a[1])*t,k:a[2]+(b[2]-a[2])*t};
}
function substrateAt(lambda,v){return v.material==='CUSTOM'?{n:v.ns,k:v.ks}:nkAt(MATERIAL_DB[v.material],lambda)}

function sampleData(){
  const out=[];
  for(let lambda=370;lambda<=850;lambda+=2.5){
    const n=2.2-0.00048*(lambda-400)+0.018*Math.exp(-Math.pow((lambda-520)/95,2));
    const k=0;
    const substrate=nkAt(MATERIAL_DB.SIO2,lambda),m=opticalModel(lambda,n,k,286,substrate.n,substrate.k,1000);
    const noise=0.0015*Math.sin(lambda*.31)+0.0007*Math.cos(lambda*.73);
    out.push({lambda,T:clamp(m.T+noise,0,1),R:clamp(m.R-noise*.7,0,1),n,k});
  }
  return out;
}

let measured=sampleData(),result=null,fringeResult=null,busy=false;
let measurementInput=null, sampleSwapped=false, readingFile=false;

function parseMeasurement(text){
  const lines=text.replace(/^\uFEFF/,'').split(/\r\n?|\n/).filter(line=>line.trim()&&!line.trimStart().startsWith('#'));
  if(!lines.length)throw Error('データ行がありません');
  const separator=['\t',',',';'].find(delimiter=>lines[0].includes(delimiter));
  const split=line=>(separator?line.split(separator):line.trim().split(/\s+/))
    .map(value=>value.trim().replace(/^"(.*)"$/,'$1').trim());
  const number=value=>value?Number(value.replace(/[%％]$/,'')):NaN;
  const first=split(lines[0]);
  const hasHeader=!first.slice(0,3).every(value=>Number.isFinite(number(value)));
  const header=hasHeader?first.map(value=>value.toLowerCase().replace(/[ _-]/g,'')):[];
  const find=(pattern,fallback)=>{const index=header.findIndex(value=>pattern.test(value));return index<0?fallback:index;};
  const lambdaColumn=find(/^(lambda|wavelength|波長|λ)/,0);
  const tColumn=find(/^(t($|[%％(\[]|measured)|trans|透過)/,1);
  const rColumn=find(/^(r($|[%％(\[]|measured)|refl|反射)/,2);
  const rows=[];
  let missingCount=0;
  let explicitPercent=[header[tColumn],header[rColumn]].some(value=>/[%％]/.test(value??''));
  for(const line of lines.slice(hasHeader?1:0)){
    const fields=split(line);
    const lambda=number(fields[lambdaColumn]), T=number(fields[tColumn]), R=number(fields[rColumn]);
    if(Number.isFinite(lambda)&&lambda>0&&(!fields[tColumn]||!fields[rColumn])){
      missingCount++;
      continue;
    }
    if(![lambda,T,R].every(Number.isFinite)||lambda<=0||T<0||R<0)continue;
    explicitPercent||=/[%％]$/.test(fields[tColumn])||/[%％]$/.test(fields[rColumn]);
    rows.push({lambda,T,R});
  }
  rows.sort((a,b)=>a.lambda-b.lambda);
  const unique=rows.filter((row,i)=>i===0||row.lambda!==rows[i-1].lambda);
  if(unique.length<5)throw Error('有効な測定点が5点未満です');
  const unit=explicitPercent||unique.some(({T,R})=>T>1.5||R>1.5)?'percent':'fraction';
  return {rows:unique,unit,missingCount};
}

function normalizeMeasurement(rows,unit,swap){
  const scale=unit==='percent'?100:1;
  const normalized=rows.map(({lambda,T,R,...rest})=>({...rest,lambda,T:(swap?R:T)/scale,R:(swap?T:R)/scale}));
  if(normalized.some(({T,R})=>T>1.2||R>1.2))throw Error('T または R が範囲外です。入力単位を確認してください。');
  return normalized;
}

function fitCanvas(canvas){const dpr=window.devicePixelRatio||1,r=canvas.getBoundingClientRect();canvas.width=Math.round(r.width*dpr);canvas.height=Math.round(r.height*dpr);const ctx=canvas.getContext('2d');ctx.setTransform(dpr,0,0,dpr,0,0);return{ctx,w:r.width,h:r.height};}
function axes(ctx,w,h,p,yMin,yMax,right=false,dec=2){ctx.font='11px ui-monospace,monospace';ctx.strokeStyle='#1d313e';ctx.fillStyle='#66808f';ctx.lineWidth=1;for(let i=0;i<=4;i++){const y=p.t+(h-p.t-p.b)*i/4;if(!right){ctx.beginPath();ctx.moveTo(p.l,y);ctx.lineTo(w-p.r,y);ctx.stroke()}const v=yMax-(yMax-yMin)*i/4;ctx.fillText(v.toFixed(dec),right?w-p.r+7:5,y+4)}}
function line(ctx,data,key,color,xmin,xmax,ymin,ymax,p,w,h,dash=[],width=1.8){ctx.strokeStyle=color;ctx.lineWidth=width;ctx.setLineDash(dash);ctx.beginPath();data.forEach((d,i)=>{const x=p.l+(w-p.l-p.r)*(d.lambda-xmin)/(xmax-xmin),y=p.t+(h-p.t-p.b)*(ymax-d[key])/(ymax-ymin);i?ctx.lineTo(x,y):ctx.moveTo(x,y)});ctx.stroke();ctx.setLineDash([])}
function logAxes(ctx,w,h,p,ymin,ymax){const lo=Math.floor(Math.log10(ymin)),hi=Math.ceil(Math.log10(ymax)),span=Math.max(1,hi-lo);ctx.font='11px ui-monospace,monospace';ctx.strokeStyle='#1d313e';ctx.fillStyle='#66808f';ctx.lineWidth=1;for(let e=lo;e<=hi;e++){const y=p.t+(h-p.t-p.b)*(hi-e)/span;ctx.beginPath();ctx.moveTo(p.l,y);ctx.lineTo(w-p.r,y);ctx.stroke();ctx.fillText(`10${String(e).replace('-','⁻').replace('0','⁰').replace('1','¹').replace('2','²').replace('3','³').replace('4','⁴').replace('5','⁵').replace('6','⁶').replace('7','⁷').replace('8','⁸').replace('9','⁹')}`,5,y+4)}}
function logLine(ctx,data,key,color,xmin,xmax,ymin,ymax,p,w,h){const lo=Math.log10(ymin),hi=Math.log10(ymax);ctx.strokeStyle=color;ctx.lineWidth=2;ctx.beginPath();let started=false;for(const d of data){if(!(d[key]>0))continue;const x=p.l+(w-p.l-p.r)*(d.lambda-xmin)/(xmax-xmin),value=Math.max(ymin,Math.min(ymax,d[key])),y=p.t+(h-p.t-p.b)*(hi-Math.log10(value))/(hi-lo);started?ctx.lineTo(x,y):ctx.moveTo(x,y);started=true}ctx.stroke()}
const wavelengthAxes=new WeakMap();
function xAxis(ctx,data,p,w,h){
  wavelengthAxes.delete(ctx.canvas);
  if(!data.length || w<=p.l+p.r)return;
  const xmin=data[0].lambda,xmax=data.at(-1).lambda || xmin;
  if(xmax<=xmin)return;
  const width=w-p.l-p.r, bottom=h-p.b;
  const target=(xmax-xmin)/Math.max(2,Math.floor(width/54));
  const decade=10**Math.floor(Math.log10(target));
  const step=([1,2,2.5,5,10].find(n=>n*decade>=target))*decade;
  const minor=step/5, precision=Math.max(0,-Math.floor(Math.log10(step))+(step/decade===2.5?1:0));
  ctx.save();
  ctx.font='11px ui-monospace,monospace';ctx.textAlign='center';
  ctx.fillStyle='#a0b6c4';ctx.strokeStyle='#526d7e';ctx.lineWidth=1;
  ctx.beginPath();ctx.moveTo(p.l,bottom);ctx.lineTo(w-p.r,bottom);
  for(let i=Math.ceil(xmin/minor-1e-8);i<=Math.floor(xmax/minor+1e-8);i++){
    const value=i*minor,x=p.l+width*(value-xmin)/(xmax-xmin),major=i%5===0;
    ctx.moveTo(x,bottom);ctx.lineTo(x,bottom+(major?5:3));
    if(major)ctx.fillText(value.toFixed(precision),x,bottom+17);
  }
  ctx.stroke();
  ctx.fillText('波長 λ [nm]',p.l+width/2,h-1);
  ctx.restore();
  wavelengthAxes.set(ctx.canvas,{xmin,xmax,left:p.l,right:w-p.r,top:p.t,bottom});
  return{xmin,xmax};
}

function enableWavelengthCursor(){
  const tooltip=document.createElement('div'),guide=document.createElement('div');
  tooltip.className='wavelength-tooltip';guide.className='wavelength-guide';
  tooltip.hidden=guide.hidden=true;
  document.body.append(guide,tooltip);
  const hide=()=>{tooltip.hidden=guide.hidden=true};
  for(const canvas of Object.values(charts)){
    canvas.addEventListener('pointermove',event=>{
      const axis=wavelengthAxes.get(canvas),rect=canvas.getBoundingClientRect();
      const x=event.clientX-rect.left,y=event.clientY-rect.top;
      if(!axis || x<axis.left || x>axis.right || y<axis.top || y>axis.bottom)return hide();
      const wavelength=axis.xmin+(x-axis.left)/(axis.right-axis.left)*(axis.xmax-axis.xmin);
      tooltip.textContent=`λ = ${wavelength.toFixed(2)} nm`;
      tooltip.hidden=guide.hidden=false;
      tooltip.style.left=`${Math.max(4,Math.min(event.clientX+10,window.innerWidth-tooltip.offsetWidth-4))}px`;
      tooltip.style.top=`${Math.max(4,event.clientY-tooltip.offsetHeight-8)}px`;
      guide.style.left=`${event.clientX}px`;
      guide.style.top=`${rect.top+axis.top}px`;
      guide.style.height=`${axis.bottom-axis.top}px`;
    });
    canvas.addEventListener('pointerleave',hide);
    canvas.addEventListener('pointercancel',hide);
  }
  window.addEventListener('scroll',hide,true);
  window.addEventListener('resize',hide);
}
function drawSpectrum(){const {ctx,w,h}=fitCanvas(charts.spectrum),p={l:47,r:18,t:12,b:31};ctx.clearRect(0,0,w,h);axes(ctx,w,h,p,0,1,false,2);const x=xAxis(ctx,measured,p,w,h);if(!x)return;line(ctx,measured,'T','#47d7e8',x.xmin,x.xmax,0,1,p,w,h,[],1.4);line(ctx,measured,'R','#ff9e57',x.xmin,x.xmax,0,1,p,w,h,[],1.4);const ratioMeasured=measured.map(q=>({...q,Xplot:clamp(q.T/Math.max(1e-6,1-q.R),0,1)}));line(ctx,ratioMeasured,'Xplot','#9ce36b',x.xmin,x.xmax,0,1,p,w,h,[],1.1);if(result){line(ctx,result.fitPoints,'Tfit','#4797ff',x.xmin,x.xmax,0,1,p,w,h,[5,3],2);line(ctx,result.fitPoints,'Rfit','#f2744b',x.xmin,x.xmax,0,1,p,w,h,[5,3],2);if(result.fitPoints[0]?.Xfit!==undefined){const ratioFit=result.fitPoints.map(q=>({...q,Xplot:clamp(q.Xfit,0,1)}));line(ctx,ratioFit,'Xplot','#d4ef78',x.xmin,x.xmax,0,1,p,w,h,[3,3],1.6)}ctx.font='bold 10px ui-monospace,monospace';ctx.textAlign='center';ctx.textBaseline='middle';for(const q of result.peaks){const px=p.l+(w-p.l-p.r)*(q.lambda-x.xmin)/(x.xmax-x.xmin),py=p.t+(h-p.t-p.b)*(1-q.value),label=String(q.order),ly=clamp(py+(q.type>0?15:-15),p.t+8,h-p.b-8),tw=ctx.measureText(label).width+8;ctx.fillStyle='rgba(7,18,25,.88)';ctx.fillRect(px-tw/2,ly-7,tw,14);ctx.strokeStyle='#f7fbfc';ctx.lineWidth=1.5;ctx.beginPath();ctx.arc(px,py,4,0,Math.PI*2);ctx.stroke();ctx.fillStyle='#f7fbfc';ctx.fillText(label,px,ly)}ctx.textAlign='start';ctx.textBaseline='alphabetic'}}
function drawConstants(){const {ctx,w,h}=fitCanvas(charts.constants),p={l:47,r:48,t:12,b:31};ctx.clearRect(0,0,w,h);const data=result?.points||measured,x=xAxis(ctx,data,p,w,h);if(!x)return;const ns=data.map(d=>d.n||1),ks=data.map(d=>d.k||0),nmin=Math.max(0,Math.floor((Math.min(...ns)-.2)*2)/2),nmax=Math.ceil((Math.max(...ns)+.2)*2)/2,kraw=Math.max(...ks),kmax=Math.max(.1,Math.ceil(kraw*10+.2)/10);axes(ctx,w,h,p,nmin,nmax,false,2);axes(ctx,w,h,p,0,kmax,true,2);line(ctx,data,'n','#a995ff',x.xmin,x.xmax,nmin,nmax,p,w,h,[],2);line(ctx,data,'k','#9ce36b',x.xmin,x.xmax,0,kmax,p,w,h,[],2);ctx.fillStyle='#a995ff';ctx.fillText('n',8,11);ctx.fillStyle='#9ce36b';ctx.fillText('k',w-18,11)}
function drawAbsorption(){const {ctx,w,h}=fitCanvas(charts.absorption),p={l:62,r:18,t:12,b:31};ctx.clearRect(0,0,w,h);const data=result?.points?.map(q=>({...q,alphaCm:(q.alpha??4*Math.PI*(q.k||0)/q.lambda)*1e7}))||[],x=xAxis(ctx,data,p,w,h);if(!x)return;const positive=data.map(q=>q.alphaCm).filter(v=>v>0),raw=Math.max(...positive,1),amin=Math.max(1,10**Math.floor(Math.log10(Math.max(1,Math.min(...positive,1))))),amax=Math.max(10,10**Math.ceil(Math.log10(raw)));logAxes(ctx,w,h,p,amin,amax);logLine(ctx,data,'alphaCm','#ffd166',x.xmin,x.xmax,amin,amax,p,w,h);ctx.fillStyle='#ffd166';ctx.font='11px ui-monospace,monospace';ctx.fillText('α [cm⁻¹] · log',5,11)}
function drawResidual(canvas,key,color,label){
  const {ctx,w,h}=fitCanvas(canvas),p={l:54,r:16,t:12,b:31},data=result?.points||[];ctx.clearRect(0,0,w,h);const x=xAxis(ctx,data,p,w,h);if(!x)return;const maxAbs=Math.max(1e-5,...data.map(q=>Math.abs(q[key]||0))),tolerance=key==='resR'?(result?.rTolerance||0):0,limit=Math.max(maxAbs,tolerance)*1.05;axes(ctx,w,h,p,-limit,limit,false,3);
  const horizontal=(value,stroke,dash)=>{const y=p.t+(h-p.t-p.b)*(limit-value)/(2*limit);ctx.strokeStyle=stroke;ctx.setLineDash(dash);ctx.beginPath();ctx.moveTo(p.l,y);ctx.lineTo(w-p.r,y);ctx.stroke()};horizontal(0,'#526977',[3,3]);if(tolerance){horizontal(tolerance,'#ffd166',[5,4]);horizontal(-tolerance,'#ffd166',[5,4])}ctx.setLineDash([]);line(ctx,data,key,color,x.xmin,x.xmax,-limit,limit,p,w,h,[],1.5);
  const rmse=Math.sqrt(data.reduce((s,q)=>s+(q[key]||0)**2,0)/Math.max(1,data.length));ctx.fillStyle=color;ctx.font='11px ui-monospace,monospace';ctx.fillText(`${label}  RMSE ${rmse.toExponential(2)}${tolerance?` / 許容 ${tolerance.toExponential(1)}`:''}`,p.l+4,p.t+13);
}
function render(){drawSpectrum();drawConstants();drawAbsorption();drawResidual(charts.residualT,'resT','#47d7e8','ΔT');drawResidual(charts.residualR,'resR','#ff9e57','ΔR');drawResidual(charts.residualX,'resX','#9ce36b','Δ[T/(1−R)]');$('#fringeValue').textContent=result?.peaks?.length??'—';$('#rangeValue').textContent=`${measured.length}点 · ${Math.round(measured[0].lambda)}–${Math.round(measured.at(-1).lambda)} nm`;}

function values(){return{material:resolveMaterialId($('#materialInput').value),ns:+$('#nsInput').value,ks:+$('#ksInput').value,sub:+$('#substrateThickness').value,dmin:+$('#dMin').value,dmax:+$('#dMax').value,nmin:+$('#nMin').value,nmax:+$('#nMax').value,channel:$('#fringeChannel').value,meanMethod:$('#meanMethod').value,shortWaveOrder:$('#shortWaveOrder').value===''?null:+$('#shortWaveOrder').value,prominence:2*+$('#peakAmplitude').value/100,constantN:+$('#constantFilmN').value,fixedThickness:+$('#fixedThickness').value,rTolerance:+$('#reflectanceTolerance').value/100};}
const pause=()=>new Promise(r=>setTimeout(r,0));
async function analyze(){
  if(busy)return;const v=values();if(!v.material)return setState('入力エラー','データベースから基板材料を選択してください','error');if(!(v.ns>=1&&v.ks>=0&&v.dmin>0&&v.dmax>v.dmin&&v.nmax>v.nmin&&v.prominence>=.0002&&v.prominence<=1&&(v.shortWaveOrder===null||(Number.isSafeInteger(v.shortWaveOrder)&&v.shortWaveOrder>=1))&&v.rTolerance>0&&v.rTolerance<=.2))return setState('入力エラー','探索範囲、最終次数、フリンジの振動幅、または許容RMSEを確認してください','error');
  if(v.material!=='CUSTOM'){const p=MATERIAL_DB[v.material],lo=p[0][0],hi=p.at(-1)[0];if(p.length>1&&(measured[0].lambda<lo||measured.at(-1).lambda>hi))return setState('波長範囲外',`${v.material} は ${lo.toFixed(1)}–${hi.toFixed(1)} nm の範囲で利用できます`,'error')}
  busy=true;result=null;fringeResult=null;$('#analyzeBtn').disabled=true;$('#absorptionAnalyzeBtn').disabled=true;$('#exportBtn').disabled=true;$('#absorptionStep').classList.remove('ready');$('#absorptionBadge').textContent='膜厚未確定';$('#kLegend').textContent='k₁ = 0（膜厚解析）';$('#modelText').textContent='膜厚はMaku理論編2〜4に基づきk₁=0で決定します。極値から求めたn₁を吸収解析の初期値にします。';setState('解析中','フリンジ極値を検出しています','running');render();await pause();
  try{
    result=FringeAnalysis.analyze(measured,{channel:v.channel,meanMethod:v.meanMethod,shortWaveOrder:v.shortWaveOrder,prominence:v.prominence,smoothing:7,nMin:v.nmin,nMax:v.nmax,constantN:v.constantN,fixedThickness:v.fixedThickness,dMin:v.dmin,dMax:v.dmax,substrateThickness:v.sub,substrateAt:lambda=>substrateAt(lambda,v),model:opticalModel});result.settings={...result.settings,...v};fringeResult=result;
    $('#thicknessValue').textContent=result.thickness.toFixed(1);$('#rmseValue').textContent=result.rmse.toFixed(4);$('#exportBtn').disabled=false;$('#modelText').textContent='極値間のn₁は形状を保つ三次補間し、フリンジ範囲外ではそれぞれ端のn₁を一定値として使います。';if(!result.peaks.length) $('#modelText').textContent=`入力したn₁=${result.constantN}と膜厚を全波長で使用しました。`;$('#orderRangeHint').textContent=result.peaks.length?`低吸収域 m${result.coreLastOrder} まで。指定範囲 m${result.coreLastOrder}〜m${result.maxAvailableOrder}。`:'指定できる干渉次数はありません。';setState(result.twoPeakEstimate?'2極値による推定':'完了',!result.peaks.length?'一定n₁・入力膜厚':`${result.peaks.length}極値（端部延長 +${result.edgeExtendedCount||0}） · 次数 ${result.orderStart}–${result.orderStart+result.peaks.length-1} · ${Math.round(result.fitRange[0])}–${Math.round(result.fitRange[1])} nm`,'');render();
    $('#absorptionStep').classList.add('ready');$('#absorptionBadge').textContent='膜厚確定';$('#absorptionAnalyzeBtn').disabled=false;
  }catch(e){console.error(e);setState('解析失敗',e.message||'計算中に問題が発生しました','error')}finally{busy=false;$('#analyzeBtn').disabled=false}
}
async function analyzeAbsorption(){
  if(busy||!fringeResult)return;const v=values();if(!(v.rTolerance>0&&v.rTolerance<=.2))return setState('入力エラー','許容RMSEを確認してください','error');busy=true;$('#analyzeBtn').disabled=true;$('#absorptionAnalyzeBtn').disabled=true;$('#exportBtn').disabled=true;setState('吸収解析中','T・R・比率をフィットしています','running');await pause();
  try{const absorption=await AbsorptionAnalysis.extractAbsorption(fringeResult.points,{thickness:fringeResult.thickness,adjustN:true,fitFringeSpread:$('#fitFringeSpread').checked,rTolerance:v.rTolerance,substrateThickness:fringeResult.settings.sub,substrateAt:fringeResult.settings.substrateAt,model:opticalModel,onProgress:async f=>{setState('吸収解析中',`T・R・比率を同時評価 ${Math.round(f*100)}%`,'running');await pause()}});result={...absorption,constantN:fringeResult.constantN,peaks:fringeResult.peaks,orderStart:fringeResult.orderStart,shortWaveAnchor:fringeResult.shortWaveAnchor,twoPeakEstimate:fringeResult.twoPeakEstimate,settings:fringeResult.settings,fringeRange:fringeResult.fitRange};$('#rmseValue').textContent=result.rmse.toFixed(4);$('#absorptionBadge').textContent=result.converged?'α・k 収束':'許容値未収束';$('#kLegend').textContent='消衰係数 k₁（吸収解析）';$('#modelText').textContent=`各RMSE（%ポイント） R ${(100*result.reflectanceRmse).toFixed(2)}、T ${(100*result.transmissionRmse).toFixed(2)}、T/(1−R) ${(100*result.ratioRmse).toFixed(2)}。${result.twoPeakEstimate?'膜厚は2極値による推定。':''}最大|ΔR| ${(100*result.maxReflectanceResidual).toFixed(2)}ポイント（${result.maxReflectanceResidualNm.toFixed(2)} nm）。コントラスト補正の実効σ ${result.edgeSpread.toFixed(2)} → ${result.fringeSpread.toFixed(2)} nm（短波長側 → 長波長側）。Tがほぼゼロ（0.001%以下）の点 ${result.censoredCount} 点（計算値の上限超過 ${result.aboveFloorCount} 点）。`;setState(result.converged?'吸収係数を表示':'許容値に未収束',`反復 ${result.iterations} 回 · 許容RMSE ${(100*v.rTolerance).toFixed(2)} %ポイント`,result.converged?'':'error');$('#exportBtn').disabled=false;render()}
  catch(e){console.error(e);result=fringeResult;setState('吸収解析失敗',e.message||'吸収係数の計算中に問題が発生しました','error');$('#exportBtn').disabled=false;render()}finally{busy=false;$('#analyzeBtn').disabled=false;$('#absorptionAnalyzeBtn').disabled=false}
}
function setState(main,detail,cls){const e=$('#stateValue');e.textContent=main;e.className='state '+cls;$('#stateDetail').textContent=detail}
function updateMaterialUI(){
  const id=resolveMaterialId($('#materialInput').value),meta=$('#materialMeta'),custom=id==='CUSTOM';
  $('#nsInput').readOnly=!custom;$('#ksInput').readOnly=!custom;
  if(!id){meta.className='material-meta invalid';meta.textContent='一覧から有効な材料名を選択してください';return}
  if(custom){meta.className='material-meta';meta.textContent='任意の一定値を使用します';return}
  $('#materialInput').value=id;const p=MATERIAL_DB[id],mid=(measured[0].lambda+measured.at(-1).lambda)/2,s=nkAt(p,mid);$('#nsInput').value=s.n.toFixed(6);$('#ksInput').value=s.k.toFixed(6);meta.className='material-meta valid';meta.textContent=p.length===1?`${id} · 一定値 n=${s.n}, k=${s.k}`:`${id} · ${p.length} 点 · ${p[0][0].toFixed(1)}–${p.at(-1)[0].toFixed(1)} nm`;
}
function loadRows(rows,name){$('#shortWaveOrder').value='';$('#orderRangeHint').textContent='空欄で連続する候補をすべて採用。解析後に指定範囲を表示します。';measured=rows;result=null;fringeResult=null;$('#dataBadge').textContent=name;$('#thicknessValue').textContent='—';$('#rmseValue').textContent='—';$('#exportBtn').disabled=true;$('#absorptionAnalyzeBtn').disabled=true;$('#absorptionStep').classList.remove('ready');$('#absorptionBadge').textContent='膜厚未確定';$('#kLegend').textContent='k₁ = 0（膜厚解析）';$('#modelText').textContent='膜厚はMaku理論編2〜4に基づきk₁=0で決定します。極値間のn₁は形状を保つ三次補間し、フリンジ範囲外では端のn₁を使います。';setState('準備完了','解析条件を確認してください','');updateMaterialUI();render()}
function updateMeasurementControls(){
  const unit=measurementInput?.unit??'fraction';
  $('#unitPercent').disabled=$('#unitFraction').disabled=!measurementInput;
  $('#unitPercent').setAttribute('aria-pressed',String(unit==='percent'));
  $('#unitFraction').setAttribute('aria-pressed',String(unit==='fraction'));
  const swapped=measurementInput?.swap??sampleSwapped;
  $('#swapTR').setAttribute('aria-pressed',String(swapped));
  $('#swapTR').textContent=swapped?'TとRを元に戻す':'TとRを交換';
}
function applyMeasurement(input){
  const rows=normalizeMeasurement(input.rows,input.unit,input.swap);
  measurementInput=input;
  loadRows(rows,input.name);
  if(input.missingCount)setState('準備完了',`TまたはRが空欄の${input.missingCount}点を除外しました`,'');
  updateMeasurementControls();
}
function changeMeasurementUnit(unit){
  if(busy||readingFile||!measurementInput||measurementInput.unit===unit)return;
  try{applyMeasurement({...measurementInput,unit});}
  catch(e){setState('単位を変更できません',e.message,'error');}
}
function swapMeasurement(){
  if(busy||readingFile)return;
  if(measurementInput){
    applyMeasurement({...measurementInput,swap:!measurementInput.swap});
  }else{
    sampleSwapped=!sampleSwapped;
    loadRows(normalizeMeasurement(sampleData(),'fraction',sampleSwapped),'サンプル');
    updateMeasurementControls();
  }
}
async function handleFile(file){
  if(busy||readingFile)return;
  readingFile=true;
  try{
    const input=parseMeasurement(await file.text());
    if(busy)return;
    const name=file.name.length>18?file.name.slice(0,15)+'…':file.name;
    applyMeasurement({...input,name,swap:false});
  }catch(e){setState('読込エラー',e.message,'error');}
  finally{readingFile=false;$('#fileInput').value='';}
}
function exportCSV(){
  if(!result)return;const hasK=result.stage==='absorption';
  const h=`wavelength_nm,T_measured,R_measured,T_fitted,R_fitted,internal_T_measured,internal_T_fitted,film_n1,film_k1,absorption_coefficient_per_nm${hasK?',k_evidence_T_weight,T_at_or_below_detection_limit':''},substrate_n,substrate_k,T_residual,R_residual,internal_T_residual\n`;
  const body=result.points.map(p=>{const X=p.X??p.T/Math.max(1e-6,1-p.R),Xfit=p.Xfit??p.Tfit/Math.max(1e-6,1-p.Rfit),alpha=p.alpha??4*Math.PI*(p.k||0)/p.lambda;return[p.lambda,p.T,p.R,p.Tfit,p.Rfit,X,Xfit,p.n,p.k,alpha,...(hasK?[p.transmissionWeight,1-p.transmissionWeight]:[]),p.substrate_n,p.substrate_k,p.resT,p.resR,hasK?p.resX:Xfit-X].map(v=>Number(v).toPrecision(9)).join(',')}).join('\n');
  const peakList=(result.peaks||[]).map(p=>`${p.lambda.toFixed(4)}:${p.type>0?'max':'min'}:m${p.order}:n${p.n.toFixed(7)}`).join('|');
  const convergence=hasK?`, r_tolerance=${result.rTolerance.toPrecision(6)}, converged=${result.converged?1:0}, iterations=${result.iterations}, max_reflectance_residual=${result.maxReflectanceResidual.toPrecision(6)}, max_reflectance_residual_nm=${result.maxReflectanceResidualNm}, effective_thickness_spread_nm=${result.fringeSpread.toPrecision(6)}, edge_effective_thickness_spread_nm=${result.edgeSpread.toPrecision(6)}, edge_contrast_start_nm=${result.edgeNm.toPrecision(8)}, edge_contrast_transition_nm=75`:'';
  const extra=hasK?`, absorption_edge_nm=${result.absorptionEdge.toFixed(6)}, transmission_reliability_limit=${result.transmissionLimit.toPrecision(6)}, lowT_residuals=upper_limit_excess, reflectance_rmse=${result.reflectanceRmse.toPrecision(6)}, log_transmission_rmse=${result.logTransmissionRmse.toPrecision(6)}, log_ratio_rmse=${result.logRatioRmse.toPrecision(6)}, transmission_rmse=${result.transmissionRmse.toPrecision(6)}, censored_points=${result.censoredCount}, above_floor_points=${result.aboveFloorCount}, ratio_rmse=${result.ratioRmse.toPrecision(6)}${convergence}`:', k1=0';
  const method=result.method??(result.peaks.length?'fringe_order_shape_preserving_cubic':'constant_n_known_thickness');
  const indexMode=result.method==='fringe_locked_nk_censored_TRX_fit'?', n_mode=fringe_cubic_locked':result.peaks.length?', n_mode=fringe_cubic_constant_edges':`, n_mode=constant_input, constant_n1=${result.constantN}`;
  const shortWave=result.shortWaveAnchor?`, short_wave_source_nm=${result.shortWaveAnchor.lambda.toFixed(6)}, short_wave_source_order=${result.shortWaveAnchor.order}`:'',meta=`# method=${method}, thickness_nm=${result.thickness.toFixed(6)}, rmse=${result.rmse.toPrecision(6)}, substrate=${result.settings.material}${extra}${indexMode}${shortWave}\n# fringe_peaks=${peakList}\n`;
  const a=document.createElement('a');a.href=URL.createObjectURL(new Blob([meta+h+body],{type:'text/csv'}));a.download=hasK?'thin-film-absorption-fit.csv':'thin-film-fringe-fit.csv';a.click();setTimeout(()=>URL.revokeObjectURL(a.href),1000);
}

window.addEventListener('resize',render);$('#analyzeBtn').onclick=analyze;$('#absorptionAnalyzeBtn').onclick=analyzeAbsorption;$('#exportBtn').onclick=exportCSV;
$('#helpBtn').onclick=()=>$('#helpDialog').showModal();$('#closeHelp').onclick=$('#closeHelpButton').onclick=()=>$('#helpDialog').close();
$('#sampleBtn').onclick=()=>{
  if(busy||readingFile)return;
  measurementInput=null;sampleSwapped=false;
  loadRows(sampleData(),'サンプル');updateMeasurementControls();
};
$('#fileInput').onchange=e=>e.target.files[0]&&handleFile(e.target.files[0]);
$('#unitPercent').onclick=()=>changeMeasurementUnit('percent');
$('#unitFraction').onclick=()=>changeMeasurementUnit('fraction');
$('#swapTR').onclick=swapMeasurement;
updateMeasurementControls();
const dz=$('#dropzone');['dragenter','dragover'].forEach(x=>dz.addEventListener(x,e=>{e.preventDefault();dz.classList.add('drag')}));['dragleave','drop'].forEach(x=>dz.addEventListener(x,e=>{e.preventDefault();dz.classList.remove('drag')}));dz.addEventListener('drop',e=>e.dataTransfer.files[0]&&handleFile(e.dataTransfer.files[0]));
['dMin','dMax'].forEach(id=>$('#'+id).addEventListener('input',()=>$('#thicknessRangeText').textContent=`${$('#dMin').value} – ${$('#dMax').value} nm`));
$('#materialList').innerHTML=['CUSTOM',...MATERIAL_IDS].map(id=>`<option value="${id}"></option>`).join('');
$('#materialInput').addEventListener('change',updateMaterialUI);$('#materialInput').addEventListener('input',updateMaterialUI);updateMaterialUI();

function registerWebMCP(){const context=document.modelContext;if(!context?.registerTool)return;const fail=e=>console.warn('WebMCP',e);try{Promise.resolve(context.registerTool({name:'configure_thin_film_analysis',title:'薄膜解析条件を設定',description:'データベースの基板材料と膜厚・n₁の探索範囲を設定して画面へ反映します。',inputSchema:{type:'object',properties:{substrate_material:{type:'string',description:'材料データベース名（例: BK7, SIO2, SI100_2）。任意定数は CUSTOM。'},substrate_n:{type:'number',minimum:1},substrate_k:{type:'number',minimum:0},substrate_thickness_um:{type:'number',minimum:0},thickness_min_nm:{type:'number',exclusiveMinimum:0},thickness_max_nm:{type:'number',exclusiveMinimum:0}},required:['substrate_material','thickness_min_nm','thickness_max_nm'],additionalProperties:false},annotations:{readOnlyHint:false,untrustedContentHint:false},execute(input){const material=resolveMaterialId(input.substrate_material);if(!material)throw Error('Unknown substrate material');if(input.thickness_max_nm<=input.thickness_min_nm)throw Error('thickness_max_nm must exceed thickness_min_nm');if(material==='CUSTOM'&&!(input.substrate_n>=1&&input.substrate_k>=0))throw Error('CUSTOM requires substrate_n and substrate_k');$('#materialInput').value=material;updateMaterialUI();if(material==='CUSTOM'){$('#nsInput').value=input.substrate_n;$('#ksInput').value=input.substrate_k}$('#substrateThickness').value=input.substrate_thickness_um??1000;$('#dMin').value=input.thickness_min_nm;$('#dMax').value=input.thickness_max_nm;$('#thicknessRangeText').textContent=`${input.thickness_min_nm} – ${input.thickness_max_nm} nm`;return{configured:true,substrate_material:material}}})).catch(fail);Promise.resolve(context.registerTool({name:'run_thin_film_analysis',title:'薄膜解析を実行',description:'現在表示中の透過率・反射率データのフリンジから膜厚 d と n₁(λ) を推定します。',inputSchema:{type:'object',properties:{},additionalProperties:false},annotations:{readOnlyHint:false,untrustedContentHint:false},async execute(){await analyze();if(!result)throw Error($('#stateDetail').textContent);return{thickness_nm:+result.thickness.toFixed(3),rmse:+result.rmse.toPrecision(5),substrate_material:result.settings.material,fringe_extrema:result.peaks.length,first_interference_order:result.orderStart,points:result.points.length}}})).catch(fail)}catch(e){fail(e)}}
registerWebMCP();enableWavelengthCursor();render();
