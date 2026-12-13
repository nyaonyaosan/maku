(function(global){
  const clamp=(x,a,b)=>Math.max(a,Math.min(b,x));
  const median=a=>{const b=[...a].sort((x,y)=>x-y),m=b.length>>1;return b.length%2?b[m]:(b[m-1]+b[m])/2};
  const quantile=(a,q)=>{const b=[...a].sort((x,y)=>x-y),x=(b.length-1)*q,i=Math.floor(x),t=x-i;return b[i]+((b[i+1]??b[i])-b[i])*t};

  function smooth(data,key,windowSize){
    const radius=Math.max(1,Math.floor(windowSize/2)),out=[];
    for(let i=0;i<data.length;i++){let sum=0,weight=0;for(let j=Math.max(0,i-radius);j<=Math.min(data.length-1,i+radius);j++){const w=radius+1-Math.abs(i-j);sum+=data[j][key]*w;weight+=w}out.push(sum/weight)}
    return out;
  }

  function refinePeak(data,y,i){
    const ym=y[i-1],y0=y[i],yp=y[i+1],den=ym-2*y0+yp;
    const delta=Math.abs(den)>1e-14?clamp(.5*(ym-yp)/den,-.75,.75):0;
    const lambda=data[i].lambda+delta*(delta>=0?data[i+1].lambda-data[i].lambda:data[i].lambda-data[i-1].lambda);
    return{lambda,value:y0-.25*(ym-yp)*delta,index:i};
  }

  function detectExtrema(data,key,windowSize,prominence){
    const y=smooth(data,key,windowSize),peaks=[];
    const noise=median(data.map((p,i)=>Math.abs(p[key]-y[i])))||0;
    const contrast=y.length?quantile(y,.95)-quantile(y,.05):0;
    const threshold=Math.max(prominence,noise*3,.12*contrast);
    let direction=0,high=0,low=0,extreme=0;
    for(let i=1;i<y.length;i++){
      if(!direction){
        if(y[i]>y[high])high=i;
        if(y[i]<y[low])low=i;
        if(y[high]-y[low]<threshold)continue;
        direction=high>low?1:-1;
        extreme=direction>0?high:low;
      }
      if(direction*(y[i]-y[extreme])>0)extreme=i;
      if(direction*(y[extreme]-y[i])<threshold)continue;
      if(extreme>0 && extreme<y.length-1){
        peaks.push({...refinePeak(data,y,extreme),type:direction});
      }
      direction=-direction;
      extreme=i;
    }
    return{smoothed:y,peaks:peaks.reverse(),threshold};
  }

  function extendShortWaveExtrema(core,all,spacing,maxCount){
    const out=core.map(p=>({...p}));if(out.length<2)return out;
    const candidates=all.filter(p=>p.lambda<out.at(-1).lambda-spacing*.5);
    for(const p of candidates){if(out.length-core.length>=maxCount)break;const last=out.at(-1);if(p.type!==-last.type)continue;const normalized=[];for(let i=Math.max(1,out.length-4);i<out.length;i++){const a=out[i-1],b=out[i],mid=(a.lambda+b.lambda)/2;normalized.push((a.lambda-b.lambda)/(mid*mid))}const expected=Math.max(spacing*2,median(normalized)*last.lambda*last.lambda),gap=last.lambda-p.lambda;if(gap<expected*.38)continue;if(gap>expected*1.85)break;out.push({...p,edgeExtended:true})}
    return out;
  }

  function interpPairs(points,lambda,key='value'){
    if(!points.length)return NaN;const p=[...points].sort((a,b)=>a.lambda-b.lambda);if(lambda<=p[0].lambda)return p[0][key];if(lambda>=p.at(-1).lambda)return p.at(-1)[key];let i=1;while(p[i].lambda<lambda)i++;const a=p[i-1],b=p[i],t=(lambda-a.lambda)/(b.lambda-a.lambda);return a[key]+(b[key]-a[key])*t;
  }

  function phase12(n,ns,ks){
    const ar=n-ns,ai=-ks,br=n+ns,bi=ks,q=br*br+bi*bi;
    const rr=(ar*br+ai*bi)/q,ri=(ai*br-ar*bi)/q;
    return-Math.atan2(ri,rr);
  }

  function theoreticalMean(lambda,n,substrate,opts){
    let lo=Infinity,hi=-Infinity;
    for(let j=0;j<48;j++){const phase=2*Math.PI*j/48,d=phase*lambda/(2*Math.PI*n),m=opts.model(lambda,n,0,d,substrate.n,substrate.k,opts.substrateThickness),v=m[opts.channel];lo=Math.min(lo,v);hi=Math.max(hi,v)}
    return opts.meanMethod==='arithmetic'?(lo+hi)/2:Math.sqrt(Math.max(0,lo*hi));
  }

  function solveAmplitudeN(peak,allPeaks,opts,seed){
    const maxima=allPeaks.filter(p=>p.type===1),minima=allPeaks.filter(p=>p.type===-1),upper=interpPairs(maxima,peak.lambda),lower=interpPairs(minima,peak.lambda);
    const target=opts.meanMethod==='arithmetic'?(upper+lower)/2:Math.sqrt(Math.max(0,upper*lower));
    const substrate=opts.substrateAt(peak.lambda),steps=90;let best={n:seed||((opts.nMin+opts.nMax)/2),error:Infinity,target,upper,lower};
    for(let i=0;i<=steps;i++){const n=opts.nMin+(opts.nMax-opts.nMin)*i/steps,e=Math.abs(theoreticalMean(peak.lambda,n,substrate,opts)-target)+Math.abs(n-(seed||n))*.00015;if(e<best.error)best={n,error:e,target,upper,lower}}
    let step=(opts.nMax-opts.nMin)/steps;for(let z=0;z<12;z++){let moved=false;for(const dir of[-1,1]){const n=clamp(best.n+dir*step,opts.nMin,opts.nMax),e=Math.abs(theoreticalMean(peak.lambda,n,substrate,opts)-target)+Math.abs(n-(seed||n))*.00015;if(e<best.error){best={...best,n,error:e};moved=true}}if(!moved)step*=.5}
    return best;
  }

  function anchorsFor(d,orderStart,peaks,opts){
    return peaks.map((p,i)=>{let n=p.amplitudeN;const order=orderStart+i;for(let z=0;z<18;z++){const s=opts.substrateAt(p.lambda),phi=phase12(n,s.n,s.k),next=p.lambda*(order*Math.PI-phi)/(4*Math.PI*d);n=clamp(.55*n+.45*next,opts.nMin,opts.nMax)}return{...p,n,order}});
  }

  function createFringeIndex(anchors) {
    const points=[...anchors].reverse();
    const widths=points.slice(1).map((p,i)=>p.lambda-points[i].lambda);
    const slopes=widths.map((width,i)=>(points[i+1].n-points[i].n)/width);
    // Zero endpoint slopes join the constant extensions without a kink.
    const tangent=points.map((_,i)=>{
      if(i===0 || i===points.length-1 || slopes[i-1]*slopes[i]<=0)return 0;
      const left=widths[i-1],right=widths[i];
      const a=2*right+left,b=right+2*left;
      return (a+b)/(a/slopes[i-1]+b/slopes[i]);
    });
    return wavelength=>{
      if(wavelength<=points[0].lambda)return points[0].n;
      if(wavelength>=points.at(-1).lambda)return points.at(-1).n;
      let i=0;
      while(wavelength>points[i+1].lambda)i++;
      const h=widths[i],t=(wavelength-points[i].lambda)/h,u=1-t;
      return (1+2*t)*u*u*points[i].n+t*u*u*h*tangent[i] +
        (3-2*t)*t*t*points[i+1].n-t*t*u*h*tangent[i+1];
    };
  }

  function evaluate(d,orderStart,peaks,data,opts){
    const anchors=anchorsFor(d,orderStart,peaks,opts), indexAt=createFringeIndex(anchors);let sum=0,count=0;
    const lo=peaks.at(-1).lambda,hi=peaks[0].lambda;
    for(const p of data){if(p.lambda<lo||p.lambda>hi)continue;const n=indexAt(p.lambda),s=opts.substrateAt(p.lambda),m=opts.model(p.lambda,n,0,d,s.n,s.k,opts.substrateThickness),dT=m.T-p.T,dR=m.R-p.R;sum+=(dT*dT+dR*dR)/2;count++}
    let shape=0,amplitude=0;for(let i=0;i<anchors.length;i++){amplitude+=Math.pow(anchors[i].n-anchors[i].amplitudeN,2);if(i&&anchors[i].n>anchors[i-1].n)shape+=Math.pow(anchors[i].n-anchors[i-1].n,2)}
    const rmse=Math.sqrt(sum/Math.max(1,count));return{score:rmse+.008*Math.sqrt(amplitude/anchors.length)+.08*Math.sqrt(shape/Math.max(1,anchors.length-1)),rmse,anchors};
  }

  function analyze(data,options){
    const opts={channel:'R',meanMethod:'geometric',smoothing:7,prominence:.10,nMin:1,nMax:4,...options};
    const energyCeiling=quantile(data.map(p=>p.T+p.R),.9),energyFloor=energyCeiling-Math.max(.03,.04*energyCeiling),eligible=data.filter(p=>p.T>.01&&p.T+p.R>=energyFloor);
    const spacing=median(data.slice(1).map((p,i)=>p.lambda-data[i].lambda).filter(x=>x>0))||1,segments=[];let segment=[];
    for(const p of eligible){if(segment.length&&p.lambda-segment.at(-1).lambda>spacing*3){segments.push(segment);segment=[]}segment.push(p)}if(segment.length)segments.push(segment);
    const usable=segments.sort((a,b)=>b.length-a.length)[0]||[];
    const fullDetected=detectExtrema(data,opts.channel,opts.smoothing,opts.prominence);
    // Confirm reversal using neighboring samples even at a low-loss boundary.
    const core=fullDetected.peaks.filter(p=>p.lambda>=usable[0]?.lambda && p.lambda<=usable.at(-1)?.lambda);
    const corePeakCount=core.length;
    if (corePeakCount < 2) {
      if (!(Number.isFinite(opts.constantN) && opts.constantN > 0 && Number.isFinite(opts.fixedThickness) && opts.fixedThickness > 0)) {
        throw Error('有効な干渉極値が2点未満です。振動幅を調整するか、「フリンジなしの場合」に一定のn₁と既知の膜厚を入力してください。');
      }
      return buildResult(data, opts, opts.fixedThickness, [], {constantN:opts.constantN});
    }
    const base=corePeakCount===2?fitTwoPeaks(core,data,opts):fitPeaks(core,data,opts);
    const coreLastOrder=base.orderStart+corePeakCount-1;
    const available=extendShortWaveExtrema(core,fullDetected.peaks,spacing,Infinity);
    if(corePeakCount===2){
      // A broad absorption feature can satisfy the spacing test by chance.
      // Require the next extremum to be consistent with the two-point phase.
      for(let i=corePeakCount;i<available.length;i++){
        const p=available[i],n=base.anchors.at(-1).n,sub=opts.substrateAt(p.lambda);
        const phase=4*n*base.d/p.lambda+phase12(n,sub.n,sub.k)/Math.PI;
        if(Math.abs(phase-(base.orderStart+i))>.35){
          available.length=i;
          break;
        }
      }
    }
    const maxAvailableOrder=base.orderStart+available.length-1;
    const lastOrder=opts.shortWaveOrder??maxAvailableOrder;
    if(lastOrder<coreLastOrder || lastOrder>maxAvailableOrder){
      throw Error(`短波長側の最終次数は ${coreLastOrder}〜${maxAvailableOrder} の範囲で指定するか、空欄にしてください。`);
    }
    const peaks=available.slice(0,lastOrder-base.orderStart+1);
    const edgeExtendedCount=peaks.length-corePeakCount;
    let best=base;
    if(edgeExtendedCount){
      if(corePeakCount===2){
        const seed=base.anchors.at(-1).n;
        const extra=peaks.slice(corePeakCount).map(p=>({...p,amplitudeN:seed}));
        const anchors=anchorsFor(base.d,coreLastOrder+1,extra,opts);
        best={...base,anchors:[...base.anchors,...anchors]};
      }else best=fitPeaks(peaks,data,opts,base.orderStart);
    }
    return buildResult(data, opts, best.d, best.anchors, {
      energyFloor, corePeakCount, edgeExtendedCount, orderStart:best.orderStart,
      roughThickness:best.roughD, threshold:fullDetected.threshold,coreLastOrder,maxAvailableOrder,
      twoPeakEstimate:corePeakCount===2
    });
  }

  function fitTwoPeaks(peaks,data,opts){
    const [long,short]=peaks;
    const seeds=peaks.map(p=>solveAmplitudeN(p,peaks,opts).n);
    const reference=median(seeds);
    const band=data.filter(p=>p.lambda>=short.lambda&&p.lambda<=long.lambda)
      .map(p=>({...p,substrate:opts.substrateAt(p.lambda)}));
    if(band.length<3)throw Error('2極値の間に有効な測定点が不足しています。');
    const inverseGap=1/short.lambda-1/long.lambda;
    const roughD=1/(4*reference*inverseGap);
    const nLow=Math.max(opts.nMin,reference*.8),nHigh=Math.min(opts.nMax,reference*1.2);
    const dLow=Math.max(opts.dMin||0,.45/(4*nHigh*inverseGap));
    const dHigh=Math.min(opts.dMax||Infinity,1.55/(4*nLow*inverseGap));
    let best=null;
    function consider(n,d){
      if(n<nLow||n>nHigh||d<dLow||d>dHigh||d<=0)return;
      const span=4*n*d*inverseGap;
      if(span<.45||span>1.55)return;
      let squared=0;
      for(const p of band){
        const m=opts.model(p.lambda,n,0,d,p.substrate.n,p.substrate.k,opts.substrateThickness);
        squared+=(m.R-p.R)**2+(m.T-p.T)**2;
      }
      const rmse=Math.sqrt(squared/(2*band.length));
      const score=rmse+.01*Math.abs(n-reference);
      if(!best||score<best.score)best={n,d,rmse,score};
    }
    for(let i=0;i<=80;i++){
      for(let j=0;j<=50;j++)consider(nLow+(nHigh-nLow)*j/50,dLow+(dHigh-dLow)*i/80);
    }
    if(!best)throw Error('2極値から膜厚候補を決められません。膜厚の探索範囲を確認してください。');
    for(let i=1;i<=4;i++){
      const {n,d}=best, dn=(nHigh-nLow)/50/2**i,dd=(dHigh-dLow)/80/2**i;
      for(let x=-2;x<=2;x++)for(let y=-2;y<=2;y++)consider(n+x*dn,d+y*dd);
    }
    const sub=opts.substrateAt(long.lambda);
    const phase=4*best.n*best.d/long.lambda+phase12(best.n,sub.n,sub.k)/Math.PI;
    const odd=(long.type===1)===(opts.channel==='R')?1:0;
    const orderStart=Math.max(odd,2*Math.round((phase-odd)/2)+odd);
    const anchors=peaks.map((p,i)=>({...p,n:best.n,order:orderStart+i}));
    return {...best,anchors,orderStart,roughD};
  }

  function fitPeaks(peaks,data,opts,fixedOrder){
    let seed=null;for(const p of peaks){const solved=solveAmplitudeN(p,peaks,opts,seed);p.amplitudeN=solved.n;p.envelopeHigh=solved.upper;p.envelopeLow=solved.lower;seed=solved.n}
    const rough=[];for(let i=0;i<peaks.length-1;i++){const a=peaks[i],b=peaks[i+1],den=4*a.amplitudeN*(a.lambda-b.lambda);if(den>0)rough.push(a.lambda*b.lambda/den)}
    if(!rough.length)throw Error('隣接する干渉極値から膜厚を推定できません。');
    const roughD=median(rough),p0=peaks[0],s0=opts.substrateAt(p0.lambda),phi0=phase12(p0.amplitudeN,s0.n,s0.k),roughOrder=Math.round((4*Math.PI*p0.amplitudeN*roughD/p0.lambda+phi0)/Math.PI);
    let best=null;
    for(let orderStart=fixedOrder??Math.max(1,roughOrder-3);orderStart<=(fixedOrder??roughOrder+3);orderStart++){
      const baseD=p0.lambda*(orderStart*Math.PI-phi0)/(4*Math.PI*p0.amplitudeN);if(!(baseD>0))continue;
      for(let j=0;j<=60;j++){const d=baseD*(.9+.2*j/60);if(d<(opts.dMin||0)||d>(opts.dMax||Infinity))continue;const ev=evaluate(d,orderStart,peaks,data,opts);if(!best||ev.score<best.score)best={...ev,d,orderStart}}
    }
    if(!best)throw Error('探索範囲内で干渉次数と膜厚の候補を決定できません。');
    return {...best,roughD};
  }

  function buildResult(data, opts, thickness, peaks, details) {
    const shortWaveAnchor = peaks.at(-1);
    const fitRange = peaks.length
      ? [shortWaveAnchor.lambda, peaks[0].lambda]
      : [data[0].lambda, data.at(-1).lambda];
    const indexAt=peaks.length?createFringeIndex(peaks):()=>details.constantN;
    const points = data.map(p => {
      const n = indexAt(p.lambda);
      const substrate = opts.substrateAt(p.lambda);
      const m = opts.model(p.lambda,n,0,thickness,substrate.n,substrate.k,opts.substrateThickness);
      return {...p,n,k:0,substrate_n:substrate.n,substrate_k:substrate.k,
        Tfit:m.T,Rfit:m.R,resT:m.T-p.T,resR:m.R-p.R,
        resX:m.T/Math.max(1e-6,1-m.R)-p.T/Math.max(1e-6,1-p.R),
        inFitRange:peaks.length>0 && p.lambda>=fitRange[0] && p.lambda<=fitRange[1]};
    });
    const fitPoints = peaks.length ? points.filter(p=>p.inFitRange) : points;
    const rmse = Math.sqrt(fitPoints.reduce((sum,p)=>sum+p.resT**2+p.resR**2,0)/(2*Math.max(1,fitPoints.length)));
    return {...details,thickness,peaks,points,fitPoints,fitRange,rmse,shortWaveAnchor,settings:opts};
  }

  global.FringeAnalysis={analyze,detectExtrema,createFringeIndex};
})(typeof window!=='undefined'?window:globalThis);
