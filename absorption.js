(function(global){
  const clamp=(x,a,b)=>Math.max(a,Math.min(b,x));
  const median=a=>{const b=[...a].sort((x,y)=>x-y),m=b.length>>1;return b.length%2?b[m]:(b[m-1]+b[m])/2};

  const ratio=(T,R)=>T/Math.max(1e-6,1-R);
  const nearZeroTransmission=1e-5; // Fractional T, equivalent to 0.001%.
  const logResidual=(predicted,reference,censored)=>{
    const residual=Math.log(Math.max(1e-12,predicted)/Math.max(1e-12,reference));
    return censored?Math.max(0,residual):residual;
  };

  function residuals(p,m,opts){
    const censored=!p.transmissionWeight;
    const tRef=censored?opts.transmissionLimit:p.T;
    const xRef=ratio(tRef,p.R), x=ratio(m.T,m.R);
    const t=m.T-tRef, dx=x-xRef;
    return {x,r:m.R-p.R,t:censored?Math.max(0,t):t,
      dx:censored?Math.max(0,dx):dx,
      logT:logResidual(m.T,tRef,censored),logX:logResidual(x,xRef,censored)};
  }

  function transmissionWeight(T,limit){
    return T>limit?1:0;
  }

  function broadenedModel(model,spread,edgeSpread=spread,edgeNm=0){
    // Three-point Gaussian quadrature for effective film-thickness spread.
    return (lambda,n,k,d,ns,ks,sub)=>{
      const t=clamp((lambda-edgeNm)/75,0,1);
      const weight=1-t*t*(3-2*t);
      const offset=Math.sqrt(3)*(spread+weight*(edgeSpread-spread));
      const center=model(lambda,n,k,d,ns,ks,sub);
      const lower=model(lambda,n,k,d-offset,ns,ks,sub);
      const upper=model(lambda,n,k,d+offset,ns,ks,sub);
      return {R:(4*center.R+lower.R+upper.R)/6,T:(4*center.T+lower.T+upper.T)/6};
    };
  }

  function fitEdgeSpread(targets,opts,spread){
    const first=targets.find(p=>p.inFitRange);
    if(!first)return {edgeSpread:spread,edgeNm:0};
    const edgeNm=first.lambda;
    const edge=targets.filter(p=>p.inFitRange && p.transmissionWeight && p.lambda<edgeNm+60);
    if(edge.length<12)return {edgeSpread:spread,edgeNm};
    let best=Infinity,edgeSpread=spread;
    for(let j=0;j<=16;j++){
      const value=spread+(Math.min(25,.06*opts.thickness)-spread)*j/16;
      const trial={...opts,model:broadenedModel(opts.model,spread,value,edgeNm)};
      let cost=0;
      for(const p of edge){
        const k=-Math.log(Math.min(1,p.X))*p.lambda/(4*Math.PI*opts.thickness);
        cost+=Math.min(...[.7,.85,1,1.15,1.3].map(f=>dataScore(p,p.n,f*k,trial)));
      }
      if(cost<best){best=cost;edgeSpread=value;}
    }
    return {edgeSpread,edgeNm};
  }

  function fitFringeSpread(targets,opts){
    const fringe=targets.filter(p=>p.inFitRange && p.transmissionWeight && p.X>.97);
    if(fringe.length<12)return 0;
    const maxSpread=Math.min(25,.06*opts.thickness);
    let bestSpread=0,bestCost=Infinity;
    for(let i=0;i<=24;i++){
      const spread=maxSpread*i/24;
      const trial=spread?{...opts,model:broadenedModel(opts.model,spread)}:opts;
      let cost=0;
      for(const p of fringe){
        const k=-Math.log(Math.min(1,p.X))*p.lambda/(4*Math.PI*opts.thickness);
        cost+=Math.min(dataScore(p,p.n,k,trial),dataScore(p,p.n,.8*k,trial),
          dataScore(p,p.n,1.2*k,trial));
      }
      if(cost<bestCost){bestCost=cost;bestSpread=spread;}
    }
    return bestSpread;
  }

  function dataScore(p,n,k,opts){
    const m=opts.model(p.lambda,n,k,opts.thickness,p.substrate.n,p.substrate.k,opts.substrateThickness);
    const d=residuals(p,m,opts);
    const scale=opts.rTolerance;
    // X is derived from T and R; divide the weight of the two transmission terms.
    const excessT=Math.max(0,p.T-opts.transmissionLimit);
    const reliability=excessT/(excessT+opts.transmissionLimit);
    const upperT=Math.max(0,m.T-Math.max(p.T,opts.transmissionLimit));
    const upperX=Math.max(0,d.x-ratio(Math.max(p.T,opts.transmissionLimit),p.R));
    const loss=reliability*((d.r+d.t)/Math.max(.003,scale))**2;
    const transparent=p.inFitRange && p.X>.95;
    const r=d.r/scale,t=d.t/scale,x=d.dx/scale;
    const squaredError=v=>transparent && Math.abs(v)<1?.25*v*v:v*v-(transparent?.75:0);
    const upperCost=.5*((upperT/scale)**2+(upperX/scale)**2)+
      .25*((Math.max(0,d.logT)/opts.logTolerance)**2+(Math.max(0,d.logX)/opts.logTolerance)**2);
    const lowerCost=.5*(squaredError(Math.min(0,t))+squaredError(Math.min(0,x)))+
      .25*((Math.min(0,d.logT)/opts.logTolerance)**2+(Math.min(0,d.logX)/opts.logTolerance)**2);
    return squaredError(r)+upperCost+reliability*lowerCost+loss;
  }

  function kTransition(a,b){
    const scale=Math.max(.012,.04*(1+(a+b)/2)),delta=Math.log1p(b)-Math.log1p(a);return .006*(delta/scale)*(delta/scale);
  }

  function kCandidates(p,opts,globalSearch){
    const grid=[0,p.k,opts.kMax],logMin=1e-8,logMax=Math.log(Math.max(logMin,opts.kMax)/logMin);if(globalSearch){for(let i=0;i<=88;i++)grid.push(opts.kMax*i/88);for(let i=0;i<=128;i++)grid.push(logMin*Math.exp(logMax*i/128))}else{const span=Math.max(.006,.22*(p.k+.015));for(let i=-12;i<=12;i++)grid.push(clamp(p.k+i*span/12,0,opts.kMax));for(const f of[.5,.7,.85,1.15,1.35,1.7])grid.push(clamp(p.k*f,0,opts.kMax))}
    grid.sort((a,b)=>a-b);const unique=grid.filter((k,i)=>!i||k-grid[i-1]>1e-12),scored=unique.map(k=>({k,data:dataScore(p,p.n,k,opts)})).sort((a,b)=>a.data-b.data).slice(0,18);scored.sort((a,b)=>a.k-b.k);return scored;
  }

  function solveKSequence(targets,opts,globalSearch){
    const sets=targets.map(p=>kCandidates(p,opts,globalSearch)),costs=[],backs=[];costs[0]=sets[0].map(c=>c.data);backs[0]=sets[0].map(()=>-1);
    for(let i=1;i<sets.length;i++){costs[i]=new Array(sets[i].length).fill(Infinity);backs[i]=new Array(sets[i].length).fill(-1);for(let j=0;j<sets[i].length;j++)for(let q=0;q<sets[i-1].length;q++){const value=costs[i-1][q]+sets[i][j].data+kTransition(sets[i-1][q].k,sets[i][j].k);if(value<costs[i][j]){costs[i][j]=value;backs[i][j]=q}}}
    let choice=costs.at(-1).reduce((best,v,i,a)=>v<a[best]?i:best,0);for(let i=sets.length-1;i>=0;i--){targets[i].k=sets[i][choice].k;choice=backs[i][choice]}
    for(let pass=0;pass<7;pass++){const forward=pass%2===0;for(let z=0;z<targets.length;z++){const i=forward?z:targets.length-1-z,p=targets[i],left=i?targets[i-1].k:null,right=i<targets.length-1?targets[i+1].k:null,score=k=>dataScore(p,p.n,k,opts)+(left===null?0:kTransition(left,k))+(right===null?0:kTransition(k,right));let bestK=p.k,best=score(bestK),step=Math.max(.00018,.025*(1+bestK))*Math.pow(.58,pass);for(const dir of[-1,1]){const k=clamp(bestK+dir*step,0,opts.kMax),value=score(k);if(value<best){best=value;bestK=k}}p.k=bestK}}
  }

  function createJointFit(targets,opts){
    // Interpolate optical constants on wavelength knots so every adjustment
    // is evaluated on a neighborhood, including across the detection limit.
    const knots=[{lambda:targets[0].lambda}];
    const spacing=Math.max(1.4,(targets.at(-1).lambda-targets[0].lambda)/700);
    for(const p of targets.slice(1,-1)){
      if(p.lambda-knots.at(-1).lambda>=spacing)knots.push({lambda:p.lambda});
    }
    if(targets.length>1)knots.push({lambda:targets.at(-1).lambda});
    const priorK=p=>Math.max(0,-Math.log(clamp(ratio(
      Math.max(p.T,opts.transmissionLimit),p.R),1e-12,1)))*p.lambda/(4*Math.PI*opts.thickness);
    let index=0;
    for(const knot of knots){
      while(targets[index].lambda<knot.lambda)index++;
      const p=targets[index];
      Object.assign(knot,{n:p.nInitial,k:priorK(p),nInitial:p.nInitial,priorK:priorK(p),p,
        transparent:p.inFitRange?clamp((p.X-.85)/.13,0,1):0, samples:[]});
    }
    let j=0;
    for(const p of targets){
      while(j<knots.length-2 && p.lambda>knots[j+1].lambda)j++;
      const left=knots[j],right=knots[j+1]??left;
      const t=left===right?0:(p.lambda-left.lambda)/(right.lambda-left.lambda);
      const sample={p,left,right,t};
      left.samples.push(sample);
      if(right!==left)right.samples.push(sample);
      if(p.inFitRange){
        left.fixedIndex=true;
        right.fixedIndex=true;
      }
    }
    function modelAt({p,left,right,t}){
      const correction=(1-t)*(left.n-left.nInitial)+t*(right.n-right.nInitial);
      return [p.inFitRange?p.nInitial:p.nInitial+correction,left.k+t*(right.k-left.k)];
    }
    // In low transmission, R constrains the surface index. Allow a steep
    // dispersion there while retaining curvature regularization and k continuity.
    const indexSmoothness=knot=>knot.fixedIndex?1:.025+.975*clamp(knot.p.X/.08,0,1);
    function bend(i){
      if(i<1 || i>=knots.length-1)return 0;
      const [a,b,c]=knots.slice(i-1,i+2);
      const t=(b.lambda-a.lambda)/(c.lambda-a.lambda);
      const nBend=b.n-a.n-t*(c.n-a.n), kBend=b.k-a.k-t*(c.k-a.k);
      return .23*indexSmoothness(b)*(nBend/.015)**2 + 3*(kBend/.012)**2;
    }
    const slopeCost=(a,b)=>{
      const delta=b.lambda-a.lambda;
      return .25*Math.max(indexSmoothness(a),indexSmoothness(b))*((b.n-a.n)/(.008*delta))**2+
        .15*((b.k-a.k)/(.006*delta))**2;
    };
    const indexBounds=knot=>{
      if(knot.fixedIndex)return [knot.nInitial,knot.nInitial];
      // In strongly attenuating regions the front surface dominates R.
      // Its lossless Fresnel inverse provides an upper search guide for n.
      const root=Math.sqrt(clamp(knot.p.R,0,.95));
      const surfaceIndex=(1+root)/(1-root);
      const attenuation=1-clamp(knot.p.X/.15,0,1);
      return [Math.max(.1,knot.nInitial-.7),
        Math.max(knot.nInitial+.7,knot.nInitial+attenuation*(surfaceIndex+.15-knot.nInitial))];
    };
    const candidates=knots.map(knot=>{
      const [low,high]=indexBounds(knot);
      return Array.from({length:knot.fixedIndex?1:141},(_,i)=>{
        const n=low+(high-low)*i/140;
        let k=knot.priorK,cost=dataScore(knot.p,n,k,opts);
        let step=Math.max(.004,k*.25);
        for(let pass=0;pass<9;pass++){
          for(const sign of [-1,1]){
            const trial=clamp(k+sign*step,0,opts.kMax);
            const value=dataScore(knot.p,n,trial,opts);
            if(value<cost){k=trial;cost=value;}
          }
          step*=.6;
        }
        const anchorWeight=.15*clamp(knot.p.X/.15,.02,1);
        return {n,k,cost:cost+anchorWeight*((n-knot.nInitial)/.1)**2+
          .08*((k-knot.priorK)/(.025+.25*knot.priorK))**2};
      });
    });
    let costs=candidates[0].map(p=>p.cost);
    const parents=[];
    for(let i=1;i<knots.length;i++){
      const back=[];
      const delta=knots[i].lambda-knots[i-1].lambda;
      const next=candidates[i].map((p,j)=>{
        let best=Infinity;
        candidates[i-1].forEach((q,k)=>{
          const smoothness=Math.max(indexSmoothness(knots[i-1]),indexSmoothness(knots[i]));
          const score=costs[k]+4*smoothness*((p.n-q.n)/(.008*delta))**2+
            2*((p.k-q.k)/(.006*delta))**2;
          if(score<best){best=score;back[j]=k;}
        });
        return best+p.cost;
      });
      parents[i]=back;costs=next;
    }
    let choice=costs.reduce((best,c,i)=>c<costs[best]?i:best,0);
    for(let i=knots.length-1;i>=0;i--){
      const {n,k}=candidates[i][choice];
      knots[i].n=n;knots[i].k=k;
      if(i)choice=parents[i][choice];
    }
    return function iterate(iteration){
      for(const backward of [false,true]){
        for(let z=0;z<knots.length;z++){
          const i=backward?knots.length-1-z:z, knot=knots[i];
          const [low,high]=indexBounds(knot);
          const score=()=>{
            const anchorWeight=.1*clamp(knot.p.X/.15,.02,1);
            let sum=anchorWeight*((knot.n-knot.nInitial)/.07)**2;
            sum+=(.02+8*knot.transparent)*((knot.k-knot.priorK)/(.02+.25*knot.priorK))**2;
            sum+=bend(i-1)+bend(i)+bend(i+1);
            if(i)sum+=slopeCost(knots[i-1],knot);
            if(i+1<knots.length)sum+=slopeCost(knot,knots[i+1]);
            for(const sample of knot.samples){
              const [n,k]=modelAt(sample);
              sum+=dataScore(sample.p,n,k,opts);
            }
            return sum;
          };
          let bestN=knot.n,bestK=knot.k,best=score();
          const tryPair=(n,k)=>{
            knot.n=clamp(n,low,high);knot.k=clamp(k,0,opts.kMax);
            const trial=score();
            if(trial<best){best=trial;bestN=knot.n;bestK=knot.k;}
          };
          let dn=knot.fixedIndex?0:iteration===0?.07:.035,dk=Math.max(.003,.3*knot.k);
          for(let pass=0;pass<9;pass++){
            const n=bestN,k=bestK;
            for(const a of dn?[-1,0,1]:[0])for(const b of [-1,0,1])if(a||b)tryPair(n+a*dn,k+b*dk);
            dn*=.62;dk*=.62;
          }
          knot.n=bestN;knot.k=bestK;
        }
      }
      for(const knot of knots)for(const sample of knot.samples){
        if(sample.left===knot)[sample.p.n,sample.p.k]=modelAt(sample);
      }
    };
  }

  function decreasingIsotonic(values){
    const blocks=[];for(let i=0;i<values.length;i++){blocks.push({sum:values[i],count:1,from:i,to:i});while(blocks.length>1&&blocks.at(-2).sum/blocks.at(-2).count<blocks.at(-1).sum/blocks.at(-1).count){const b=blocks.pop(),a=blocks.pop();blocks.push({sum:a.sum+b.sum,count:a.count+b.count,from:a.from,to:b.to})}}
    const out=new Array(values.length);for(const b of blocks)for(let i=b.from;i<=b.to;i++)out[i]=b.sum/b.count;return out;
  }

  function absorptionEdgeOf(targets){const fringePoints=targets.filter(p=>p.inFitRange),loss=fringePoints.map(p=>Math.max(0,1-p.T-p.R)),trend=decreasingIsotonic(loss),tail=trend.length?median(trend.slice(Math.floor(trend.length*.75))):0,threshold=tail+Math.max(.001,(trend[0]-tail)*.1),found=trend.findIndex(x=>x<=threshold),index=found<0?fringePoints.length-1:found;return fringePoints.length?fringePoints[Math.max(0,index)].lambda:targets.at(-1).lambda}

  function summarize(targets,opts){
    const points=targets.map(p=>{
      const {n,k,substrate:s,lambda}=p;
      const m=opts.model(lambda,n,k,opts.thickness,s.n,s.k,opts.substrateThickness);
      const d=residuals(p,m,opts);
      const {substrate,...point}=p;
      return {...point,Tfit:m.T,Rfit:m.R,Xfit:d.x,substrate_n:s.n,substrate_k:s.k,
        alpha:4*Math.PI*k/lambda,resR:d.r,resT:d.t,resX:d.dx,logT:d.logT,logX:d.logX};
    });
    const rms=key=>Math.sqrt(points.reduce((sum,p)=>sum+p[key]**2,0)/points.length);
    const reflectanceRmse=rms('resR'),transmissionRmse=rms('resT'),ratioRmse=rms('resX');
    const logTransmissionRmse=rms('logT'),logRatioRmse=rms('logX');
    const censored=points.filter(p=>!p.transmissionWeight);
    const aboveFloorCount=censored.filter(p=>p.resT>1e-8 || p.resX>1e-8).length;
    const converged=[reflectanceRmse,transmissionRmse,ratioRmse].every(x=>x<=opts.rTolerance) &&
      [logTransmissionRmse,logRatioRmse].every(x=>x<=opts.logTolerance) && aboveFloorCount===0;
    const worstR=points.reduce((best,p)=>Math.abs(p.resR)>Math.abs(best.resR)?p:best);
    return {points,fitPoints:points,rmse:Math.hypot(reflectanceRmse,transmissionRmse)/Math.SQRT2,
      reflectanceRmse,transmissionRmse,ratioRmse,logTransmissionRmse,logRatioRmse,
      censoredCount:censored.length,aboveFloorCount,converged,
      maxReflectanceResidual:Math.abs(worstR.resR),maxReflectanceResidualNm:worstR.lambda};
  }

  async function extractAbsorption(data, options) {
    const opts={kMax:8,transmissionLimit:nearZeroTransmission,rTolerance:.01,logTolerance:.18,maxIterations:30,adjustN:true,...options};
    if (!(opts.thickness>0)) throw Error('先に膜厚を設定してください。');
    const targets=[...data].sort((a,b)=>a.lambda-b.lambda).map(p=>({...p,nInitial:p.n,
      k:clamp(p.k??0,0,opts.kMax),X:ratio(p.T,p.R),
      transmissionWeight:transmissionWeight(p.T,opts.transmissionLimit),substrate:opts.substrateAt(p.lambda)}));
    const fringeSpread=opts.fitFringeSpread===false?0:fitFringeSpread(targets,opts);
    const {edgeSpread,edgeNm}=opts.fitFringeSpread===false || opts.fitEdgeContrast===false
      ? {edgeSpread:fringeSpread,edgeNm:0}:fitEdgeSpread(targets,opts,fringeSpread);
    if(fringeSpread||edgeSpread)opts.model=broadenedModel(opts.model,fringeSpread,edgeSpread,edgeNm);
    const iterateJoint=opts.adjustN?createJointFit(targets,opts):null;
    let previous=Infinity, best=null, iterations=0;
    for(let iteration=0;iteration<opts.maxIterations;iteration++){
      if(iterateJoint)iterateJoint(iteration);
      else solveKSequence(targets,opts,iteration===0);
      const fit=summarize(targets,opts);
      const objective=targets.reduce((sum,p)=>sum+dataScore(p,p.n,p.k,opts),0)/targets.length;
      if(!best || objective<best.objective || fit.converged) best={...fit,objective};
      iterations=iteration+1;
      if((!iterateJoint && fit.converged) || Math.abs(previous-objective)<1e-6)break;
      previous=objective;
      if(opts.onProgress)await opts.onProgress(iterations/opts.maxIterations);
    }
    if(opts.onProgress)await opts.onProgress(1);
    return {...best,iterations,fringeSpread,edgeSpread,edgeNm,thickness:opts.thickness,rTolerance:opts.rTolerance,
      transmissionLimit:opts.transmissionLimit,absorptionEdge:absorptionEdgeOf(best.points),
      stage:'absorption',method:opts.adjustN?'fringe_locked_nk_censored_TRX_fit':'fixed_n_censored_TRX_fit'};
  }

  global.AbsorptionAnalysis = {extractAbsorption};
})(typeof window!=='undefined'?window:globalThis);
