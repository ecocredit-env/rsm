/* RSM engine: designs, OLS with aliasing, ANOVA, diagnostics, desirability */
const RSM = (() => {
  // ---------- distributions ----------
  const lgamma = x => { const c=[76.18009172947146,-86.50532032941677,24.01409824083091,-1.231739572450155,0.1208650973866179e-2,-0.5395239384953e-5];
    let y=x,t=x+5.5; t-=(x+0.5)*Math.log(t); let s=1.000000000190015; for(const v of c) s+=v/++y; return -t+Math.log(2.5066282746310005*s/x); };
  function betacf(a,b,x){ let qab=a+b,qap=a+1,qam=a-1,c=1,d=1-qab*x/qap; if(Math.abs(d)<1e-300)d=1e-300; d=1/d; let h=d;
    for(let m=1;m<=300;m++){ const m2=2*m; let aa=m*(b-m)*x/((qam+m2)*(a+m2)); d=1+aa*d; if(Math.abs(d)<1e-300)d=1e-300; c=1+aa/c; if(Math.abs(c)<1e-300)c=1e-300; d=1/d; h*=d*c;
      aa=-(a+m)*(qab+m)*x/((a+m2)*(qap+m2)); d=1+aa*d; if(Math.abs(d)<1e-300)d=1e-300; c=1+aa/c; if(Math.abs(c)<1e-300)c=1e-300; d=1/d; const del=d*c; h*=del; if(Math.abs(del-1)<3e-14)break; } return h; }
  function ibeta(x,a,b){ if(x<=0)return 0; if(x>=1)return 1; const bt=Math.exp(lgamma(a+b)-lgamma(a)-lgamma(b)+a*Math.log(x)+b*Math.log(1-x));
    return x<(a+1)/(a+b+2) ? bt*betacf(a,b,x)/a : 1-bt*betacf(b,a,1-x)/b; }
  const fP = (F,d1,d2) => (!(F>=0)||d1<=0||d2<=0) ? NaN : ibeta(d2/(d2+d1*F), d2/2, d1/2);       // upper tail
  const tP = (t,df) => df<=0 ? NaN : ibeta(df/(df+t*t), df/2, 0.5);                               // two-sided
  function tInv(p2,df){ // two-sided p -> t
    let lo=0,hi=1e3; for(let i=0;i<200;i++){ const m=(lo+hi)/2; tP(m,df)>p2?lo=m:hi=m; } return (lo+hi)/2; }
  function normInv(p){ const a=[-39.69683028665376,220.9460984245205,-275.9285104469687,138.357751867269,-30.66479806614716,2.506628277459239],
    b=[-54.47609879822406,161.5858368580409,-155.6989798598866,66.80131188771972,-13.28068155288572],
    c=[-7.784894002430293e-3,-0.3223964580411365,-2.400758277161838,-2.549732539343734,4.374664141464968,2.938163982698783],
    d=[7.784695709041462e-3,0.3224671290700398,2.445134137142996,3.754408661907416]; const pl=0.02425;
    if(p<pl){const q=Math.sqrt(-2*Math.log(p));return(((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5])/((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1);}
    if(p>1-pl){const q=Math.sqrt(-2*Math.log(1-p));return-(((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5])/((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1);}
    const q=p-0.5,r=q*q; return(((((a[0]*r+a[1])*r+a[2])*r+a[3])*r+a[4])*r+a[5])*q/(((((b[0]*r+b[1])*r+b[2])*r+b[3])*r+b[4])*r+1); }

  // ---------- designs ----------
  function factorial2(k){ const out=[]; for(let i=0;i<2**k;i++) out.push([...Array(k)].map((_,j)=>(i>>j)&1?1:-1)); return out; }
  function design(type,k,centers,alphaOpt){
    const rows=[]; const add=(x,t)=>rows.push({x,type:t});
    if(type==='ccd'){ const a = alphaOpt==='face'?1 : alphaOpt==='rotatable'? Math.pow(2**k,0.25) : (+alphaOpt||1);
      factorial2(k).forEach(x=>add(x,'Factorial'));
      for(let i=0;i<k;i++) for(const s of [-1,1]){ const x=Array(k).fill(0); x[i]=s*a; add(x,'Axial'); }
    } else if(type==='bbd'){
      for(let i=0;i<k;i++) for(let j=i+1;j<k;j++) for(const [p,q] of [[-1,-1],[1,-1],[-1,1],[1,1]]){ const x=Array(k).fill(0); x[i]=p; x[j]=q; add(x,'Edge'); }
    } else if(type==='ff3'){
      for(let i=0;i<3**k;i++){ let v=i; const x=[]; for(let j=0;j<k;j++){ x.push((v%3)-1); v=Math.floor(v/3);} if(x.every(z=>z===0)) continue; add(x,'Factorial'); }
    } else if(type==='ff2'){ factorial2(k).forEach(x=>add(x,'Factorial')); }
    for(let c=0;c<centers;c++) add(Array(k).fill(0),'Centre');
    return rows;
  }

  // ---------- model terms ----------
  const L = i => String.fromCharCode(65+i);
  function terms(k,order){ // order 1 linear, 2 2FI, 3 quadratic, 4 cubic
    const T=[Array(k).fill(0)]; const e=(...ix)=>{const v=Array(k).fill(0); ix.forEach(i=>v[i]++); return v;};
    for(let i=0;i<k;i++) T.push(e(i));
    if(order>=2) for(let i=0;i<k;i++) for(let j=i+1;j<k;j++) T.push(e(i,j));
    if(order>=3) for(let i=0;i<k;i++) T.push(e(i,i));
    if(order>=4){ for(let i=0;i<k;i++) for(let j=i+1;j<k;j++) for(let l=j+1;l<k;l++) T.push(e(i,j,l));
      for(let i=0;i<k;i++) for(let j=0;j<k;j++) if(i!==j) T.push(e(i,i,j)); for(let i=0;i<k;i++) T.push(e(i,i,i)); }
    return T; }
  const tname = (e,names) => { if(e.every(v=>!v)) return 'Intercept'; let s=''; e.forEach((v,i)=>{ if(v) s+=(names?names[i]:L(i))+(v>1?(v===2?'²':'³'):''); }); return s; };
  const tdeg = e => e.reduce((a,b)=>a+b,0);
  const contains = (a,b) => a.every((v,i)=>v<=b[i]) && tdeg(a)<tdeg(b); // a is in hierarchy of b
  const evalT = (e,x) => e.reduce((p,v,i)=>p*(v?x[i]**v:1),1);

  // ---------- linear algebra ----------
  function inv(A){ const n=A.length, M=A.map((r,i)=>[...r,...Array(n).fill(0).map((_,j)=>i===j?1:0)]);
    for(let c=0;c<n;c++){ let p=c; for(let r=c+1;r<n;r++) if(Math.abs(M[r][c])>Math.abs(M[p][c])) p=r;
      if(Math.abs(M[p][c])<1e-12) return null; [M[c],M[p]]=[M[p],M[c]]; const d=M[c][c];
      for(let j=0;j<2*n;j++) M[c][j]/=d;
      for(let r=0;r<n;r++) if(r!==c){ const f=M[r][c]; if(f) for(let j=0;j<2*n;j++) M[r][j]-=f*M[c][j]; } }
    return M.map(r=>r.slice(n)); }
  // keep terms in order that are linearly independent on the observed points
  function estimable(X,T){ const n=X.length, Q=[], keep=[], aliased=[];
    T.forEach(e=>{ let v=X.map(x=>evalT(e,x)); const n0=Math.hypot(...v)||1;
      for(const q of Q){ const d=v.reduce((s,a,i)=>s+a*q[i],0); v=v.map((a,i)=>a-d*q[i]); }
      const nr=Math.hypot(...v); if(nr/n0>1e-7 && Q.length<n){ Q.push(v.map(a=>a/nr)); keep.push(e);} else aliased.push(e); });
    return {keep,aliased}; }

  // ---------- fit ----------
  function fit(X,y,T){
    const n=y.length, {keep,aliased}=estimable(X,T), p=keep.length;
    const M=X.map(x=>keep.map(e=>evalT(e,x)));
    const XtX=keep.map((_,a)=>keep.map((_,b)=>M.reduce((s,r)=>s+r[a]*r[b],0)));
    const C=inv(XtX); if(!C) return null;
    const Xty=keep.map((_,a)=>M.reduce((s,r,i)=>s+r[a]*y[i],0));
    const beta=C.map(r=>r.reduce((s,c,j)=>s+c*Xty[j],0));
    const yhat=M.map(r=>r.reduce((s,v,j)=>s+v*beta[j],0)), res=y.map((v,i)=>v-yhat[i]);
    const mean=y.reduce((a,b)=>a+b,0)/n, SST=y.reduce((s,v)=>s+(v-mean)**2,0), SSE=res.reduce((s,v)=>s+v*v,0);
    const dfE=n-p, MSE=dfE>0?SSE/dfE:NaN, dfM=p-1, SSM=SST-SSE;
    const h=M.map(r=>r.reduce((s,a,i)=>s+a*r.reduce((t,b,j)=>t+C[i][j]*b,0),0));
    // pure error
    const g=new Map(); X.forEach((x,i)=>{ const key=x.map(v=>v.toFixed(6)).join(','); (g.get(key)||g.set(key,[]).get(key)).push(y[i]); });
    let SSpe=0; g.forEach(v=>{ const m=v.reduce((a,b)=>a+b,0)/v.length; v.forEach(z=>SSpe+=(z-m)**2); });
    const dfpe=n-g.size, dfLOF=g.size-p, SSLOF=SSE-SSpe;
    const fM=dfE>0?(SSM/dfM)/MSE:NaN;
    const coef=keep.map((e,j)=>{ const se=Math.sqrt(MSE*C[j][j]), t=beta[j]/se; return {e,b:beta[j],se,t,p:dfE>0?tP(t,dfE):NaN,
      ss:beta[j]**2/C[j][j], F:dfE>0?(beta[j]**2/C[j][j])/MSE:NaN}; });
    // VIF (non-intercept) from correlation matrix of model columns
    const idx=keep.map((e,j)=>j).filter(j=>tdeg(keep[j])>0);
    if(idx.length){ const cols=idx.map(j=>{const c=M.map(r=>r[j]); const m=c.reduce((a,b)=>a+b,0)/n; const d=c.map(v=>v-m); const s=Math.hypot(...d)||1; return d.map(v=>v/s);});
      const R=cols.map(a=>cols.map(b=>a.reduce((s,v,i)=>s+v*b[i],0))), Ri=inv(R); idx.forEach((j,q)=>coef[j].vif=Ri?Ri[q][q]:NaN); }
    const allH1=h.some(v=>v>0.9999);
    const PRESS=allH1?NaN:res.reduce((s,e,i)=>s+(e/(1-h[i]))**2,0);
    const stud=res.map((e,i)=>e/Math.sqrt(MSE*(1-h[i]))), cooks=stud.map((s,i)=>s*s/p*h[i]/(1-h[i]));
    const fmin=Math.min(...yhat), fmax=Math.max(...yhat);
    return {n,p,keep,aliased,beta,C,yhat,res,h,stud,cooks,mean,SST,SSE,SSM,dfE,dfM,MSE,fM,pM:fP(fM,dfM,dfE),
      SSpe,dfpe,SSLOF,dfLOF,fLOF:(dfLOF>0&&dfpe>0&&SSpe>1e-12*SST)?(SSLOF/dfLOF)/(SSpe/dfpe):NaN, get pLOF(){return fP(this.fLOF,dfLOF,dfpe);},
      R2:SST>0?SSM/SST:NaN, adjR2:dfE>0?1-(SSE/dfE)/(SST/(n-1)):NaN, predR2:1-PRESS/SST, PRESS,
      sd:Math.sqrt(MSE), cv:100*Math.sqrt(MSE)/Math.abs(mean), adeq:dfE>0?(fmax-fmin)/Math.sqrt(p*MSE/n):NaN, coef,
      predict:x=>keep.reduce((s,e,j)=>s+beta[j]*evalT(e,x),0),
      interval:(x,alpha=0.05)=>{const r=keep.map(e=>evalT(e,x)), h0=r.reduce((s,a,i)=>s+a*r.reduce((t,b,j)=>t+C[i][j]*b,0),0), fit=r.reduce((s,a,j)=>s+a*beta[j],0);
        if(!(dfE>0)) return {fit,h0,se:NaN,lo:NaN,hi:NaN,loMean:NaN,hiMean:NaN};
        const tc=tInv(alpha,dfE), se=Math.sqrt(MSE*(1+h0)), sm=Math.sqrt(MSE*h0); return {fit,h0,se,lo:fit-tc*se,hi:fit+tc*se,loMean:fit-tc*sm,hiMean:fit+tc*sm};},
      predSE:x=>{const r=keep.map(e=>evalT(e,x)); return Math.sqrt(MSE*r.reduce((s,a,i)=>s+a*r.reduce((t,b,j)=>t+C[i][j]*b,0),0));} };
  }
  // hierarchical backward elimination
  function reduce(X,y,T,alpha=0.1){ let cur=T.slice(), f=fit(X,y,cur); const removed=[];
    for(let it=0;it<50 && f && f.dfE>0;it++){ const cand=f.coef.filter(c=>tdeg(c.e)>0 && !f.keep.some(o=>contains(c.e,o)) && c.p>alpha);
      if(!cand.length) break; cand.sort((a,b)=>b.p-a.p); removed.push(cand[0].e); cur=f.keep.filter(e=>e!==cand[0].e); f=fit(X,y,cur); }
    if(f) f.removed=removed; return f; }
  function fitSummary(X,y,k){ const names=['Linear','2FI','Quadratic','Cubic']; let prev=fit(X,y,[Array(k).fill(0)]); const out=[];
    for(let o=1;o<=4;o++){ const T=terms(k,o), f=fit(X,y,T); if(!f) break;
      const ddf=f.p-prev.p, seqF=(ddf>0&&f.dfE>0)?((prev.SSE-f.SSE)/ddf)/f.MSE:NaN;
      out.push({name:names[o-1],order:o,f,seqP:fP(seqF,ddf,f.dfE),seqF,ddf,aliased:f.aliased.length>0}); prev=f; }
    let sug=null; out.forEach(r=>{ if(!r.aliased && r.seqP<0.05) sug=r.name; }); if(!sug){ const first=out.find(r=>!r.aliased); sug=first?first.name:'Linear'; }
    return {rows:out,suggested:sug}; }

  // coded -> actual polynomial: x_i = (X_i - m_i)/h_i
  function toActual(keep,beta,m,hw){ const k=m.length, P=new Map(), key=a=>a.join(',');
    keep.forEach((e,j)=>{ let poly=new Map([[key(Array(k).fill(0)),beta[j]]]);
      e.forEach((pw,i)=>{ for(let r=0;r<pw;r++){ const np=new Map(); poly.forEach((c,kk)=>{ const ex=kk.split(',').map(Number);
        const e1=ex.slice(); e1[i]++; np.set(key(e1),(np.get(key(e1))||0)+c/hw[i]); np.set(kk,(np.get(kk)||0)-c*m[i]/hw[i]); }); poly=np; } });
      poly.forEach((c,kk)=>P.set(kk,(P.get(kk)||0)+c)); });
    return [...P].map(([kk,c])=>({e:kk.split(',').map(Number),c})).sort((a,b)=>tdeg(a.e)-tdeg(b.e)||(a.e.join()<b.e.join()?1:-1)); }

  // desirability
  function dOne(y,g){ const {goal,lo,hi,target,w=1}=g; if(goal==='none') return 1;
    if(goal==='max') return y<=lo?0:y>=hi?1:((y-lo)/(hi-lo))**w;
    if(goal==='min') return y>=hi?0:y<=lo?1:((hi-y)/(hi-lo))**w;
    if(goal==='range') return (y>=lo&&y<=hi)?1:0;
    if(goal==='target'){ if(y<lo||y>hi) return 0; return y<=target?((y-lo)/(target-lo))**w:((hi-y)/(hi-target))**w; } return 1; }
  function optimize(models,goals,k,bound=1,starts=12){ // models: [{predict}] ; goals aligned
    const D=x=>{ let s=0,wt=0; for(let i=0;i<models.length;i++){ const g=goals[i]; if(g.goal==='none')continue; const d=dOne(models[i].predict(x),g); if(d<=0) return 0; s+=g.imp*Math.log(d); wt+=g.imp; } return wt?Math.exp(s/wt):0; };
    let pts=[]; for(let i=0;i<4000;i++){ const x=[...Array(k)].map(()=>(Math.random()*2-1)*bound); pts.push({x,D:D(x)}); }
    pts.sort((a,b)=>b.D-a.D); const best=[];
    for(const s of pts.slice(0,starts)){ let x=s.x.slice(), d=s.D, st=0.25*bound;
      while(st>1e-4){ let imp=false; for(let i=0;i<k;i++) for(const dir of [1,-1]){ const z=x.slice(); z[i]=Math.max(-bound,Math.min(bound,z[i]+dir*st)); const dz=D(z); if(dz>d){d=dz;x=z;imp=true;} } if(!imp) st/=2; }
      if(!best.some(b=>b.x.every((v,i)=>Math.abs(v-x[i])<0.02))) best.push({x,D:d}); }
    return {best:best.sort((a,b)=>b.D-a.D).slice(0,8),D}; }

  return {fP,tP,tInv,normInv,design,terms,tname,tdeg,evalT,fit,reduce,fitSummary,toActual,dOne,optimize,L};
})();
if(typeof module!=='undefined') module.exports=RSM;
