// Bounded binary64 dense factorisations. A is globally scaled before arithmetic.
const EPS=Number.EPSILON,MIN=2**-1022;
function checked(x){if(!Number.isFinite(x)||(x!==0&&Math.abs(x)<MIN))throw new RangeError('unresolved arithmetic');return x+0;}
function prod(a,b){const v=checked(a*b);if(a!==0&&b!==0&&v===0)throw new RangeError('underflow product');return v;}
function div(a,b){const v=checked(a/b);if(a!==0&&v===0)throw new RangeError('underflow division');return v;}
function input(x){return Number.isFinite(x)&&Math.abs(x)<=1e100&&(x===0||Math.abs(x)>=1e-200);}
const asArray=x=>Array.isArray(x)||x instanceof Float64Array;
function norm(a){let n=0;for(const x of a)n=Math.hypot(n,x);return checked(n);}
function dot(a,b){
  let s=0,c=0;
  for(let i=0;i<a.length;i++){const v=prod(a[i],b[i]),t=checked(s+v);c=checked(c+(Math.abs(s)>=Math.abs(v)?(s-t)+v:(v-t)+s));s=t;}
  return checked(s+c);
}
const dotMass=(a,b)=>a.reduce((s,x,i)=>checked(s+Math.abs(prod(x,b[i]))),0);
const nearCancel=(value,mass,n)=>mass>0&&Math.abs(value)<=8*Math.max(1,n)*EPS*mass;
const mat=(m,n,f)=>Array.from({length:m},(_,i)=>Array.from({length:n},(_,j)=>f(i,j)+0));
const col=(A,j,start=0)=>A.slice(start).map(r=>r[j]);
function scaleArray(a){
  let scale=0;for(const x of a){if(!input(x))throw new RangeError('bad finite bounded input');scale=Math.max(scale,Math.abs(x));}
  if(scale===0)scale=1;
  const scaled=Array.from(a,x=>{const z=div(x,scale);if(z!==0&&Math.abs(z)<1e-100)throw new RangeError('unresolved input dynamic range');return z;});
  return {scaled,scale};
}
function prepare(A,tol){
  if(!Array.isArray(A)||A.length<1||A.length>128||!asArray(A[0])||A[0].length<1||A[0].length>128)throw new RangeError('bad matrix shape');
  const m=A.length,n=A[0].length;
  if(!Array.from(A).every(r=>asArray(r)&&r.length===n))throw new RangeError('bad matrix shape');
  const raw=Array.from(A,r=>Array.from(r)).flat(),{scaled,scale}=scaleArray(raw);
  const rankTol=tol===undefined?Math.max(m,n)*EPS:tol;
  if(!Number.isFinite(rankTol)||rankTol<EPS||rankTol>0.5)throw new RangeError('bad rank tolerance');
  const normScaled=norm(scaled),threshold=prod(rankTol,normScaled);
  return {S:mat(m,n,(i,j)=>scaled[i*n+j]),m,n,scale,rankTol,normScaled,threshold};
}
function rankInfo(diag,threshold){
  let rank=0,ambiguous=false,stopped=false;
  for(const d0 of diag){const d=Math.abs(d0);if(threshold>0&&d>=threshold/2&&d<=2*threshold)ambiguous=true;
    if(d>threshold){if(stopped)ambiguous=true;else rank++;}else stopped=true;
  }
  return {rank,ambiguous};
}
function factorResidual(S,L,U,perm,column){
  const m=S.length,n=S[0].length,den=norm(S.flat());
  const r=mat(m,n,(i,j)=>checked((column?S[i][perm[j]]:S[perm[i]][j])-dot(L[i],col(U,j))));
  return den===0?0:div(norm(r.flat()),den);
}
export function pivotedLU(A,tol){
  const {S,m,n,scale,rankTol,normScaled,threshold}=prepare(A,tol);
  if(m!==n)throw new RangeError('LU requires square matrix');
  const U=S.map(r=>r.slice()),L=mat(n,n,(i,j)=>i===j?1:0),permutation=Array.from({length:n},(_,i)=>i),pivots=[];let parity=1;const maxInitial=Math.max(...S.flat().map(Math.abs));let maxGrowth=maxInitial;
  for(let k=0;k<n;k++){
    let p=k;for(let i=k+1;i<n;i++)if(Math.abs(U[i][k])>Math.abs(U[p][k]))p=i;
    pivots.push(p);
    if(p!==k){[U[p],U[k]]=[U[k],U[p]];[permutation[p],permutation[k]]=[permutation[k],permutation[p]];for(let j=0;j<k;j++)[L[p][j],L[k][j]]=[L[k][j],L[p][j]];parity=-parity;}
    if(U[k][k]===0)continue;
    for(let i=k+1;i<n;i++){const f=div(U[i][k],U[k][k]);L[i][k]=f;U[i][k]=0;for(let j=k+1;j<n;j++){U[i][j]=checked(U[i][j]-prod(f,U[k][j]));maxGrowth=Math.max(maxGrowth,Math.abs(U[i][j]));}}
  }
  const diagonal=U.map((r,i)=>r[i]),{ambiguous}=rankInfo(diagonal,threshold),fullRank=diagonal.every(d=>Math.abs(d)>threshold)&&!ambiguous;
  return {L,U,permutation,pivots,parity,scale,rankTol,normScaled,threshold,diagonal,ambiguous,fullRank,growthFactor:maxInitial===0?0:div(maxGrowth,maxInitial),solveBackwardTolerance:64*n*EPS,factorResidual:factorResidual(S,L,U,permutation,false)};
}
export function pivotedQR(A,tol){
  const {S,m,n,scale,rankTol,normScaled,threshold}=prepare(A,tol);
  const kmax=Math.min(m,n),W=S.map(r=>r.slice()),permutation=Array.from({length:n},(_,i)=>i),pivots=[],reflectors=[];
  for(let k=0;k<kmax;k++){
    let p=k,best=norm(col(W,k,k));for(let j=k+1;j<n;j++){const v=norm(col(W,j,k));if(v>best){best=v;p=j;}}
    pivots.push(p);if(p!==k){for(let i=0;i<m;i++)[W[i][p],W[i][k]]=[W[i][k],W[i][p]];[permutation[p],permutation[k]]=[permutation[k],permutation[p]];}
    if(best===0){reflectors.push([]);continue;}
    const x=col(W,k,k),sign=x[0]>=0?1:-1,v=x.map(z=>div(z,best));v[0]=checked(v[0]+sign);const vn=norm(v),u=v.map(z=>div(z,vn));reflectors.push(u);
    for(let j=k+1;j<n;j++){const t=prod(2,dot(u,col(W,j,k)));for(let i=k;i<m;i++)W[i][j]=checked(W[i][j]-prod(t,u[i-k]));}
    W[k][k]=checked(-sign*best);for(let i=k+1;i<m;i++)W[i][k]=0;
  }
  const Q=mat(m,kmax,(i,j)=>i===j?1:0);
  for(let k=kmax-1;k>=0;k--){const u=reflectors[k];if(!u.length)continue;for(let j=0;j<kmax;j++){const t=prod(2,dot(u,col(Q,j,k)));for(let i=k;i<m;i++)Q[i][j]=checked(Q[i][j]-prod(t,u[i-k]));}}
  const R=W.slice(0,kmax),diagonal=R.map((r,i)=>r[i]),{rank,ambiguous}=rankInfo(diagonal,threshold);
  const gram=mat(kmax,kmax,(i,j)=>checked(dot(col(Q,i),col(Q,j))-(i===j?1:0)));
  return {Q,R,permutation,pivots,reflectors,scale,rankTol,normScaled,threshold,diagonal,rank,ambiguous,
    factorResidual:factorResidual(S,Q,R,permutation,true),orthogonalityResidual:norm(gram.flat())};
}
function rhs(b,m){if(!asArray(b)||b.length!==m)throw new RangeError('bad right-hand side');return scaleArray(Array.from(b));}
function backSub(U,b,n){const x=Array(n).fill(0);let risk=false;for(let i=n-1;i>=0;i--){const row=U[i].slice(i+1,n),tail=x.slice(i+1,n),v=checked(b[i]-dot(row,tail));risk ||= nearCancel(v,checked(Math.abs(b[i])+dotMass(row,tail)),n);x[i]=div(v,U[i][i]);}return {x,risk};}
function diagnostics(A,bscaled,bscale,ascale,normScaled,xscaled,Q,cancellationRisk){
  const ratio=div(bscale,ascale),coefficients=xscaled.map(z=>prod(z,ratio));
  const actual=coefficients.map(z=>div(z,ratio)),S=A.map(r=>Array.from(r,v=>div(v,ascale)));
  const pred=S.map(r=>dot(r,actual)),r=bscaled.map((v,i)=>checked(v-pred[i])),rn=norm(r),bn=norm(bscaled),xn=norm(actual);
  const den=checked(prod(normScaled,xn)+bn);
  const normalizedResidual=den===0?(rn===0?0:null):div(rn,den);
  return {coefficients,cancellationRisk,projection:pred.map(v=>prod(v,bscale)),residual:r.map(v=>prod(v,bscale)),
    residualNormScaled:rn,relativeResidual:bn===0?(rn===0?0:null):div(rn,bn),normalizedResidual,backwardError:Q?null:normalizedResidual,
    orthogonalityResidual:Q?(bn===0?0:div(norm(Q[0].map((_,i)=>dot(col(Q,i),r))),bn)):null};
}
export function solvePivotedLU(A,b,tol){
  const f=pivotedLU(A,tol);if(!f.fullRank)throw new RangeError('LU rank unresolved');
  const {scaled,scale}=rhs(b,A.length),v=Array(A.length).fill(0);let risk=false;
  for(let i=0;i<v.length;i++){const row=f.L[i].slice(0,i),head=v.slice(0,i),b0=scaled[f.permutation[i]];v[i]=checked(b0-dot(row,head));risk ||= nearCancel(v[i],checked(Math.abs(b0)+dotMass(row,head)),v.length);}
  const back=backSub(f.U,v,v.length),d=diagnostics(A,scaled,scale,f.scale,f.normScaled,back.x,null,risk||back.risk);
  if(d.backwardError===null||d.backwardError>f.solveBackwardTolerance)throw new RangeError("LU solve unresolved backward error");
  return {...d,factor:f};
}
export function leastSquaresQR(A,b,tol){
  const f=pivotedQR(A,tol),m=A.length,n=A[0].length;
  if(m<n||f.rank!==n||f.ambiguous)throw new RangeError('QR requires unambiguous full column rank; use SVD for minimum norm');
  const {scaled,scale}=rhs(b,m),y=f.Q[0].map((_,j)=>dot(col(f.Q,j),scaled)),mass=f.Q[0].map((_,j)=>dotMass(col(f.Q,j),scaled));
  const risk=y.some((v,j)=>nearCancel(v,mass[j],m));
  if(risk&&norm(y)<=8*m*EPS*norm(scaled))throw new RangeError("unresolved projected RHS cancellation");
  const back=backSub(f.R,y,n),x=Array(n).fill(0);
  for(let j=0;j<n;j++)x[f.permutation[j]]=back.x[j];
  return {...diagnostics(A,scaled,scale,f.scale,f.normScaled,x,f.Q,risk||back.risk),factor:f};
}
export const basisProjection=leastSquaresQR;
