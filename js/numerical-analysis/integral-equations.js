// Bounded second-kind integral equations: composite trapezoid Nyström,
// and causal lower-triangular endpoint-implicit trapezoid. Explicit #142 LU.
import {solvePivotedLU} from '../linear-algebra/pivoted-factorizations.js';
const EPS=Number.EPSILON;
function real(x,a,b){if(!Number.isFinite(x)||x<a||x>b)throw new RangeError('numeric domain');return x;}
function amp(x,lim){x=real(x,-lim,lim);if(x!==0&&Math.abs(x)<1e-100)throw new RangeError('nonzero amplitude under resolution');return x;}
function two(a,b){const s=a+b,v=s-a;return [s,(a-(s-v))+(b-v)];}
function prod(a,b){const p=a*b;if(!Number.isFinite(p))throw new RangeError('arithmetic range');if(a===0||b===0)return [0,0];const split=x=>{const c=134217729*x,h=c-(c-x);return [h,x-h];};const[ah,al]=split(a),[bh,bl]=split(b);return [p,al*bl-(((p-ah*bh)-al*bh)-ah*bl)];}
function sum(a){let e=[];for(const x of a){if(!Number.isFinite(x))throw new RangeError('arithmetic range');let q=x,out=[];for(const v of e){const[s,l]=two(q,v);if(l!==0)out.push(l);q=s;}if(q!==0)out.push(q);e=out;}return e.reduce((s,x)=>s+x,0);}
function norm(a){return Math.max(0,...a.map(Math.abs));}
function rowNorm(A){return Math.max(...A.map(r=>sum(r.map(Math.abs))));}
function read(kernel,forcing,T,lambda,causal){
 T=real(T,.0625,16);lambda=amp(lambda,64);if(!Array.isArray(forcing)||!Array.isArray(kernel)||forcing.length!==kernel.length)throw new RangeError('matrix/source shape');
 const N=forcing.length-1;if(N<2||N>(causal?256:64))throw new RangeError('grid size');
 const f=Array.from(forcing,v=>amp(v,1e100)),K=Array.from(kernel,(r,i)=>{if(!Array.isArray(r)||r.length!==(causal?i+1:N+1))throw new RangeError('kernel row shape');return Array.from(r,v=>amp(v,64));}),den=2*N,h=T/N,base=prod(lambda,T);
 const numerators=K.map((r,i)=>r.map((v,j)=>causal&&i===0?[0]:base.flatMap(w=>prod(w,v).flatMap(t=>prod(t,(j===0||j===(causal?i:N))?1:2)))));
 const B=numerators.map(r=>r.map(t=>sum(t)/den)),A=numerators.map((r,i)=>r.map((t,j)=>sum([i===j?den:0,...t.map(v=>-v)])/den));
 const nodes=Array.from({length:N+1},(_,i)=>i===N?T:(i*T)/N);
 return {N,T,lambda,f,K,den,h,numerators,B,A,nodes,causal};
}
function terms(g,i,u,end){let t=[];for(let j=0;j<end;j++)for(const a of g.numerators[i][j])t.push(...prod(a,u[j]));return t;}
function qInfo(g){
 const rows=g.numerators.map(r=>r.flatMap(t=>{const sign=sum(t)<0?-1:1;return t.map(v=>sign*v);}));
 return {q:Math.max(...rows.map(t=>sum(t)/g.den)),weak:rows.every(t=>sum([...t,-g.den*2**-32])<=0),
 contraction:rows.every(t=>sum([...t,-g.den,...prod(g.den,64*g.f.length*EPS)])<0)};
}
function rhsWithPrefix(g,i,u,end){
 const t=terms(g,i,u,end),c=sum(t)/g.den,f=g.f[i],v=sum([f,c]);
 return Math.abs(v)<=1e-6*(Math.abs(f)+Math.abs(c))?sum([...prod(g.den,f),...t])/g.den:v;
}
function failure(reason){return {resolved:false,reason};}
function factorSolve(f,b){const n=b.length,y=[];for(let i=0;i<n;i++)y.push(sum([b[f.permutation[i]],...f.L[i].slice(0,i).flatMap((v,j)=>prod(-v,y[j]))]));let x=Array(n).fill(0);for(let i=n-1;i>=0;i--)x[i]=sum([y[i],...f.U[i].slice(i+1).flatMap((v,j)=>prod(-v,x[i+1+j]))])/f.U[i][i];return x;}
function condition(A,f){const n=A.length,cols=Array.from({length:n},(_,j)=>factorSolve(f,Array.from({length:n},(_,i)=>+(i===j))));return rowNorm(A.map(r=>r.map(v=>v/f.scale)))*rowNorm(A.map((_,i)=>cols.map(c=>c[i])));}
function diagnostics(g,u,conditionMetric,metricKind,parentBackwardError,weakIterations=0){
 if(!u.every(x=>Number.isFinite(x)&&Math.abs(x)<=1e110))return failure('solution range unresolved');
 const indicator=64*u.length*EPS*conditionMetric;if(!(indicator<=1e-3))return failure('conditioning unresolved');
 const correction=[],residual=[];
 for(let i=0;i<u.length;i++){
  const t=terms(g,i,u,g.numerators[i].length);correction.push(sum(t)/g.den);
  residual.push(sum([...prod(g.den,u[i]),...prod(-g.den,g.f[i]),...t.map(v=>-v)])/g.den);
 }
 const ri=norm(residual),qi=qInfo(g),q=qi.q,scale=rowNorm(g.A)*norm(u)+norm(g.f),back=scale===0?0:ri/scale,cs=Math.max(norm(u),norm(g.f),norm(correction)),relative=cs===0?0:ri/cs;
 if(!(back<=64*u.length*EPS&&relative<=1e-7))return failure('discrete quadrature residual unresolved');
 const cn=norm(correction),vis=cn===0?0:norm(u.map((v,i)=>sum([v,-g.f[i],-correction[i]])))/cn;
 const contraction=qi.contraction,contractiveErrorIndicator=contraction?ri/(1-q):null,absoluteErrorIndicator=ri*conditionMetric/rowNorm(g.A);
 const pointwiseUnresolvedCount=absoluteErrorIndicator===0?0:u.filter(v=>Math.abs(v)<=1e6*absoluteErrorIndicator).length;
 return {resolved:true,nodes:g.nodes,step:g.h,values:u,correction,residual,residualInfinity:ri,backwardResidual:back,relativeResidual:relative,correctionVisibility:vis,correctionVisible:vis<=1e-6,contractionQ:q,contractiveErrorIndicator,conditionMetric,conditionMetricKind:metricKind,conditionIndicator:indicator,absoluteErrorIndicator,pointwiseUnresolvedCount,parentBackwardError,weakIterations,matrix:g.A,weightedKernel:g.B};
}
export function fredholmTrapezoid(kernel,forcing,T=1,lambda=1){
 const g=read(kernel,forcing,T,lambda,false),s=norm(g.f)||1;let z;
 if(g.numerators.every(r=>r.every(t=>t.every(v=>v===0))))return diagnostics(g,g.f,1,'exact-identity',null);
 const qi=qInfo(g),q=qi.q;if(qi.weak){let u=g.f;for(let k=0;k<3;k++)u=g.f.map((_,i)=>rhsWithPrefix(g,i,u,g.N+1));return diagnostics(g,u,(1+q)/(1-q),'weak-contraction-infinity-bound-indicator',null,3);}
 try{z=solvePivotedLU(g.A,g.f.map(v=>v/s));}catch(e){if(e instanceof RangeError)return failure('pivoted LU unresolved: '+e.message);throw e;}
 const metric=condition(g.A,z.factor),u=z.coefficients.map(v=>v*s);
 return diagnostics(g,u,metric,'estimated-infinity-condition',z.backwardError);
}
export function volterraTrapezoid(kernel,forcing,T=1,lambda=1){
 const g=read(kernel,forcing,T,lambda,true),u=[],inverseBound=[];let maxBound=0;
 for(let i=0;i<=g.N;i++){
  const piv=g.A[i][i],mass=1+Math.abs(g.B[i][i]);if(!(Math.abs(piv)>64*EPS*mass))return failure('triangular diagonal unresolved');
  const noRowCoupling=g.numerators[i].every(t=>t.every(v=>v===0)),rhs=noRowCoupling?g.f[i]:rhsWithPrefix(g,i,u,i),val=noRowCoupling?g.f[i]:rhs/piv;
  if(!Number.isFinite(val)||Math.abs(val)>1e110)return failure('solution range unresolved');u.push(val);
  const rowBound=sum([1,...g.B[i].slice(0,i).flatMap((v,j)=>prod(Math.abs(v),inverseBound[j]))])/Math.abs(piv);
  if(!Number.isFinite(rowBound)||rowBound>1e13)return failure('inverse bound unresolved');inverseBound.push(rowBound);maxBound=Math.max(maxBound,rowBound);
 }
 return diagnostics(g,u,rowNorm(g.A)*maxBound,'triangular-infinity-condition-indicator',null);
}
