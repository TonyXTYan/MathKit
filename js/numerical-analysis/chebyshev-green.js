// Chebyshev–Lobatto collocation on [-1,1], using the existing pivoted LU.
import {solvePivotedLU} from '../linear-algebra/pivoted-factorizations.js';
const EPS=Number.EPSILON;
function integer(x,a,b){if(!Number.isInteger(x)||x<a||x>b)throw new RangeError('integer domain');return x;}
function real(x,a,b){if(!Number.isFinite(x)||x<a||x>b)throw new RangeError('real domain');return x;}
function amplitude(x){x=real(x,-1e100,1e100);if(x!==0&&Math.abs(x)<1e-100)throw new RangeError('nonzero amplitude under resolution');return x;}
function parameter(k){k=real(k,0,64);if(k!==0&&k<2**-200)throw new RangeError('kappa under resolution');return k;}
function values(a,n){if(!Array.isArray(a)||a.length!==n)throw new RangeError('value shape');return Array.from(a,amplitude);}
function two(a,b){const t=a+b,v=t-a;return [t,(a-(t-v))+(b-v)];}
function prod(a,b){const p=a*b;if(!Number.isFinite(p))throw new RangeError('arithmetic range');if(a===0||b===0)return [0,0];const split=x=>{const c=134217729*x,h=c-(c-x);return [h,x-h];};const[ah,al]=split(a),[bh,bl]=split(b);return [p,al*bl-(((p-ah*bh)-al*bh)-ah*bl)];}
function sum(a){let e=[];for(const x of a){if(!Number.isFinite(x))throw new RangeError('arithmetic range');let q=x,out=[];for(const v of e){const [t,l]=two(q,v);if(l!==0)out.push(l);q=t;}if(q!==0)out.push(q);e=out;}return e.reduce((s,x)=>s+x,0);}
function dot(a,b,offset=0,sign=1){const t=[offset];for(let j=0;j<a.length;j++)t.push(...prod(a[j],sign*b[j]));return sum(t);}
function norm(a){return Math.max(...a.map(Math.abs));}
function matrixNorm(A){return Math.max(...A.map(r=>sum(r.map(Math.abs))));}
function node(i,N){if(i===0)return -1;if(i===N)return 1;if(2*i===N)return 0;if(3*i===N)return -.5;if(3*i===2*N)return .5;return i<N/2?-Math.sin(Math.PI*(N-2*i)/(2*N)):Math.sin(Math.PI*(2*i-N)/(2*N));}
function difference(i,j,N){return 2*Math.sin(Math.PI*Math.min(i+j,2*N-i-j)/(2*N))*Math.sin(Math.PI*(i-j)/(2*N));}
function weight(i,N){return (i%2===0?1:-1)*(i===0||i===N?.5:1);}
function grid(N){N=integer(N,2,64);const nodes=Array.from({length:N+1},(_,i)=>node(i,N)),D=nodes.map((_,i)=>nodes.map((__,j)=>i===j?0:weight(j,N)/(weight(i,N)*difference(i,j,N))));for(let i=0;i<=N;i++)D[i][i]=-sum(D[i]);
 const D2=nodes.map((_,i)=>nodes.map((__,j)=>i===j?0:2*D[i][j]*(D[i][i]-1/difference(i,j,N))));for(let i=0;i<=N;i++)D2[i][i]=-sum(D2[i]);return {nodes,D,D2};}
export function chebyshevLobatto(N){return grid(N);}
function derivative(A,v){return A.map((r,i)=>{let terms=[];for(let j=0;j<v.length;j++)if(i!==j){for(const q of two(v[j],-v[i]))terms.push(...prod(r[j],q));}return sum(terms);});}
export function chebyshevDifferentiate(samples,order=1){if(!Array.isArray(samples))throw new RangeError('value shape');let N=integer(samples.length-1,2,64),v=values(samples,N+1),g=grid(N);order=integer(order,1,2);return {nodes:g.nodes,derivative:derivative(order===1?g.D:g.D2,v)};}
function failure(reason){return {resolved:false,reason};}
function scaledSolve(f,b){const n=b.length,y=[];for(let i=0;i<n;i++)y.push(dot(f.L[i].slice(0,i),y,b[f.permutation[i]],-1));const x=Array(n).fill(0);for(let i=n-1;i>=0;i--)x[i]=dot(f.U[i].slice(i+1),x.slice(i+1),y[i],-1)/f.U[i][i];return x;}
function condition(A,f){const n=A.length,cols=Array.from({length:n},(_,j)=>scaledSolve(f,Array.from({length:n},(_,i)=>+(i===j))));return matrixNorm(A.map(r=>r.map(x=>x/f.scale)))*matrixNorm(Array.from({length:n},(_,i)=>cols.map(c=>c[i])));}
function affine(nodes,left,right){const delta=two(right,-left),mid=two(left,right),mass=norm(delta),lift=[];let error=0;for(let i=0;i<nodes.length;i++){const x=nodes[i],terms=[...mid.flatMap(v=>prod(.5,v)),...delta.flatMap(v=>prod(.5*x,v))],g=x===-1?left:x===1?right:sum(terms);lift.push(g);if(mass>0)error=Math.max(error,Math.abs(sum([g,...terms.map(v=>-v)]))/mass);}return {lift,visibility:error};}
function kProduct(k,x){return prod(k,k).flatMap(v=>prod(v,x));}
export function chebyshevDirichletBvp(forcing,left,right,kappa=0){if(!Array.isArray(forcing))throw new RangeError('value shape');const N=integer(forcing.length-1,2,64),f=values(forcing,N+1);left=amplitude(left);right=amplitude(right);kappa=parameter(kappa);
 const {nodes,D2}=grid(N),n=N-1,ksq=prod(kappa,kappa),scale=Math.max(norm(f),Math.abs(left),Math.abs(right))||1,g=affine(nodes,left,right);
 if(g.visibility>1e-6)return failure('boundary lift reconstruction unresolved');const A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>sum([-D2[i+1][j+1],...(i===j?ksq:[])]))),rhs=Array.from({length:n},(_,i)=>sum([f[i+1],...kProduct(kappa,g.lift[i+1]).map(x=>-x)])/scale);
 let solved;try{solved=solvePivotedLU(A,rhs);}catch(e){if(e instanceof RangeError)return failure('pivoted LU: '+e.message);throw e;}
 const cond=condition(A,solved.factor),conditionIndicator=64*n*EPS*cond;if(!(conditionIndicator<=1e-3))return failure('conditioning unresolved');
 const correction=[0,...solved.coefficients.map(x=>x*scale),0],u=g.lift.map((v,i)=>sum([v,correction[i]]));u[0]=left;u[N]=right;
 let visibility=0;const cn=norm(correction);if(cn>0)visibility=Math.max(...u.map((v,i)=>Math.abs(sum([v,-g.lift[i],-correction[i]]))/cn));if(visibility>1e-6)return failure('solution reconstruction unresolved');
 const second=derivative(D2,u),residual=Array.from({length:n},(_,i)=>sum([f[i+1],second[i+1],...kProduct(kappa,u[i+1]).map(x=>-x)])),residualInfinity=norm(residual),
  backwardScale=matrixNorm(D2)*norm(u)+kappa*kappa*norm(u)+norm(f.slice(1,-1)),comparisonScale=Math.max(norm(f.slice(1,-1)),(1+kappa*kappa)*norm(u));
 const backwardResidual=backwardScale===0?0:residualInfinity/backwardScale,equationResidual=comparisonScale===0?0:residualInfinity/comparisonScale;
 if(!(backwardResidual<=64*(N+1)*EPS&&equationResidual<=1e-7))return failure('collocation residual unresolved');
 const boundaryLayerNodes=kappa===0?null:nodes.slice(1,-1).filter(x=>1+x<=1/kappa).length,boundaryLayerWarning=kappa>1&&boundaryLayerNodes<4;
 return {resolved:true,nodes,values:u,boundaryLayerNodes,boundaryLayerWarning,affineLift:g.lift,correction,residual,residualInfinity,backwardResidual,equationResidual,conditionEstimate:cond,conditionIndicator,boundaryLiftVisibility:g.visibility,correctionVisibility:visibility,parentBackwardError:solved.backwardError,parentFactorResidual:solved.factor.factorResidual,parentGrowthFactor:solved.factor.growthFactor};
}
function boundary(x){return real(x,-1,1);}
export function dirichletGreen(x,s,kappa=0){x=boundary(x);s=boundary(s);kappa=parameter(kappa);const a=Math.min(x,s)+1,b=1-Math.max(x,s);if(a===0||b===0)return 0;if(kappa===0)return .5*a*b;return .5*Math.exp(-kappa*Math.abs(x-s))*(-Math.expm1(-2*kappa*a))*(-Math.expm1(-2*kappa*b))/(kappa*(-Math.expm1(-4*kappa)));}
function sinhRatio(a,k){if(a===0)return 0;if(a===2)return 1;return Math.exp(k*(a-2))*(-Math.expm1(-2*k*a))/(-Math.expm1(-4*k));}
function sinhc(x){const a=Math.abs(x);if(a<1e-4){const q=a*a;return 1+q/6+q*q/120;}return Math.sinh(a)/a;}
export function dirichletHomogeneousLift(x,left,right,kappa=0){x=boundary(x);left=amplitude(left);right=amplitude(right);kappa=parameter(kappa);if(x===-1)return left;if(x===1)return right;const evenRatio=kappa===0?1:Math.cosh(kappa*x)/Math.cosh(kappa),oddFactor=kappa===0?1:sinhc(kappa*x)/sinhc(kappa),even=two(left,right).flatMap(v=>prod(.5*evenRatio,v)),odd=two(right,-left).flatMap(v=>prod(v,x).flatMap(w=>prod(.5*oddFactor,w))),e=sum(even),o=sum(odd);let v=sum([...even,...odd]),mass=Math.abs(e)+Math.abs(o);if(kappa!==0){const a=prod(left,sinhRatio(1-x,kappa)),b=prod(right,sinhRatio(1+x,kappa)),m=Math.abs(sum(a))+Math.abs(sum(b));if(m<mass){v=sum([...a,...b]);mass=m;}if(mass>0&&Math.abs(v)<=64000*(1+kappa)*EPS*mass)throw new RangeError('homogeneous lift cancellation unresolved');}return v;}
export function greenDerivativeJump(source,kappa=0){source=boundary(source);if(source===-1||source===1)throw new RangeError('source must be interior');kappa=parameter(kappa);const a=source+1,b=1-source;if(kappa===0)return {leftDerivative:b/2,rightDerivative:-a/2,jump:-1};const d=-Math.expm1(-4*kappa),l=.5*(1+Math.exp(-2*kappa*a))*(-Math.expm1(-2*kappa*b))/d,r=-.5*(-Math.expm1(-2*kappa*a))*(1+Math.exp(-2*kappa*b))/d;return {leftDerivative:l,rightDerivative:r,jump:r-l};}
