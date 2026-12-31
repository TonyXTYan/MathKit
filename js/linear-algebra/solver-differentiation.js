// Fixed-output differentiation of a bounded nonsingular linear solve.
// Genuine parent LU solves; conservative practical resolution diagnostics.
import {solvePivotedLU} from './pivoted-factorizations.js';
const EPS=Number.EPSILON,SPLIT=134217729;
function input(x){if(typeof x!=='number'||!Number.isFinite(x)||Math.abs(x)>1e50||(x!==0&&Math.abs(x)<1e-50))throw new RangeError('bounded binary64 input');return x;}
function vector(v,n){if(!Array.isArray(v)||v.length!==n)throw new RangeError('matching vector');return Array.from(v,input);}
function matrix(a,n){if(!Array.isArray(a)||a.length!==n)throw new RangeError('square matching matrix');return Array.from(a,r=>vector(r,n));}
function checked(x){if(!Number.isFinite(x)||Math.abs(x)>1e200||(x!==0&&Math.abs(x)<1e-200))throw new RangeError('unresolved numerical intermediate');return x;}
function output(x){if(!Number.isFinite(x)||Math.abs(x)>1e100||(x!==0&&Math.abs(x)<1e-100))throw new RangeError('unresolved numerical output');return x;}
const maxabs=v=>Math.max(0,...v.map(Math.abs)),normInf=A=>Math.max(...A.map(r=>r.reduce((a,x)=>a+Math.abs(x),0)));
const transpose=A=>A[0].map((_,i)=>A.map(r=>r[i]));
function twoProduct(a,b){if(a===0||b===0)return [0,0];const p=checked(a*b);if(p===0)throw new RangeError('underflow product');
 const ac=SPLIT*a,bc=SPLIT*b,ah=ac-(ac-a),al=a-ah,bh=bc-(bc-b),bl=b-bh;
 return [p,((ah*bh-p)+ah*bl+al*bh)+al*bl];
}
function grow(e,x){let q=x;const out=[];for(const y of e){const s=checked(q+y),b=s-q,t=(q-(s-b))+(y-b);if(t!==0)out.push(t);q=s;}if(q!==0||out.length===0)out.push(q);return out;}
function terms(pairs){let e=[],mass=0;for(const [a,b] of pairs){const [p,t]=twoProduct(a,b);mass=checked(mass+Math.abs(p));if(t!==0)e=grow(e,t);if(p!==0)e=grow(e,p);}
 return {value:checked(e.reduce((a,b)=>a+b,0)),mass};}
function residual(A,x,b){return A.map((r,i)=>terms([[b[i],1],...r.map((v,j)=>[-v,x[j]])]));}
function estimate(A){
 const n=A.length,scale=maxabs(A.flat());if(scale===0)throw new RangeError('zero matrix');
 const S=A.map(r=>r.map(v=>v/scale));const columns=[];
 for(let j=0;j<n;j++)columns.push(solvePivotedLU(S,Array.from({length:n},(_,i)=>i===j?1:0)).coefficients.map(output));
 const B=transpose(columns),ST=transpose(S),BT=transpose(B);
 const defect=(X,Y)=>normInf(X.map((r,i)=>transpose(Y).map((c,j)=>terms([[i===j?1:0,1],...r.map((v,k)=>[-v,c[k]])]).value)));
 const e=defect(S,B),et=defect(ST,BT),condition=Math.max(normInf(S)*normInf(B),normInf(ST)*normInf(BT));
 if(!Number.isFinite(condition)||condition>1e6||e>1e-7||et>1e-7)throw new RangeError('unresolved matrix conditioning');
 return {conditionIndicator:condition,inverseResidual:e,transposeInverseResidual:et,inverseNorm:normInf(B)/scale,transposeInverseNorm:normInf(BT)/scale};
}
function checkedSolve(A,b,condition,invNorm,invResidual,rhsError=0){
 const n=A.length,r=solvePivotedLU(A,b),x=r.coefficients.map(output),res=residual(A,x,b),rn=maxabs(res.map(t=>t.value)),mass=maxabs(res.map(t=>t.mass));
 const error=checked(invNorm/(1-invResidual)*(rn+8*n*EPS*mass+rhsError)+64*n*EPS*condition*maxabs(x));
 if(error>0&&error>1e-4*maxabs(x))throw new RangeError('unresolved solve forward sensitivity');
 return {x,error,relativeResolved:x.map(v=>Math.abs(v)>100*error),backwardError:r.backwardError,growthFactor:r.factor.growthFactor,residualInf:rn,cancellationRisk:r.cancellationRisk};
}
function directionalRhs(dA,x,db,xError){
 const n=x.length,rr=dA.map((r,i)=>terms([[db[i],1],...r.map((v,j)=>[-v,x[j]])]));
 const rhs=rr.map(p=>output(p.value)),error=checked(maxabs(rr.map(p=>8*n*EPS*p.mass))+normInf(dA)*xError);
 if(error>0&&error>1e-5*maxabs(rhs))throw new RangeError('unresolved directional RHS cancellation');
 return {rhs,error,relativeResolved:rr.map(p=>Math.abs(p.value)>100*error)};
}
function objective(g,x,error){
 const z=terms(g.map((v,i)=>[v,x[i]])),ind=checked(g.reduce((s,x)=>s+Math.abs(x),0)*error+8*g.length*EPS*z.mass);
 return {value:output(z.value),absoluteIndicator:ind,relativeResolved:Math.abs(z.value)>100*ind};
}
function outerGradient(l,x,le,xe){
 const v=l.map(a=>x.map(b=>output(-twoProduct(a,b)[0]))),
   e=l.map(a=>x.map(b=>checked(Math.abs(a)*xe+Math.abs(b)*le+le*xe+2*EPS*Math.abs(a*b))));
 return {value:v,absoluteIndicators:e,relativeResolved:v.map((r,i)=>r.map((x,j)=>Math.abs(x)>100*e[i][j]))};
}
export function differentiateLinearSolve(A,b,g,dA,db){
 if(!Array.isArray(A)||A.length<1||A.length>16)throw new RangeError('dimension 1–16');
 const n=A.length;A=matrix(A,n);b=vector(b,n);g=vector(g,n);dA=matrix(dA,n);db=vector(db,n);
 const AT=transpose(A),dAT=transpose(dA),cond=estimate(A),ce=cond.conditionIndicator;
 const x=checkedSolve(A,b,ce,cond.inverseNorm,cond.inverseResidual),l=checkedSolve(AT,g,ce,cond.transposeInverseNorm,cond.transposeInverseResidual);
 const rhs=directionalRhs(dA,x.x,db,x.error),dx=checkedSolve(A,rhs.rhs,ce,cond.inverseNorm,cond.inverseResidual,rhs.error);
 const lr=directionalRhs(dAT,l.x,Array(n).fill(0),l.error),dl=checkedSolve(AT,lr.rhs,ce,cond.transposeInverseNorm,cond.transposeInverseResidual,lr.error);
 const ga=outerGradient(l.x,x.x,l.error,x.error);
 const hv=dA.map((r,i)=>r.map((_,j)=>terms([[-dl.x[i],x.x[j]],[-l.x[i],dx.x[j]]])));
 const hvv=hv.map(r=>r.map(z=>output(z.value)));
 const hve=hv.map((r,i)=>r.map((z,j)=>checked(Math.abs(dl.x[i])*x.error+Math.abs(x.x[j])*dl.error+dl.error*x.error+Math.abs(l.x[i])*dx.error+Math.abs(dx.x[j])*l.error+l.error*dx.error+8*n*EPS*z.mass)));
 const ov=objective(g,x.x,x.error),od=objective(g,dx.x,dx.error),dual=objective(l.x,rhs.rhs,0);
 const dualIndicator=checked(dual.absoluteIndicator+maxabs(rhs.rhs)*n*l.error+maxabs(l.x)*n*rhs.error+od.absoluteIndicator);
 return {dimension:n,condition:cond,primal:x,adjoint:l,tangent:dx,adjointTangent:dl,tangentRhs:rhs,adjointTangentRhs:lr,objective:ov,directionalObjective:od,dualDirectionalObjective:dual.value,dualResidual:checked(od.value-dual.value),dualAbsoluteIndicator:dualIndicator,
 gradientB:l.x,gradientBAbsoluteIndicator:l.error,gradientBRelativeResolved:l.x.map(v=>Math.abs(v)>100*l.error),gradientA:ga.value,gradientAAbsoluteIndicators:ga.absoluteIndicators,gradientARelativeResolved:ga.relativeResolved,
 hessianVectorB:dl.x,hessianVectorBAbsoluteIndicator:dl.error,hessianVectorBRelativeResolved:dl.x.map(v=>Math.abs(v)>100*dl.error),hessianVectorA:hvv,hessianVectorAAbsoluteIndicators:hve,hessianVectorARelativeResolved:hvv.map((r,i)=>r.map((v,j)=>Math.abs(v)>100*hve[i][j]))};
}
