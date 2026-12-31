// Exact bounded Hodge star in oriented diagonal orthonormal coframe.
import {grassmannAlgebra} from './grassmann-koszul.js';
function integer(x,a,b){if(!Number.isInteger(x)||x<a||x>b)throw new RangeError("bounded integer");return x||0;}
function unit(x){x=integer(x,-1,1);if(x===0)throw new RangeError("signature/orientation +/-1");return x;}
function pop(x){let n=0;while(x){n+=x&1;x>>=1;}return n;}
function setup(signature,orientation,grade){
 if(!Array.isArray(signature)||signature.length<1||signature.length>4)throw new RangeError("dimension 1..4");
 const sig=Array.from(signature,unit),d=sig.length,n=1<<d,o=unit(orientation),k=integer(grade,0,d),q=sig.filter(v=>v<0).length;
 const basis=[];for(let m=0;m<n;m++){if(pop(m)!==k)continue;const complement=(n-1)^m;let metric=1,inversions=0;
  for(let i=0;i<d;i++)if(m&(1<<i)){metric*=sig[i];for(let j=0;j<i;j++)if(complement&(1<<j))inversions++;}
  basis.push({mask:m,complement,sign:o*metric*(inversions%2?-1:1),metricSign:metric});
 }
 return {sig,d,n,o,k,q,basis,sign:(k*(d-k)+q)%2?-1:1};
}
function coefficients(a,g){
 if(!Array.isArray(a)||a.length!==g.n)throw new RangeError("full blade-mask coefficient vector");
 return Array.from(a,(x,m)=>{const v=integer(x,-16,16);if(v!==0&&pop(m)!==g.k)throw new RangeError("inhomogeneous grade");return v;});
}
function apply(a,g){
 const out=Array(g.n).fill(0);for(const {mask,complement,sign} of g.basis)out[complement]=a[mask]*sign||0;return out;
}
const same=(a,b)=>a.length===b.length&&a.every((v,i)=>v===b[i]);
function inner(a,b,g){return g.basis.reduce((s,{mask,metricSign})=>s+metricSign*a[mask]*b[mask],0);}
export function hodgeStar(signature,orientation,grade,coeff){
 const g=setup(signature,orientation,grade),a=coefficients(coeff,g),dual=setup(g.sig,g.o,g.d-g.k),star=apply(a,g),starSquared=apply(star,dual);
 if(!same(starSquared,a.map(x=>g.sign*x)))throw new Error("Hodge square invariant");
 return {star,starSquared,starSquaredSign:g.sign,grade:g.k,dualGrade:g.d-g.k,negativeDirections:g.q,basis:g.basis,certificateValid:true};
}
export function hodgeMetricPairing(signature,orientation,grade,left,right){
 const g=setup(signature,orientation,grade),a=coefficients(left,g),b=coefficients(right,g),starRight=apply(b,g),metricInner=inner(a,b,g);
 const wedgeProduct=grassmannAlgebra(Array(g.d).fill(0),a,starRight).product;
 const wedgeTop=wedgeProduct[g.n-1],expectedTop=g.o*metricInner||0;
 if(wedgeTop!==expectedTop||wedgeProduct.some((v,i)=>i!==g.n-1&&v!==0))throw new Error("metric wedge-star invariant");
 return {metricInner,wedgeTop,expectedTop,wedgeProduct,starRight,certificateValid:true};
}
export function hodgeFourDecompose(orientation,coeff){
 const g=setup([1,1,1,1],orientation,2),a=coefficients(coeff,g),star=apply(a,g);
 const selfDualNumerator=a.map((x,i)=>x+star[i]),antiSelfDualNumerator=a.map((x,i)=>x-star[i]);
 const selfStar=apply(selfDualNumerator,g),antiStar=apply(antiSelfDualNumerator,g);
 const dotNumerators=inner(selfDualNumerator,antiSelfDualNumerator,g),normSquared=inner(a,a,g),selfNormNumerator=inner(selfDualNumerator,selfDualNumerator,g),antiNormNumerator=inner(antiSelfDualNumerator,antiSelfDualNumerator,g);
 if(!same(selfStar,selfDualNumerator)||!same(antiStar,antiSelfDualNumerator.map(x=>-x))||!same(selfDualNumerator.map((x,i)=>x+antiSelfDualNumerator[i]),a.map(x=>2*x))||dotNumerators!==0||selfNormNumerator+antiNormNumerator!==4*normSquared)throw new Error("duality invariant");
 return {star,selfDualNumerator,antiSelfDualNumerator,denominator:2,selfStar,antiStar,dotNumerators,normSquared,selfNormNumerator,antiNormNumerator,normDenominator:4,certificateValid:true};
}
