// Exact exterior/Grassmann algebra and bounded Koszul complexes over Q.
function int(x,lo,hi){if(!Number.isSafeInteger(x)||x<lo||x>hi)throw new RangeError('bounded integer');return x===0?0:x;}
function vec(a,n,lo,hi){if(!Array.isArray(a)||a.length!==n)throw new RangeError('shape');return Array.from(a,x=>int(x,lo,hi));}
function cov(v){if(!Array.isArray(v)||v.length<1||v.length>4)throw new RangeError('dimension');return vec(v,v.length,-16,16);}
const pop=x=>{let c=0;while(x){c+=x&1;x>>=1;}return c;};
function sign(a,b){let z=1;for(let i=0;i<4;i++)if(a&(1<<i))if(pop(b&((1<<i)-1))%2)z=-z;return z;}
const zero=n=>Array(n).fill(0);
const unit=(n,k)=>{const a=zero(n);a[k]=1;return a;};
const add=(a,b)=>a.map((x,i)=>x+b[i]),sub=(a,b)=>a.map((x,i)=>x-b[i]);
const scale=(a,c)=>a.map(x=>x*c),same=(a,b)=>a.length===b.length&&a.every((x,i)=>x===b[i]);
const sparse=a=>a.flatMap((v,i)=>v===0?[]:[[i,v]]);
function wedge(a,b){const r=zero(a.length);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)if(!(i&j))r[i|j]+=sign(i,j)*a[i]*b[j];return r;}
function gradedSwap(a,b){const r=zero(a.length);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)if(!(i&j))r[i|j]+=((pop(i)*pop(j))%2?-1:1)*sign(j,i)*a[i]*b[j];return r;}
function delta(a,v){const r=zero(a.length);for(let m=0;m<a.length;m++)for(let i=0;i<v.length;i++)if(m&(1<<i))r[m^(1<<i)]+= (pop(m&((1<<i)-1))%2?-1:1)*v[i]*a[m];return r;}
const parity=a=>a.map((x,i)=>pop(i)%2?-x:x);
function choose(n,k){if(k<0||k>n)return 0;let r=1;for(let i=1;i<=k;i++)r=r*(n-i+1)/i;return r;}
/** Integer Grassmann coefficients, exact Koszul contraction δ_v. */
export function grassmannAlgebra(covector,left,right){
 const v=cov(covector),d=1<<v.length,a=vec(left,d,-16,16),b=vec(right,d,-16,16);
 const product=wedge(a,b),swapped=gradedSwap(a,b),gradedCommutator=sub(product,swapped),dLeft=delta(a,v),dRight=delta(b,v),dProduct=delta(product,v);
 const leibnizRhs=add(wedge(dLeft,b),wedge(parity(a),dRight)),dSquaredLeft=delta(dLeft,v),dSquaredRight=delta(dRight,v);
 if(gradedCommutator.some(Boolean)||!same(dProduct,leibnizRhs)||dSquaredLeft.some(Boolean)||dSquaredRight.some(Boolean))throw new Error('graded differential certificate');
 return {product,gradedSwapped:swapped,gradedCommutator,dLeft,dRight,dProduct,leibnizRhs,dSquaredLeft,dSquaredRight,berezin:[a[d-1],b[d-1],product[d-1],dLeft[d-1],dRight[d-1]]};
}
/** Koszul contraction chain complex Λ^k Q^d, exact rank via a pivot homotopy. */
export function koszulComplex(covector){
 const v=cov(covector),d=v.length,N=1<<d,pivot=v.findIndex(x=>x!==0),grades=Array.from({length:d+1},(_,k)=>Array.from({length:N},(_,m)=>m).filter(m=>pop(m)===k));
 const differential=grades.map(g=>g.map(m=>sparse(delta(unit(N,m),v))));
 let homotopyNumerators=null,homotopyScale=null;
 for(let m=0;m<N;m++)if(delta(delta(unit(N,m),v),v).some(Boolean))throw new Error('chain condition');
 if(pivot>=0){
  const e=unit(N,1<<pivot);homotopyScale=v[pivot];
  homotopyNumerators=grades.map(g=>g.map(m=>sparse(wedge(e,unit(N,m)))));
  for(let m=0;m<N;m++){const a=unit(N,m),h=wedge(e,a);if(!same(add(delta(h,v),wedge(e,delta(a,v))),scale(a,homotopyScale)))throw new Error('contracting homotopy certificate');}
 }
 const dimensions=grades.map(g=>g.length),ranks=grades.map((_,k)=>pivot<0?0:choose(d-1,k-1)),betti=grades.map((_,k)=>dimensions[k]-ranks[k]-(ranks[k+1]||0));
 return {grades,dimensions,differential,ranks,betti,exact:betti.every(x=>x===0),euler:dimensions.reduce((s,x,i)=>s+(i%2?-x:x),0),pivot:pivot<0?null:pivot,homotopyScale,homotopyNumerators};
}
/** Monomial generator arrow θ_i ↦ multiplier_i θ_targetIndex: grade-preserving, may collapse. */
function arrow(a,d){if(!Array.isArray(a)||a.length!==d)throw new RangeError('map shape');return Array.from(a,p=>{if(!Array.isArray(p)||p.length!==2)throw new RangeError('generator map');return [int(p[0],0,d-1),int(p[1],-4,4)];});}
function bladeMap(g,m){let mask=0,c=1;for(let i=0;i<g.length;i++)if(m&(1<<i)){
 const [j,f]=g[i],b=1<<j;if(!f||(mask&b))return [0,0];c*=f*sign(mask,b);mask|=b;
 }return [mask,c];}
function apply(a,g){const r=zero(a.length);for(let m=0;m<a.length;m++){const [b,c]=bladeMap(g,m);r[b]+=a[m]*c;}return r;}
function compatible(v,w,g){return v.every((x,i)=>x===g[i][1]*w[g[i][0]]);}
export function koszulChainComposition(source,middle,target,first,second){
 const v=cov(source),d=v.length,w=vec(middle,d,-16,16),u=vec(target,d,-16,16),A=arrow(first,d),B=arrow(second,d),N=1<<d;
 if(!compatible(v,w,A)||!compatible(w,u,B))throw new RangeError('incompatible differential');
 const compositeGenerators=A.map(([j,c])=>[B[j][0],c*B[j][1]]);
 const masks=Array.from({length:N},(_,i)=>i),firstBladeMap=masks.map(m=>bladeMap(A,m)),secondBladeMap=masks.map(m=>bladeMap(B,m)),compositeBladeMap=masks.map(m=>bladeMap(compositeGenerators,m));
 const sequentialBladeMap=firstBladeMap.map(([m,c])=>{const [k,b]=secondBladeMap[m];return c*b===0?[0,0]:[k,c*b];});
 for(let m=0;m<N;m++){const x=unit(N,m);
  if(!same(delta(apply(x,A),w),apply(delta(x,v),A))||!same(delta(apply(x,B),u),apply(delta(x,w),B))||
     !same(delta(apply(x,compositeGenerators),u),apply(delta(x,v),compositeGenerators))||!same(compositeBladeMap[m],sequentialBladeMap[m]))throw new Error('chain map/composition certificate');
 }
 return {firstBladeMap,secondBladeMap,compositeGenerators,compositeBladeMap,sequentialBladeMap,commuting:true};
}
