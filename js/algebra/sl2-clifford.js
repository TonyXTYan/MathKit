// Bounded exact sl2 polynomial-basis representation and Clifford products.
function int(x,lo,hi){if(!Number.isSafeInteger(x)||x<lo||x>hi)throw new RangeError('bounded integer');return x===0?0:x;}
function vec(a,n,lo,hi){if(!Array.isArray(a)||a.length!==n)throw new RangeError('shape');return Array.from(a,x=>int(x,lo,hi));}
function choose(n,k){let r=1;for(let i=1;i<=k;i++)r=r*(n-i+1)/i;return r;}
const same=(a,b)=>a.length===b.length&&a.every((x,i)=>x===b[i]);
const rational=n=>n===1?'1':'1/'+n;
/** H e_k=(m-2k)e_k, E e_k=k e_(k-1), F e_k=(m-k)e_(k+1). */
export function sl2Representation(highestWeight){
 const m=int(highestWeight,0,12),d=m+1,weights=[],raising=[],lowering=[],metricDiagonal=[],commutatorDiagonal=[],casimirDiagonal=[];
 for(let k=0;k<=m;k++){
  const h=m-2*k,ef=(m-k)*(k+1),fe=k*(m-k+1);
  weights.push(h);raising.push(k);lowering.push(m-k);metricDiagonal.push(rational(choose(m,k)));
  commutatorDiagonal.push(ef-fe);casimirDiagonal.push(h*h+2*(ef+fe));
 }
 if(!same(weights,commutatorDiagonal)||casimirDiagonal.some(c=>c!==m*(m+2)))throw new Error('sl2 certificate');
 return {highestWeight:m,dimension:d,weights,raising,lowering,metricDiagonal,commutatorDiagonal,casimirDiagonal};
}
// Tensor flat index i*(n+1)+j; action is the coproduct, no generic tensor API.
function tensorApply(v,m,n,raising){
 const r=Array(v.length).fill(0),d=n+1;
 for(let i=0;i<=m;i++)for(let j=0;j<=n;j++){
  const k=i*d+j,c=v[k];
  if(raising){if(i>0)r[k-d]+=i*c;if(j>0)r[k-1]+=j*c;}
  else{if(i<m)r[k+d]+=(m-i)*c;if(j<n)r[k+1]+=(n-j)*c;}
 }
 return r;
}
const sparse=v=>v.flatMap((x,i)=>x===0?[]:[[i,x]]);
/** Explicit exact highest-weight vectors and F^r towers in V_m ⊗ V_n. */
export function sl2TensorDecomposition(first,second){
 const m=int(first,0,6),n=int(second,0,6),dimension=(m+1)*(n+1),summands=[];
 for(let k=0;k<=Math.min(m,n);k++){
  const h=m+n-2*k,v=Array(dimension).fill(0);
  for(let i=0;i<=k;i++)v[i*(n+1)+k-i]=(i%2===0?1:-1)*choose(k,i);
  let w=v,previous=Array(dimension).fill(0),tower=[];
  for(let r=0;r<=h;r++){
   const factor=r*(h-r+1);
   if(w.every(x=>x===0)||!same(tensorApply(w,m,n,true),previous.map(x=>x*factor))||
      w.some((x,i)=>x!==0&&m+n-2*(Math.floor(i/(n+1))+i%(n+1))!==h-2*r))throw new Error('ladder certificate');
   tower.push(sparse(w));previous=w;w=tensorApply(w,m,n,false);
  }
  if(w.some(x=>x!==0))throw new Error('lowest weight certificate');
  summands.push({highestWeight:h,casimir:h*(h+2),tower});
 }
 if(summands.reduce((s,x)=>s+x.tower.length,0)!==dimension)throw new Error('dimension certificate');
 return {dimension,summands};
}
const pop=x=>{let c=0;while(x){c+=x&1;x>>=1;}return c;};
function sign(a,b,sig){
 let z=1;
 for(let i=0;i<sig.length;i++)if(a&(1<<i)){
  if(pop(b&((1<<i)-1))%2)z=-z;
  if(b&(1<<i))z*=sig[i];
 }
 return z;
}
function gp(a,b,sig){
 const r=Array(a.length).fill(0);
 for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)r[i^j]+=sign(i,j,sig)*a[i]*b[j];
 return r;
}
function reverse(a){return a.map((x,i)=>pop(i)*(pop(i)-1)/2%2?-x:x);}
const cmul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c],cadd=([a,b],[c,d])=>[a+c,b+d];
const mm=(a,b)=>[cadd(cmul(a[0],b[0]),cmul(a[1],b[2])),cadd(cmul(a[0],b[1]),cmul(a[1],b[3])),cadd(cmul(a[2],b[0]),cmul(a[3],b[2])),cadd(cmul(a[2],b[1]),cmul(a[3],b[3]))];
const pauli=[[[0,0],[1,0],[1,0],[0,0]],[[0,0],[0,-1],[0,1],[0,0]],[[1,0],[0,0],[0,0],[-1,0]]];
function pauliMap(a){
 let out=Array.from({length:4},()=>[0,0]);
 for(let i=0;i<8;i++){
  let p=[[1,0],[0,0],[0,0],[1,0]];
  for(let j=0;j<3;j++)if(i&(1<<j))p=mm(p,pauli[j]);
  out=out.map((x,j)=>cadd(x,p[j].map(z=>z*a[i])));
 }
 return out;
}
/** Ordered blades, e_i²=signature_i, e_i e_j=-e_j e_i for i≠j. */
export function cliffordProduct(signature,left,right){
 if(!Array.isArray(signature)||signature.length<1||signature.length>4)throw new RangeError('signature');
 const sig=vec(signature,signature.length,-1,1);if(sig.some(x=>x===0))throw new RangeError('nondegenerate signature');
 const d=1<<sig.length,a=vec(left,d,-16,16),b=vec(right,d,-16,16),product=gp(a,b,sig),reverseA=reverse(a),reverseB=reverse(b),reverseProduct=reverse(product);
 if(!same(reverseProduct,gp(reverseB,reverseA,sig)))throw new Error('reversion certificate');
 let pauliRepresentation=null;
 if(sig.length===3&&sig.every(x=>x===1)){
  const A=pauliMap(a),B=pauliMap(b),P=pauliMap(product),Q=mm(A,B);
  if(!same(P.flat(),Q.flat()))throw new Error('Pauli certificate');
  pauliRepresentation={left:A,right:B,product:P,matrixProduct:Q};
 }
 return {product,reverseA,reverseB,reverseProduct,normA:gp(a,reverseA,sig),normB:gp(b,reverseB,sig),pauliRepresentation};
}

/** Exact signed Cl(3,0) rotor R=a-b e23+c e13-d e12, normalized by sqrt(S).
 * Entries of raw and optional after, and vector components, are integers in [-16,16].
 * Returned matrices and actions are integer numerators over S, not rounded rotations.
 * If after is supplied, composition is after ∘ first, with unreduced signed raw product.
 */
export function cliffordRotor(raw,vector,after=null){
 const sig=[1,1,1],v=vec(vector,3,-16,16),q=vec(raw,4,-16,16);
 const nz=x=>x===0?0:x;
 const embed=([a,b,c,d])=>[a,0,0,-d,0,c,-b,0].map(nz);
 const extract=r=>[r[0],-r[6],r[5],-r[3]].map(nz);
 const vectorBlade=([x,y,z])=>[0,x,y,0,z,0,0,0];
 const ck=(x)=>{if(!x)throw new Error('rotor certificate');};
 const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
 const mulMat=(a,b)=>a.map(row=>b[0].map((_,j)=>dot(row,b.map(r=>r[j]))));
 const transpose=a=>a[0].map((_,j)=>a.map(r=>r[j]));
 const matrixEq=(a,b)=>same(a.flat(),b.flat());
 const scalar=S=>[S,0,0,0,0,0,0,0];
 function evaluate(r){
  const s=dot(r,r);
  if(s===0)throw new RangeError('zero rotor');
  ck(s<=1048576 && same(gp(r,reverse(r),sig),scalar(s)));
  const act=w=>{const z=gp(gp(r,vectorBlade(w),sig),reverse(r),sig);
   ck([0,3,5,6,7].every(i=>z[i]===0));return [z[1],z[2],z[4]];};
  const cols=[[1,0,0],[0,1,0],[0,0,1]].map(act),m=transpose(cols),mt=transpose(m);
  ck(matrixEq(mulMat(mt,m),[[s*s,0,0],[0,s*s,0],[0,0,s*s]]));
  const [a,b,c]=m.map(row=>row.map(BigInt));
  const det=a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0]);
  ck(det===BigInt(s)**3n);
  const inverse=reverse(r),inverseCols=[[1,0,0],[0,1,0],[0,0,1]].map(w=>{
   const z=gp(gp(inverse,vectorBlade(w),sig),r,sig);ck([0,3,5,6,7].every(i=>z[i]===0));return [z[1],z[2],z[4]];});
  ck(matrixEq(transpose(inverseCols),mt));
  const action=act(v);ck(same(action,m.map(row=>dot(row,v))));
  return {raw:extract(r),denominator:s,matrixNumerator:m,actionNumerator:action,inverseRaw:extract(inverse),inverseMatrixNumerator:mt};
 }
 const r=embed(q),first=evaluate(r);
 let composition=null;
 if(after!==null){
  const t=embed(vec(after,4,-16,16)),second=evaluate(t),u=gp(t,r,sig);
  ck([1,2,4,7].every(i=>u[i]===0));
  const combined=evaluate(u);
  ck(combined.denominator===first.denominator*second.denominator &&
    matrixEq(combined.matrixNumerator,mulMat(second.matrixNumerator,first.matrixNumerator)));
  composition={after:second,combined};
 }
 return {first,composition};
}
