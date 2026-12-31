// Bounded Gaussian-integer qubit channel; actual #121 real certificate reused.
import {exactRealKrausChannel} from './exact-tensors.js';
const zero=()=>[0,0],add=([a,b],[c,d])=>[a+c,b+d],mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c],conj=([a,b])=>[a,b===0?0:-b],eq=(a,b)=>a[0]===b[0]&&a[1]===b[1],abs2=([a,b])=>a*a+b*b;
const sum=xs=>xs.reduce(add,zero()),make=(m,n,f)=>Array.from({length:m},(_,i)=>Array.from({length:n},(_,j)=>f(i,j))),dag=a=>make(a[0].length,a.length,(i,j)=>conj(a[j][i])),product=(a,b)=>make(a.length,b[0].length,(i,j)=>sum(a[i].map((z,k)=>mul(z,b[k][j])))),gram=a=>product(a,dag(a)),trace=a=>sum(a.map((r,i)=>r[i])),same=(a,b)=>a.every((r,i)=>r.every((z,j)=>eq(z,b[i][j]))),isReal=a=>a.every(r=>r.every(z=>z[1]===0)),reals=a=>a.map(r=>r.map(z=>z[0]));
function integer(x,lo,hi){if(!Number.isInteger(x)||x<lo||x>hi)throw new RangeError('bounded integer required');return x===0?0:x;}
function matrix(a,min,max){if(!Array.isArray(a)||a.length!==2||!Array.isArray(a[0])||a[0].length<min||a[0].length>max)throw new RangeError('bounded 2-row matrix');let n=a[0].length;
 return Array.from(a,r=>{if(!Array.isArray(r)||r.length!==n)throw new RangeError('rectangular factor');return Array.from(r,z=>{if(!Array.isArray(z)||z.length!==2)throw new RangeError('Gaussian integer pair');return Array.from(z,x=>integer(x,-5,5));});});
}
function ck(b){if(!b)throw new Error('internal exact channel certificate failure');}
function det(a){let x=a[0][0],y=a[1][1];ck(x[1]===0&&y[1]===0&&eq(a[0][1],conj(a[1][0])));return BigInt(x[0])*BigInt(y[0])-BigInt(abs2(a[0][1]));}
function rat(n,d){ck(d>0n);let a=n<0n?-n:n,b=d;while(b)[a,b]=[b,a%b];n/=a;d/=a;return d===1n?String(n):n+'/'+d;}
function fidelity(a,t,b,u){
 const den=BigInt(t)*BigInt(u),tr=trace(product(a,b)),overlap=BigInt(tr[0]),da=det(a),db=det(b),rad=da*db;
 ck(tr[1]===0&&da>=0n&&db>=0n&&overlap>=0n&&overlap<=den&&(den-overlap)**2n>=4n*rad);
 const exactOne=(den-overlap)**2n===4n*rad,exactZero=overlap===0n&&rad===0n;
 const squaredFidelity=exactOne?1:exactZero?0:Number(overlap)/Number(den)+2*Math.sqrt(Number(rad))/Number(den);
 return {overlap:rat(overlap,den),determinantProduct:rat(rad,den*den),squaredFidelity,exactZero,exactOne};
}
export function qubitChannelExact(factor,ks,scale,other=null){
 const A=matrix(factor,1,4),B=other===null?null:matrix(other,1,4);scale=integer(scale,1,400);
 if(!Array.isArray(ks)||ks.length<1||ks.length>4)throw new RangeError('1..4 Kraus matrices required');
 const K=Array.from(ks,k=>matrix(k,2,2)),complete=K.map(k=>product(dag(k),k)),completeness=make(2,2,(i,j)=>sum(complete.map(k=>k[i][j])));
 if(!completeness.every((r,i)=>r.every((z,j)=>eq(z,[i===j?scale:0,0]))))throw new RangeError('Kraus completeness failed');
 // Input-first column vectorization: |input> tensor |output>.
 const choiColumns=K.map(k=>Array.from({length:4},(_,i)=>k[i%2][Math.floor(i/2)]));
 const choiNumerator=make(4,4,(i,j)=>sum(choiColumns.map(c=>mul(c[i],conj(c[j])))));
 const choiTraceOutNumerator=make(2,2,(i,j)=>sum([0,1].map(o=>choiNumerator[2*i+o][2*j+o])));
 ck(same(choiTraceOutNumerator,completeness.map(r=>r.map(conj)))&&eq(trace(choiNumerator),[2*scale,0]));
 function state(a){
  const inputNumerator=gram(a),[inputDenominator,im]=trace(inputNumerator);
  if(!inputDenominator)throw new RangeError('zero state cannot be normalized');
  ck(im===0&&det(inputNumerator)>=0n);
  const krausFactors=K.map(k=>product(k,a)),grams=krausFactors.map(gram),outputNumerator=make(2,2,(i,j)=>sum(grams.map(g=>g[i][j]))),outputDenominator=scale*inputDenominator;
  const choiActionNumerator=make(2,2,(o,p)=>sum([0,1].flatMap(i=>[0,1].map(j=>mul(inputNumerator[i][j],choiNumerator[2*i+o][2*j+p])))));
  ck(same(outputNumerator,choiActionNumerator)&&eq(trace(outputNumerator),[outputDenominator,0])&&det(outputNumerator)>=0n);
  let realParentParity=null;
  if(K.every(isReal)&&isReal(a)){
   const p=exactRealKrausChannel(reals(a),K.map(reals),scale);
   ck(p.denominator===outputDenominator&&p.out.every((r,i)=>r.every((v,j)=>v===outputNumerator[i][j][0]))&&p.completeness.every((r,i)=>r.every((v,j)=>v===completeness[i][j][0]))&&p.factors.every((m,i)=>m.every((r,j)=>r.every((v,k)=>v===krausFactors[i][j][k][0]))));realParentParity=true;
  }
  return {inputNumerator,inputDenominator,krausFactors,outputNumerator,outputDenominator,choiActionNumerator,realParentParity};
 }
 const first=state(A),second=B===null?null:state(B);
 return {completeness,choiColumns,choiNumerator,choiDenominator:scale,choiTraceOutNumerator,first,second,fidelity:second===null?null:{input:fidelity(first.inputNumerator,first.inputDenominator,second.inputNumerator,second.inputDenominator),output:fidelity(first.outputNumerator,first.outputDenominator,second.outputNumerator,second.outputDenominator)}};
}
