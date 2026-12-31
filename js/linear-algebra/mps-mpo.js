// Exact Gaussian-integer open chains, binary physical index and MSB-first basis.
// Site tuple [leftBond,rightBond,flat complex pairs], row-major (left,physical,right).
// MPO physical index = 2*out+in, product bond ordering (MPO,MPS).
import {complexSchmidt} from './complex-schmidt.js';
const zero=()=>[0,0],add=([a,b],[c,d])=>[a+c,b+d],mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c],conj=([a,b])=>[a,-b],eq=(a,b)=>a[0]===b[0]&&a[1]===b[1],norm2=([a,b])=>a*a+b*b;
const sum=xs=>xs.reduce(add,zero());
function integer(v,lo,hi){if(!Number.isInteger(v)||v<lo||v>hi)throw new RangeError('bounded integer required');return v===0?0:v;}
function read(chain,p){if(!Array.isArray(chain)||chain.length<2||chain.length>4)throw new RangeError('chain length 2..4');let prev=1;const sites=Array.from(chain,(s,i)=>{
 if(!Array.isArray(s)||s.length!==3)throw new RangeError('site tuple');const l=integer(s[0],1,2),r=integer(s[1],1,2);if(l!==prev||i===chain.length-1&&r!==1)throw new RangeError('open bond mismatch');prev=r;
 if(!Array.isArray(s[2])||s[2].length!==l*p*r)throw new RangeError('site entries shape');
 const entries=Array.from(s[2],z=>{if(!Array.isArray(z)||z.length!==2)throw new RangeError('Gaussian pair');return Array.from(z,x=>integer(x,-2,2));});return [l,r,entries];});return sites;}
const at=(s,p,l,k,r)=>s[2][(l*p+k)*s[1]+r];
function contract(chain,p,physical){let v=[[1,0]];for(let i=0;i<chain.length;i++){const s=chain[i];v=Array.from({length:s[1]},(_,r)=>sum(v.map((x,l)=>mul(x,at(s,p,l,physical[i],r)))));}return v[0];}
const bits=(a,n)=>Array.from({length:n},(_,i)=>(a>>(n-i-1))&1);
const count=chain=>chain.reduce((s,[l,r])=>s+l*r,0);
function rational(n,d){let a=Math.abs(n),b=d;while(b)[a,b]=[b,a%b];return [n/a,d/a];}
export function mpsMpoExact(mps,mpo){
 const M=read(mps,2),O=read(mpo,4),n=M.length;if(O.length!==n)throw new RangeError('chain lengths differ');const d=2**n,basis=Array.from({length:d},(_,i)=>bits(i,n));
 const psi=basis.map(p=>contract(M,2,p)),dense=Array.from({length:d},(_,i)=>basis.map(q=>contract(O,4,q.map((v,j)=>2*basis[i][j]+v))));
 const applied=M.map((m,i)=>{const o=O[i],l=o[0]*m[0],r=o[1]*m[1],z=[];for(let a=0;a<l;a++)for(let t=0;t<2;t++)for(let b=0;b<r;b++)z.push(sum([0,1].map(u=>mul(at(o,4,Math.floor(a/m[0]),2*t+u,Math.floor(b/m[1])),at(m,2,a%m[0],u,b%m[1])))));return [l,r,z];});
 const result=basis.map(p=>contract(applied,2,p)),denseResult=dense.map(row=>sum(row.map((z,j)=>mul(z,psi[j]))));if(result.some((v,i)=>!eq(v,denseResult[i])))throw new Error('exact MPO product certificate mismatch');
 const normSquared=psi.reduce((s,z)=>s+norm2(z),0),expectation=sum(psi.map((z,i)=>mul(conj(z),result[i]))),hermitian=dense.every((row,i)=>row.every((z,j)=>eq(z,conj(dense[j][i]))));
 if(hermitian&&expectation[1]!==0)throw new Error('Hermitian expectation certificate mismatch');
 let schmidt=null,schmidtStatus='zero-state';if(normSquared!==0){if(psi.some(z=>z.some(x=>Math.abs(x)>16)))schmidtStatus='parent-component-cap';else{const v=complexSchmidt([psi.slice(0,d/2),psi.slice(d/2)]);schmidt={rank:v.rank,normSquared:v.normSquared,determinantNumerator:v.determinantNumerator,probabilities:v.probabilities};schmidtStatus='available';}}
 return {sites:n,dimension:d,amplitudes:psi,denseOperator:dense,appliedSites:applied,appliedAmplitudes:result,denseApplied:denseResult,normSquared,expectation,normalizedExpectation:normSquared===0?null:expectation.map(x=>rational(x,normSquared)),hermitian,schmidtStatus,schmidt,complexProductCounts:{mps:d*count(M),mpo:d*d*count(O),localProduct:applied.reduce((s,[l,r])=>s+4*l*r,0),applied:d*count(applied),denseApply:d*d,expectation:d}};
}
