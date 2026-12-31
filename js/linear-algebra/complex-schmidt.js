// Exact Gaussian-integer certificates + bounded numerical 2×N Schmidt factors.
// Physical convention: A[i][j] = sum_k s[k] u[k][i] v[k][j].
const add=([a,b],[c,d])=>[a+c,b+d],sub=([a,b],[c,d])=>[a-c,b-d],mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c],conj=([a,b])=>[a,-b],scale=([a,b],s)=>[a*s,b*s],abs2=([a,b])=>a*a+b*b;
const sum=v=>v.reduce(add,[0,0]),norm2=v=>v.reduce((s,z)=>s+abs2(z),0);
function gcd(a,b){a=Math.abs(a);b=Math.abs(b);while(b)[a,b]=[b,a%b];return a;}
function q(a,b){const g=gcd(a,b);return b/g===1?String(a/g):a/g+'/'+b/g;}
function read(input){
 if(!Array.isArray(input)||input.length!==2||!Array.isArray(input[0])||input[0].length<1||input[0].length>8)throw new RangeError('expected 2 × N state, 1 ≤ N ≤ 8');
 const n=input[0].length;return Array.from(input,r=>{if(!Array.isArray(r)||r.length!==n)throw new RangeError('rectangular state');return Array.from(r,z=>{if(!Array.isArray(z)||z.length!==2)throw new RangeError('complex pair');return Array.from(z,x=>{if(!Number.isInteger(x)||Math.abs(x)>16)throw new RangeError('Gaussian integer component');return x;});});});
}
function unit(v){const d=Math.sqrt(norm2(v));if(!(d>0))throw new Error('zero eigenvector');return v.map(z=>scale(z,1/d));}
function gauge(v,k){const z=v[k],d=Math.sqrt(abs2(z));return v.map((x,i)=>i===k?[d,0]:scale(mul(x,conj(z)),1/d));}
function outerGram(rows){return rows.map(r=>rows.map(s=>sum(r.map((x,j)=>mul(x,conj(s[j]))))));}
export function complexSchmidt(input){
 const A=read(input),n=A[0].length,G=outerGram(A),B=outerGram(Array.from({length:n},(_,j)=>[A[0][j],A[1][j]])),a=G[0][0][0],d=G[1][1][0],z=G[0][1],t=a+d;
 if(t===0)throw new RangeError('zero state');
 const det=a*d-abs2(z),disc=(a-d)**2+4*abs2(z);let minor=0;
 for(let j=0;j<n;j++)for(let k=j+1;k<n;k++)minor+=abs2(sub(mul(A[0][j],A[1][k]),mul(A[0][k],A[1][j])));
 if(det<0||minor!==det||B.reduce((s,r,i)=>s+r[i][0],0)!==t||B.reduce((s,r)=>s+r.reduce((v,x)=>v+abs2(x),0),0)!==t*t-2*det)throw new Error('exact Gram certificate failed');
 const rank=det===0?1:2,repeat=disc===0,delta=Math.sqrt(disc),big=(t+delta)/2,small=det/big;
 const probability=[big/t,small/t],coefficients=probability.map(Math.sqrt);
 let u0;
 if(repeat)u0=[[1,0],[0,0]];
 else if(a>=d)u0=unit([[delta+a-d,0],scale(conj(z),2)]);
 else u0=unit([scale(z,2),[delta-a+d,0]]);
 u0=gauge(u0,a>=d?0:1);
 const u1=gauge([scale(conj(u0[1]),-1),conj(u0[0])],repeat?1:a<=d?0:1),left=[u0,u1];
 const right=left.map((u,k)=>k>=rank?null:Array.from({length:n},(_,j)=>scale(add(mul(conj(u[0]),A[0][j]),mul(conj(u[1]),A[1][j])),1/Math.sqrt(k===0?big:small))));
 const normal=A.map(r=>r.map(x=>scale(x,1/Math.sqrt(t))));
 const term=k=>left[k].map(x=>right[k]===null?Array.from({length:n},()=>[0,0]):right[k].map(y=>scale(mul(x,y),coefficients[k])));
 const rankOne=term(0),second=term(1),reconstructed=rankOne.map((r,i)=>r.map((x,j)=>add(x,second[i][j])));
 const err=(X,Y)=>X.reduce((s,r,i)=>s+r.reduce((v,x,j)=>v+abs2(sub(x,Y[i][j])),0),0),fullResidualSquared=err(normal,reconstructed),rankOneResidualSquared=err(normal,rankOne);
 const leftOrthogonality=abs2(sum(left[0].map((x,i)=>mul(conj(x),left[1][i]))));
 const rightOrthogonality=rank===2?abs2(sum(right[0].map((x,i)=>mul(conj(x),right[1][i])))):0;
 const normError=Math.max(...left.map(v=>Math.abs(norm2(v)-1)),...right.filter(v=>v!==null).map(v=>Math.abs(norm2(v)-1)));
 if(fullResidualSquared>1e-24||Math.abs(rankOneResidualSquared-probability[1])>1e-12||leftOrthogonality>1e-24||rightOrthogonality>1e-24||normError>1e-12)throw new Error('numerical Schmidt certificate unresolved');
 const entropy=-probability.reduce((s,x)=>s+(x===0?0:x*Math.log(x)),0),purity=q(t*t-2*det,t*t);
 return {gramA:G,gramB:B,normSquared:t,determinantNumerator:det,minorSquareSum:minor,discriminant:disc,rank,repeatedSpectrum:repeat,purity,probabilities:probability,coefficients,left,right,rankOne,reconstructed,rankOneResidualSquared,tailNormSquared:probability[1],fullResidualSquared,leftOrthogonalitySquared:leftOrthogonality,rightOrthogonalitySquared:rightOrthogonality,normError,entropyNats:entropy,certificateValid:true};
}
