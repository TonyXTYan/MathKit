// Exact bounded formal Wick contractions and finite Gaussian chain certificates.
const integer=(x,lo,hi)=>{if(!Number.isSafeInteger(x)||x<lo||x>hi)throw new RangeError('bounded integer');return x===0?0:x;};
function list(x,lo,hi){if(!Array.isArray(x)||x.length<lo||x.length>hi)throw new RangeError('shape');return Array.from(x);}
function pairingCount(n){if(n%2)return 0;let c=1;for(let j=1;j<n;j+=2)c*=j;return c;}
function wick(cov,labels){
 const memo=new Map();
 function pair(a){
  const key=a.join(',');if(memo.has(key))return memo.get(key);
  if(!a.length)return [1,1];if(a.length%2)return [0,0];
  let weight=0,count=0;
  for(let j=1;j<a.length;j++){const [v,c]=pair(a.slice(1,j).concat(a.slice(j+1)));weight+=cov[a[0]][a[j]]*v;count+=c;}
  const r=[weight,count];memo.set(key,r);return r;
 }
 const [momentNumerator,count]=pair(labels),branches=[];
 if(labels.length&&labels.length%2===0)for(let j=1;j<labels.length;j++){const [m,c]=pair(labels.slice(1,j).concat(labels.slice(j+1))),w=cov[labels[0]][labels[j]];branches.push([j,w,m,c,w*m||0]);}
 if(count!==pairingCount(labels.length)||(branches.length&&branches.reduce((a,b)=>a+b[4],0)!==momentNumerator))throw new Error('pairing certificate');
 return {momentNumerator,pairingCount:count,branches};
}
/** Matrix entries exact integer; symmetry required, PSD is not asserted. */
export function formalWickCertificate(covariance,labels){
 const a=list(covariance,1,8),n=a.length,cov=a.map(row=>list(row,n,n).map(v=>integer(v,-8,8)));
 if(cov.some((row,i)=>row.some((v,j)=>v!==cov[j][i])))throw new RangeError('symmetric matrix required');
 return wick(cov,list(labels,0,10).map(i=>integer(i,0,n-1)));
}
/** Dirichlet endpoints zero, dimensionless precision A=tridiag(-1,2+m²,-1). */
export function gaussianChainCertificate(massSquared,path,labels){
 const m=integer(massSquared,0,4),q=list(path,1,8).map(x=>integer(x,-8,8)),n=q.length,a=2+m;
 const l=list(labels,0,4).map(i=>integer(i,0,n-1)),theta=[1,a];
 for(let j=2;j<=n;j++){theta.push(a*theta[j-1]-theta[j-2]);if(theta[j]<=theta[j-1])throw new Error('positive continuant');}
 const determinant=theta[n],precision=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?a:Math.abs(i-j)===1?-1:0));
 const inverseNumerators=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>theta[Math.min(i,j)]*theta[n-1-Math.max(i,j)]));
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(a*inverseNumerators[i][j]-(i?inverseNumerators[i-1][j]:0)-(i+1<n?inverseNumerators[i+1][j]:0)!==(i===j?determinant:0))throw new Error('inverse certificate');
 let twiceAction=q[0]**2+q[n-1]**2+m*q.reduce((s,x)=>s+x*x,0);for(let j=1;j<n;j++)twiceAction+=(q[j]-q[j-1])**2;
 let quadratic=0;for(let i=0;i<n;i++)for(let j=0;j<n;j++)quadratic+=q[i]*precision[i][j]*q[j];
 if(twiceAction!==quadratic||twiceAction<0)throw new Error('action certificate');
 const w=wick(inverseNumerators,l),momentDenominator=l.length%2?1:determinant**(l.length/2);
 return {continuants:theta,determinant,precision,inverseNumerators,twiceAction,normalizationSquared:[1,determinant],...w,momentDenominator};
}
