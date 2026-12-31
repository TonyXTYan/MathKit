import {symmetricEigen} from './random-matrices.js'
// Exact restricted dyadic Taylor polynomial; no binary64 enclosure claim.
const absB=x=>x<0n?-x:x
function gcd(a,b){a=absB(a);while(b!==0n)[a,b]=[b,a%b];return a}
function rat(a,b=1n){const g=gcd(a,b);a/=g;b/=g;return b===1n?String(a):a+'/'+b}
const fact=n=>{let f=1n;for(let i=2;i<=n;i++)f*=BigInt(i);return f}
function integer(x,lo,hi){if(!Number.isSafeInteger(x)||x<lo||x>hi)throw new RangeError('bounded integer');return BigInt(x)}
function exactMatrix(A){
 if(!Array.isArray(A)||A.length<1||A.length>4)throw new RangeError('bounded square matrix')
 return Array.from(A,r=>{if(!Array.isArray(r)||r.length!==A.length)throw new RangeError('bounded square matrix');return Array.from(r,x=>integer(x,-16,16))})
}
const mm=(A,B)=>A.map(r=>r.map((_,j)=>r.reduce((s,x,k)=>s+x*B[k][j],0n)))
export function matrixExpTaylor(A,p,q,degree){
 const a=exactMatrix(A),m=Number(integer(degree,0,12)),P=integer(p,-16,16),Q=integer(q,1,16)
 if(![1n,2n,4n,8n,16n].includes(Q))throw new RangeError('dyadic denominator')
 const n=a.length,B=a.map(r=>r.map(x=>P*x)),M=B.reduce((v,r)=>{const s=r.reduce((t,x)=>t+absB(x),0n);return s>v?s:v},0n)
 if(2n*M>Q)throw new RangeError('argument infinity norm exceeds 1/2')
 const D=Q**BigInt(m)*fact(m),I=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?1n:0n))
 let power=I,poly=I.map(r=>r.map(x=>D*x)),den=1n
 for(let j=1;j<=m;j++){power=mm(power,B);den*=Q*BigInt(j);const c=D/den;poly=poly.map((r,i)=>r.map((x,k)=>x+c*power[i][k]))}
 const tailNumer=M**BigInt(m+1)*BigInt(m+2),tailDen=Q**BigInt(m)*fact(m+1)*(Q*BigInt(m+2)-M)
 return {matrix:poly.map(r=>r.map(x=>rat(x,D))),argumentNormInfinity:rat(M,Q),tailBound:rat(tailNumer,tailDen),degree:m}
}
// Bounded symmetric Krylov/Lanczos with two full reorthogonalization passes.
const eps=Number.EPSILON
function valid(x){return Number.isFinite(x)&&Math.abs(x)<=1e100&&(x===0||Math.abs(x)>=1e-200)}
// Exact-product expansion over bounded normal intermediates; refuse tiny
// nonzero products before Dekker splitting could lose residual components.
function grow(e,x){let q=x,out=[];for(const a of e){const s=q+a,b=s-q,y=(q-(s-b))+(a-b);if(y!==0)out.push(y);q=s}if(q!==0)out.push(q);return out}
function product(a,b){
 if(a===0||b===0)return [0,0]
 const p=a*b
 if(!Number.isFinite(p)||Math.abs(p)<2**-800)throw new RangeError('unresolved tiny Krylov product')
 const ca=134217729*a,ah=ca-(ca-a),al=a-ah,cb=134217729*b,bh=cb-(cb-b),bl=b-bh
 const e=((al*bl)-(((p-ah*bh)-al*bh)-ah*bl))
 return [p,e]
}
function dot(a,b,extraA=0,extraB=0){
 let e=[]
 for(let i=0;i<=a.length;i++){const [p,r]=product(i===a.length?extraA:a[i],i===a.length?extraB:b[i]);if(p!==0)e=grow(e,p);if(r!==0)e=grow(e,r)}
 const s=e.reduce((x,y)=>x+y,0)
 if(!Number.isFinite(s)||(e.length!==0&&s===0))throw new RangeError('unresolved Krylov expansion')
 return s
}
function pow2Scale(x){if(x===0)return 1;let s=2**Math.floor(Math.log2(x));if(s>x)s/=2;if(x>=2*s)s*=2;return s}
const norm=a=>Math.hypot(...a)
const matvec=(A,v)=>A.map(r=>dot(r,v))
function scaled(A,start,k){
 if(!Array.isArray(A)||A.length<1||A.length>32||!Number.isSafeInteger(k)||k<1||k>Math.min(8,A.length))throw new RangeError('bounded Lanczos dimensions')
 const n=A.length,a=Array.from(A,r=>{if(!Array.isArray(r)||r.length!==n||Array.from(r).some(x=>!valid(x)))throw new RangeError('bounded matrix');return Array.from(r)})
 if(a.some((r,i)=>r.some((x,j)=>x!==a[j][i])))throw new RangeError('stored symmetric matrix required')
 if(!Array.isArray(start)||start.length!==n||Array.from(start).some(x=>!valid(x)))throw new RangeError('bounded start')
 const scale=pow2Scale(Math.max(...a.flat().map(Math.abs))),s0=Math.max(...start.map(Math.abs)),s=pow2Scale(s0)
 if(s0===0)throw new RangeError('nonzero start required')
 const S=a.map(r=>r.map(x=>x/scale)),v=start.map(x=>x/s)
 if(a.some((r,i)=>r.some((x,j)=>x!==0&&Math.abs(S[i][j])<1e-100))||start.some((x,i)=>x!==0&&Math.abs(v[i])<1e-100))throw new RangeError('unresolved scale')
 const vn=norm(v)
 return {S,scale,v:v.map(x=>x/vn)}
}
function orth(rows){
 return norm(rows.flatMap((r,i)=>rows.map((s,j)=>dot(r,s)-Number(i===j))))
}
export function symmetricLanczos(A,start,k){
 const {S,scale,v}=scaled(A,start,k),n=S.length,Q=[v],betas=[],AQ=[]
 let terminalBeta=0,breakdownThreshold=0,stopReason='iteration-limit'
 for(let j=0;j<k;j++){
  const aq=matvec(S,Q[j]);AQ.push(aq)
  let w=aq.slice()
  for(let pass=0;pass<2;pass++)for(const q of Q){const c=dot(q,w);w=w.map((x,i)=>dot([x],[1],-c,q[i]))}
  const beta=norm(w);terminalBeta=beta;breakdownThreshold=64*n*eps*Math.max(1,norm(aq))
  if(!Number.isFinite(beta))throw new RangeError('nonfinite Krylov residual')
  if(beta===0){stopReason='computed-zero-residual';break}
  if(beta<=breakdownThreshold){stopReason='near-breakdown';break}
  if(j+1===k)break
  betas.push(beta);Q.push(w.map(x=>x/beta))
 }
 const m=Q.length,H=Array.from({length:m},()=>Array(m).fill(0))
 let projectedAsymmetry=0,tridiagonalDefect=0
 for(let i=0;i<m;i++)for(let j=i;j<m;j++){
  const x=dot(Q[i],AQ[j]),y=dot(Q[j],AQ[i])
  projectedAsymmetry=Math.max(projectedAsymmetry,Math.abs(x-y))
  H[i][j]=H[j][i]=x
  if(j>i+1)tridiagonalDefect=Math.max(tridiagonalDefect,Math.abs(x))
 }
 const basisOrthogonality=orth(Q),tol=128*n*m*eps
 if(!Number.isFinite(basisOrthogonality)||basisOrthogonality>tol||projectedAsymmetry>tol)throw new RangeError('unresolved Krylov basis')
 // Use the existing parent eigensolver, without copying/reimplementing it.
 const e=symmetricEigen(H),ritz=e.values,QY=ritz.map((_,j)=>Array.from({length:n},(_,i)=>dot(Q.map(q=>q[i]),e.vectors.map(r=>r[j]))))
 const ritzOrthogonality=orth(QY)
 if(!Number.isFinite(ritzOrthogonality)||ritzOrthogonality>tol)throw new RangeError('unresolved Ritz vectors')
 const residualNormsScaled=QY.map((q,j)=>norm(S.map((row,i)=>dot(row,q,-ritz[j],q[i])))),ritzVectorNorms=QY.map(norm)
 const values=ritz.map(x=>x*scale),spectralNeighborhoodScaled=residualNormsScaled.map((x,i)=>x/ritzVectorNorms[i])
 if(values.some((x,i)=>!Number.isFinite(x)||(ritz[i]!==0&&Math.abs(x)<2**-1022))||spectralNeighborhoodScaled.some(x=>!Number.isFinite(x)))throw new RangeError('unresolved physical Ritz value')
 return {scale,basisDimension:m,basis:Q[0].map((_,i)=>Q.map(q=>q[i])),projected:H,betas,terminalBeta,breakdownThreshold,stopReason,basisOrthogonality,projectedAsymmetry,tridiagonalDefect,
  values,valuesScaled:ritz,ritzVectors:QY[0].map((_,i)=>QY.map(q=>q[i])),ritzOrthogonality,ritzVectorNorms,residualNormsScaled,spectralNeighborhoodScaled}
}
