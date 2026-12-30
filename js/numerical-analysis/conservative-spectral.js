// Bounded exact finite-volume and modal algebra; separate analytic layer reference.
function int(x,lo,hi){if(!Number.isSafeInteger(x)||x<lo||x>hi)throw new RangeError('bounded integer');return x;}
function arr(a,lo,hi){if(!Array.isArray(a)||a.length<lo||a.length>hi)throw new RangeError('shape');return Array.from(a);}
const abs=x=>x<0n?-x:x,sum=a=>a.reduce((s,x)=>s+x,0n);
function rat(x,y=1n){let a=abs(x),b=y;while(b!==0n)[a,b]=[b,a%b];x/=a;y/=a;return y===1n?String(x):x+'/'+y;}
function tv(a){return sum(a.map((x,i)=>abs(x-a[(i+1)%a.length])));}
/** Periodic one-step Rusanov Burgers. State u_i=n_i/scale, lambda=p/q. */
export function burgersRusanovStep(numerators,scale,p,q){
 const s=BigInt(int(scale,1,64)),l=BigInt(int(p,0,64)),d=BigInt(int(q,1,64));
 const a=arr(numerators,2,128).map(x=>BigInt(int(x,-8*scale,8*scale)));
 const M=a.reduce((m,x)=>m>abs(x)?m:abs(x),0n);
 if(l*M>d*s)throw new RangeError('CFL lambda M exceeds one');
 const Q=a.map((x,i)=>{const y=a[(i+1)%a.length];return x*x+y*y-2n*M*(y-x);});
 const D=4n*d*s*s,U=a.map((x,i)=>4n*d*s*x-l*(Q[i]-Q[(i+a.length-1)%a.length]));
 if(sum(U)*s!==sum(a)*D||U.some(x=>abs(x)*s>M*D))throw new Error('exact conservation/range certificate');
 return {maxSpeed:rat(M,s),courant:rat(l*M,d*s),fluxes:Q.map(x=>rat(x,4n*s*s)),next:U.map(x=>rat(x,D)),
 massBefore:rat(sum(a),s),massAfter:rat(sum(U),D),entropyBefore:rat(sum(a.map(x=>x*x)),2n*s*s),entropyAfter:rat(sum(U.map(x=>x*x)),2n*D*D),
 totalVariationBefore:rat(tv(a),s),totalVariationAfter:rat(tv(U),D)};
}
/** Complex finite Fourier modal product from -K..K, exact grid aliases. */
export function spectralProductAlias(a,b,grid){
 const left=arr(a,1,17),right=arr(b,left.length,left.length),K=(left.length-1)/2;
 if(!Number.isInteger(K))throw new RangeError('odd modal length');
 const N=int(grid,2*K+1,64);
 const clean=v=>arr(v,2,2).map(x=>int(x,-16,16));
 const A=left.map(clean),B=right.map(clean),full=Array.from({length:4*K+1},()=>[0,0]);
 for(let i=0;i<A.length;i++)for(let j=0;j<B.length;j++){const [x,y]=A[i],[u,v]=B[j];full[i+j][0]+=x*u-y*v;full[i+j][1]+=x*v+y*u;}
 const retained=full.slice(K,3*K+1).map(z=>z.slice()),aliased=retained.map(z=>z.slice());let collisions=0;
 for(let k=-K;k<=K;k++)for(let m=-2*K;m<=2*K;m++)if(m!==k&&(m-k)%N===0){aliased[k+K][0]+=full[m+2*K][0];aliased[k+K][1]+=full[m+2*K][1];collisions++;}
 const difference=aliased.map((z,i)=>z.map((v,j)=>v-retained[i][j]));
 return {band:K,grid:N,full,retained,aliased,difference,collisionCount:collisions,safePadding:N>3*K,aliasFree:difference.every(z=>z.every(x=>x===0))};
}
/** epsilon u''-u'=0, u(0)=0, u(1)=1. eps=p/q, n equal cells. */
export function boundaryLayerProfile(p,q,n){
 int(q,1,1024);int(p,1,q);int(n,2,4096);
 const den=-Math.expm1(-q/p);
 const samples=Array.from({length:n+1},(_,i)=>i===0?0:i===n?1:Math.exp(-((n-i)*q)/(n*p))*(-Math.expm1(-(i*q)/(n*p)))/den);
 return {epsilon:rat(BigInt(p),BigInt(q)),layerStart:rat(BigInt(q-p),BigInt(q)),cellsPerLayer:rat(BigInt(n*p),BigInt(q)),fullCells:Math.floor(n*p/q),samples};
}
