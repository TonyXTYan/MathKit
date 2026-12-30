// Bounded exact P1 finite elements. All arithmetic after validation uses BigInt.
const sum=x=>x.reduce((s,v)=>s+v,0n);
function integer(x,limit){if(!Number.isSafeInteger(x)||Math.abs(x)>limit)throw new RangeError('bounded integer');return BigInt(x);}
function vec(a,min,max,limit){if(!Array.isArray(a)||a.length<min||a.length>max)throw new RangeError('shape');return Array.from(a,x=>integer(x,limit));}
function gcd(a,b){if(a<0n)a=-a;while(b!==0n){[a,b]=[b,a%b];}return a;}
function rat(a,b=1n){const g=gcd(a,b);a/=g;b/=g;return b===1n?String(a):a+'/'+b;}
function residual(h,F,S,D,q){const n=h.length;return F.map((f,i)=>(i===0?-S[0]:i===n?S[n-1]-D*q:S[i-1]-S[i])-D/12n*f);}
function energy(h,F,S,U,D,q){return sum(h.map((v,i)=>v*S[i]*S[i]))-D/6n*sum(F.map((f,i)=>f*U[i]))-2n*D*q*U.at(-1);}
/** -u''=a+b x+c x²; right kind is 'dirichlet' (value) or 'flux' (u'(right)). */
export function poissonFem1D(mesh,force,left,right,kind='dirichlet',trial=null){
 const x=vec(mesh,2,17,8),f=vec(force,3,3,8),l=integer(left,16),r=integer(right,16);
 if(kind!=='dirichlet'&&kind!=='flux')throw new RangeError('right boundary kind');
 const h=x.slice(1).map((v,i)=>v-x[i]);if(h.some(v=>v<=0n))throw new RangeError('strictly increasing mesh');
 const n=h.length,L=sum(h),F=Array(n+1).fill(0n),elementLoads=[];
 for(let i=0;i<n;i++){
  const a=f[0]+f[1]*x[i]+f[2]*x[i]*x[i],b=h[i]*(f[1]+2n*f[2]*x[i]),c=f[2]*h[i]*h[i];
  const A=h[i]*(6n*a+2n*b+c),B=h[i]*(6n*a+4n*b+3n*c);
  F[i]+=A;F[i+1]+=B;elementLoads.push([rat(A,12n),rat(B,12n)]);
 }
 const P=[0n];for(let i=1;i<n;i++)P.push(P.at(-1)+F[i]);
 const dir=kind==='dirichlet',D=dir?12n*L:12n,q=dir?0n:r;
 const S0=dir?12n*(r-l)+sum(h.map((v,i)=>v*P[i])):F[n]+12n*r+P.at(-1);
 const S=P.map(v=>S0-(dir?L:1n)*v),U=[D*l];
 for(let i=0;i<n;i++)U.push(U.at(-1)+h[i]*S[i]);
 const E=energy(h,F,S,U,D,q),R=residual(h,F,S,D,q);
 let T=null;
 if(trial!==null){
   const t=vec(trial,n+1,n+1,16);if(t[0]!==l||(dir&&t[n]!==r))throw new RangeError('trial violates fixed boundary');
   const prod=h.reduce((a,b)=>a*b,1n),DT=D*prod,UT=t.map(v=>v*DT),ST=h.map((v,i)=>(UT[i+1]-UT[i])/v);
   const ET=energy(h,F,ST,UT,DT,q),gap=ET-E*prod*prod,variation=sum(h.map((v,i)=>v*(ST[i]-S[i]*prod)**2n));
   if(gap!==variation)throw new Error('energy certificate mismatch');
   T={energy:rat(ET,2n*DT*DT),gap:rat(gap,2n*DT*DT),variationEnergy:rat(variation,2n*DT*DT),weakResidual:residual(h,F,ST,DT,q).map(v=>rat(v,DT))};
 }
 return {elementStiffness:h.map(v=>rat(1n,v)),elementLoads,stiffnessDiagonal:F.map((_,i)=>i===0?rat(1n,h[0]):i===n?rat(1n,h[n-1]):rat(h[i-1]+h[i],h[i-1]*h[i])),
   stiffnessOffDiagonal:h.map(v=>rat(-1n,v)),loads:F.map(v=>rat(v,12n)),values:U.map(v=>rat(v,D)),slopes:S.map(v=>rat(v,D)),
   weakResidual:R.map(v=>rat(v,D)),energy:rat(E,2n*D*D),trial:T};
}
