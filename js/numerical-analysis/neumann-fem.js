// Exact uniform P1 FEM for affine nodal source on [0,1]; outward derivative data.
const sum=a=>a.reduce((s,x)=>s+x,0n)
function integer(x){if(!Number.isSafeInteger(x)||Math.abs(x)>1000)throw new RangeError('bounded integer');return BigInt(x)}
function vec(a,lo,hi){if(!Array.isArray(a)||a.length<lo||a.length>hi)throw new RangeError('bounded shape');return Array.from(a,integer)}
function gcd(a,b){if(a<0n)a=-a;while(b!==0n)[a,b]=[b,a%b];return a}
function rat(a,b=1n){const g=gcd(a,b);a/=g;b/=g;return b===1n?String(a):a+'/'+b}
function meanNumer(U){return U[0]+U.at(-1)+2n*sum(U.slice(1,-1))}
function residual(S,B){return B.map((b,i)=>(i===0?-S[0]:i===S.length?S.at(-1):S[i-1]-S[i])-b)}
function check(x){if(!x)throw new Error('internal FEM certificate failure')}
export function neumannFem1D(force,mode,left,right,trial=null){
 const f=vec(force,2,33),n=f.length-1,N=BigInt(n),l=integer(left),r=integer(right)
 if(!['NN','DN','ND'].includes(mode))throw new RangeError('NN, DN, or ND mode required')
 const leftN=mode[0]==='N',rightN=mode[1]==='N',nn=leftN&&rightN
 const t=trial===null?null:vec(trial,n+1,n+1)
 if(t!==null&&(!leftN&&t[0]!==l||!rightN&&t[n]!==r))throw new RangeError('trial violates Dirichlet value')
 const Bden=6n*N,D=12n*N**3n,Eden=72n*N**4n
 const F=Array(n+1).fill(0n),elementLoads=[]
 for(let i=0;i<n;i++){const a=2n*f[i]+f[i+1],b=f[i]+2n*f[i+1];F[i]+=a;F[i+1]+=b;elementLoads.push([rat(a,Bden),rat(b,Bden)])}
 const Q=Array(n+1).fill(0n);if(leftN)Q[0]=Bden*l;if(rightN)Q[n]=Bden*r
 const B=F.map((x,i)=>x+Q[i]),compat=nn?sum(B):null
 const assembly={mode,elementLoads,stiffnessDiagonal:F.map((_,i)=>String(i===0||i===n?N:2n*N)),stiffnessOffDiagonal:Array(n).fill(String(-N)),
  sourceLoads:F.map(x=>rat(x,Bden)),boundaryLoads:Q.map(x=>rat(x,Bden)),loads:B.map(x=>rat(x,Bden)),
  sourceIntegral:rat(sum(F),Bden),compatibilityResidual:nn?rat(compat,Bden):null,constantNullspace:nn}
 if(nn&&compat!==0n)return {...assembly,compatible:false,solution:null}
 const S=Array(n).fill(0n)
 if(leftN){let s=0n;for(let i=0;i<n;i++){s-=B[i];S[i]=s}}
 else{let s=0n;for(let i=n-1;i>=0;i--){s+=B[i+1];S[i]=s}}
 const W=[0n];for(const s of S)W.push(W.at(-1)+s)
 const offset=nn?-meanNumer(W):!leftN?D*l:D*r-2n*N*W[n]
 const U=W.map(w=>2n*N*w+offset),R=residual(S,B)
 check(R.every((v,i)=>!leftN&&i===0||!rightN&&i===n||v===0n))
 check(nn?meanNumer(U)===0n:!leftN?U[0]===D*l:U[n]===D*r)
 const strain=N*sum(S.map(x=>x*x)),work=sum(B.map((b,i)=>b*U[i])),energy=strain-work
 const P=S.map((s,i)=>s+2n*f[i]+f[i+1]);P.push(S.at(-1)-f[n-1]-2n*f[n])
 for(let i=0;i<n;i++)check(P[i]-(3n*(f[i]+f[i+1]))===P[i+1])
 check(!leftN||P[0]===-Bden*l);check(!rightN||P[n]===Bden*r)
 const err=sum(S.map((_,i)=>4n*f[i]**2n+7n*f[i]*f[i+1]+4n*f[i+1]**2n)),delta=sum(S.map((_,i)=>f[i]+f[i+1]))
 check(err>=0n)
 const cells=S.map((_,i)=>[rat(U[i],D),rat(P[i],6n*N**2n),rat(-f[i],2n*N**2n),rat(f[i]-f[i+1],6n*N**2n)])
 let T=null
 if(t!==null){
  const TS=t.slice(1).map((v,i)=>6n*N**2n*(v-t[i])),TE=N*sum(TS.map(x=>x*x))-D*sum(B.map((b,i)=>b*t[i]))
  const variation=N*sum(TS.map((x,i)=>(x-S[i])**2n))
  check(TE-energy===variation)
  T={energy:rat(TE,Eden),energyGap:rat(TE-energy,Eden),variationEnergy:rat(variation,Eden),mean:rat(meanNumer(t),2n*N),weakResidual:residual(TS,B).map(x=>rat(x,Bden))}
 }
 return {...assembly,compatible:true,solution:{values:U.map(x=>rat(x,D)),slopes:S.map(x=>rat(x,Bden)),weakResidual:R.map(x=>rat(x,Bden)),
  mean:rat(meanNumer(U),2n*N*D),strainEnergy:rat(strain,Eden),work:rat(work,Eden),energy:rat(energy,Eden),
  referenceCells:cells,referenceDerivatives:P.map(x=>rat(x,Bden)),referenceMean:rat(meanNumer(U)+N*delta,2n*N*D),
  meanZeroReferenceShift:nn?rat(-delta,24n*N**3n):null,derivativeErrorSquared:rat(err,180n*N**3n),
  referenceEnergyPrediction:rat(5n*energy-N*err,360n*N**4n),trial:T}}
}
