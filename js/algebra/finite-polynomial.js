// Exact bounded polynomial arithmetic over a stated prime field F_p.
const primes=[2,3,5,7,11,13,17,19,23,29,31],cap=12,N=(cap+1)*(cap+2)/2,maxBasis=8;
const mon=Array.from({length:cap+1},(_,d)=>Array.from({length:d+1},(_,x)=>[x,d-x])).flat();
function integer(x,lo,hi){if(!Number.isSafeInteger(x)||x<lo||x>hi)throw new RangeError('bounded integer');return x===0?0:x;}
function prime(p){integer(p,2,31);if(!primes.includes(p))throw new RangeError('supported prime');return p;}
function list(a,lo,hi){if(!Array.isArray(a)||a.length<lo||a.length>hi)throw new RangeError('shape');return Array.from(a);}
const mod=(a,p)=>((a%p)+p)%p,zero=()=>Array(N).fill(0),idx=(x,y)=>{const d=x+y;if(d>cap)throw new RangeError('resource cap: total degree');return d*(d+1)/2+x;};
function inv(a,p){a=mod(a,p);for(let i=1;i<p;i++)if(mod(a*i,p)===1)return i;throw new RangeError('noninvertible coefficient');}
function parse(a,p){const r=zero();for(const t of list(a,0,32)){const [x,y,c]=list(t,3,3).map((z,i)=>integer(z,i===2?1-p:0,i===2?p-1:6));if(x+y>6)throw new RangeError('input total degree');const j=idx(x,y);r[j]=mod(r[j]+c,p);}return r;}
const terms=a=>{const r=[];for(let i=N-1;i>=0;i--)if(a[i])r.push([...mon[i],a[i]]);return r;};
const lead=a=>{for(let i=N-1;i>=0;i--)if(a[i])return i;return -1;},same=(a,b)=>a.every((x,i)=>x===b[i]);
function addShift(a,b,x,y,c,p){for(let i=0;i<N;i++)if(b[i]){const [u,v]=mon[i],j=idx(x+u,y+v);a[j]=mod(a[j]+c*b[i],p);}}
const scale=(a,c,p)=>a.map(x=>mod(c*x,p));
function divide(f,basis,p){
 if(basis.some(g=>lead(g)<0))throw new RangeError('zero divisor polynomial');
 const h=f.slice(),r=zero(),q=basis.map(zero);let steps=0,k;
 while((k=lead(h))>=0){
  const [x,y]=mon[k],c=h[k];let used=false;
  for(let j=0;j<basis.length;j++){const g=basis[j],l=lead(g),[u,v]=mon[l];
   if(u<=x&&v<=y){const s=mod(c*inv(g[l],p),p),i=idx(x-u,y-v);q[j][i]=mod(q[j][i]+s,p);addShift(h,g,x-u,y-v,-s,p);used=true;break;}
  }
  if(!used){r[k]=c;h[k]=0;}
  if(lead(h)>=k||++steps>N)throw new Error('leading decrease certificate');
 }
 const check=r.slice();for(let j=0;j<q.length;j++)for(let i=0;i<N;i++)if(q[j][i])addShift(check,basis[j],mon[i][0],mon[i][1],q[j][i],p);
 if(!same(check,f)||terms(r).some(([x,y])=>basis.some(g=>{const[u,v]=mon[lead(g)];return u<=x&&v<=y;})))throw new Error('division certificate');
 return {q,r,steps};
}
function divResult(d){return {quotients:d.q.map(terms),remainder:terms(d.r),steps:d.steps};}
/** Ordered exact bivariate division under graded lexicographic x>y. */
export function polynomialDivision(characteristic,dividend,divisors){
 const p=prime(characteristic),f=parse(dividend,p),g=list(divisors,1,6).map(a=>parse(a,p)),d=divide(f,g,p);
 return {normalizedDividend:terms(f),normalizedDivisors:g.map(terms),...divResult(d)};
}
function sPoly(a,b,p){const [x,y]=mon[lead(a)],[u,v]=mon[lead(b)],X=Math.max(x,u),Y=Math.max(y,v);idx(X,Y);
 const s=zero();addShift(s,a,X-x,Y-y,inv(a[lead(a)],p),p);addShift(s,b,X-u,Y-v,-inv(b[lead(b)],p),p);return s;}
/** Bounded Buchberger completion with an explicit construction DAG and final pair certificates. */
export function buchbergerCertificate(characteristic,generators,target){
 const p=prime(characteristic),f=parse(target,p),initial=list(generators,1,4).map(a=>parse(a,p));
 if(initial.some(a=>lead(a)<0))throw new RangeError('zero generator polynomial');
 const initialScales=initial.map(a=>inv(a[lead(a)],p)),basis=initial.map((a,i)=>scale(a,initialScales[i],p)),queue=[],construction=[];
 for(let j=0;j<basis.length;j++)for(let i=0;i<j;i++)queue.push([i,j]);
 for(let next=0;next<queue.length;next++){const [i,j]=queue[next],s=sPoly(basis[i],basis[j],p),d=divide(s,basis,p);
  if(lead(d.r)>=0){if(basis.length>=maxBasis)throw new RangeError('resource cap: basis size');const factor=inv(d.r[lead(d.r)],p),addedIndex=basis.length;
   construction.push({pair:[i,j],sPolynomial:terms(s),...divResult(d),scaleFactor:factor,addedIndex});
   basis.push(scale(d.r,factor,p));for(let a=0;a<addedIndex;a++)queue.push([a,addedIndex]);
  }
 }
 const pairs=[];for(let j=0;j<basis.length;j++)for(let i=0;i<j;i++){const s=sPoly(basis[i],basis[j],p),d=divide(s,basis,p);if(lead(d.r)>=0)throw new Error('Buchberger certificate');pairs.push({pair:[i,j],sPolynomial:terms(s),...divResult(d)});}
 const d=divide(f,basis,p);
 return {normalizedGenerators:initial.map(terms),initialScales,basis:basis.map(terms),construction,pairs,normalizedTarget:terms(f),targetQuotients:d.q.map(terms),targetRemainder:terms(d.r),targetSteps:d.steps,member:lead(d.r)<0};
}
/** F_p[t]/(t²+u t+v) with root-free quadratic, coefficients [v,u]. */
export function quadraticExtension(characteristic,modulus,left,right){
 const p=prime(characteristic),read=a=>list(a,2,2).map(x=>mod(integer(x,1-p,p-1),p));
 const [v,u]=read(modulus),a=read(left),b=read(right);
 for(let x=0;x<p;x++)if(mod(x*x+u*x+v,p)===0)throw new RangeError('reducible quadratic');
 const mul=([a,b],[c,d])=>[mod(a*c-v*b*d,p),mod(a*d+b*c-u*b*d,p)];
 const conjugate=([a,b])=>[mod(a-u*b,p),mod(-b,p)],norm=([a,b])=>mod(a*a-u*a*b+v*b*b,p),trace=([a,b])=>mod(2*a-u*b,p);
 const inverse=x=>{if(x.every(z=>z===0))return null;const z=inv(norm(x),p),r=conjugate(x).map(w=>mod(z*w,p));if(!same(mul(x,r),[1,0]))throw new Error('field inverse certificate');return r;};
 const power=(x,k)=>{let r=[1,0];while(k){if(k%2)r=mul(r,x);x=mul(x,x);k=Math.floor(k/2);}return r;};
 const product=mul(a,b),ca=conjugate(a),cb=conjugate(b),fa=power(a,p),fb=power(b,p),na=norm(a),nb=norm(b),np=norm(product);
 if(!same(ca,fa)||!same(cb,fb)||np!==mod(na*nb,p)||!same(mul(a,ca),[na,0])||!same(mul(b,cb),[nb,0]))throw new Error('quadratic field certificate');
 return {modulus:[v,u,1],left:a,right:b,sum:a.map((x,i)=>mod(x+b[i],p)),product,leftConjugate:ca,rightConjugate:cb,leftFrobenius:fa,rightFrobenius:fb,traces:[trace(a),trace(b)],norms:[na,nb,np],leftInverse:inverse(a),rightInverse:inverse(b)};
}
