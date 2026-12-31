// Bounded ordinary/associated Legendre, complex spherical harmonics and Gauss rule.
const MAX=16,PI=Math.PI,POLE_SINE=2**-60;
function order(l){if(!Number.isInteger(l)||l<0||l>MAX)throw new RangeError('order 0..16');return l;}
function degree(l,m){if(!Number.isInteger(m)||Math.abs(m)>l)throw new RangeError('azimuthal order');return m;}
function real(x,a,b){if(typeof x!=='number'||!Number.isFinite(x)||x<a||x>b)throw new RangeError('bounded finite real');return x;}
function choose(n,k){if(k<0||k>n)return 0n;k=Math.min(k,n-k);let c=1n;for(let j=1;j<=k;j++)c=c*BigInt(n-j+1)/BigInt(j);return c;}
export function legendreCoefficients(l){
 l=order(l);const c=Array(l+1).fill(0n);
 for(let k=0;k<=Math.floor(l/2);k++)c[l-2*k]=(k%2?-1n:1n)*choose(l,k)*choose(2*l-2*k,l);
 return {numerators:c.map(String),denominator:String(1n<<BigInt(l))};
}
function jets(l,x){
 if(l===0)return [1,0,0];let a=[1,0,0],b=[x,1,0];
 for(let k=1;k<l;k++){const c=[((2*k+1)*x*b[0]-k*a[0])/(k+1),((2*k+1)*(b[0]+x*b[1])-k*a[1])/(k+1),((2*k+1)*(2*b[1]+x*b[2])-k*a[2])/(k+1)];a=b;b=c;}
 return b;
}
export function legendreJet(l,x){
 l=order(l);x=real(x,-1,1);const [value,derivative,secondDerivative]=jets(l,x);
 return {value,derivative,secondDerivative};
}
// Associated Legendre and derivative with respect to polar angle, using c=cos θ,s=sin θ.
function assoc(l,m,c,s){
 let p=1,dp=0;
 for(let k=1;k<=m;k++){const v=-(2*k-1)*s*p,d=-(2*k-1)*(c*p+s*dp);p=v;dp=d;}
 if(l===m)return [p,dp];
 let a=p,da=dp,b=(2*m+1)*c*p,db=(2*m+1)*(-s*p+c*dp);
 for(let k=m+1;k<l;k++){
  const q=((2*k+1)*c*b-(k+m)*a)/(k-m+1),dq=((2*k+1)*(-s*b+c*db)-(k+m)*da)/(k-m+1);
  a=b;da=db;b=q;db=dq;
 }
 return [b,db];
}
function factorialRatio(l,m){let r=1;for(let k=l-m+1;k<=l+m;k++)r/=k;return r;}
export function associatedLegendre(l,m,x){
 l=order(l);m=degree(l,m);x=real(x,-1,1);const k=Math.abs(m),s=Math.sqrt((1-x)*(1+x));
 const [p,d]=assoc(l,k,x,s),f=m<0?(k%2?-1:1)*factorialRatio(l,k):1;
 return {value:f*p,polarDerivative:f*d};
}
function phase(k,phi){
 // These exact binary64 tokens are designated cardinal angle presets.
 for(let j=-4;j<=4;j++)if(phi===j*PI/2){const i=((k*j)%4+4)%4;return [[1,0],[0,1],[-1,0],[0,-1]][i];}
 return [Math.cos(k*phi),Math.sin(k*phi)];
}
export function sphericalHarmonic(l,m,theta,phi){
 l=order(l);m=degree(l,m);theta=real(theta,0,PI);phi=real(phi,-2*PI,2*PI);
 const k=Math.abs(m),pole=theta===0||theta===PI,c=theta===0?1:theta===PI?-1:Math.cos(theta),s=pole?0:Math.sin(theta);
 if(k>0&&!pole&&s<POLE_SINE)throw new RangeError('nonzero polar sine below supported range');
 const [p,d]=assoc(l,k,c,s),normalization=Math.sqrt(((2*l+1)/(4*PI))*factorialRatio(l,k)),sign=m<0&&k%2?-1:1;
 const a=sign*normalization*p,da=sign*normalization*d,[u,v]=phase(m,phi),z=[a*u,a*v],dTheta=[da*u,da*v],dPhi=[-m*z[1],m*z[0]],power=a*a;
 return {value:z,thetaDerivative:dTheta,phiDerivative:dPhi,amplitude:a,normalization,absSquared:power===0&&a!==0?null:power,logAbsSquared:a===0?null:2*Math.log(Math.abs(a))};
}
// Interlacing brackets from preceding polynomial, bisection; machine-sign checks,
// not rigorously outward rounded interval certificates.
function roots(n){
 let previous=[];
 for(let k=1;k<=n;k++){
  const edges=[-1,...previous,1],r=[];
  for(let j=0;j<k;j++){
   let a=edges[j],b=edges[j+1],fa=jets(k,a)[0],fb=jets(k,b)[0];
   if(!(fa*fb<0))throw new Error('interlacing bracket unresolved');
   for(let it=0;it<80;it++){
    const c=a+(b-a)/2;if(c===a||c===b)break;
    const f=jets(k,c)[0];if(f===0){a=c;b=c;fa=0;fb=0;break;}
    if((f<0)===(fa<0)){a=c;fa=f;}else{b=c;fb=f;}
   }
   r.push(Math.abs(fa)<=Math.abs(fb)?a:b);
  }
  // Use computed positive side; preserve exact symmetry and odd center.
  for(let j=0;j<Math.floor(k/2);j++)r[j]=-r[k-1-j];
  if(k%2)r[(k-1)/2]=0;
  previous=r;
 }
 return previous;
}
export function gaussLegendre(n){
 n=order(n);if(n===0)throw new RangeError('quadrature order 1..16');
 const nodes=roots(n),weights=nodes.map(x=>{const d=jets(n,x)[1];return 2/((1-x)*(1+x)*d*d);});
 let rootResidualMax=0,momentResidualMax=0;for(const x of nodes)rootResidualMax=Math.max(rootResidualMax,Math.abs(jets(n,x)[0]));
 const moments=Array.from({length:2*n},(_,k)=>nodes.reduce((s,x,j)=>s+weights[j]*x**k,0));
 moments.forEach((v,k)=>{momentResidualMax=Math.max(momentResidualMax,Math.abs(v-(k%2?0:2/(k+1))));});
 if(nodes.some((x,j)=>!(x>-1&&x<1)||(j>0&&x<=nodes[j-1]))||weights.some(w=>!(w>0))||rootResidualMax>2e-13||momentResidualMax>2e-12)throw new Error('quadrature numerical certificate unresolved');
 return {nodes,weights,theoreticalDegree:2*n-1,rootResidualMax,momentResidualMax,weightSum:moments[0],certificateValid:true};
}
