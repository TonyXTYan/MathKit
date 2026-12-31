// Bounded integer cylindrical Bessel J, differentiated series/integral and root brackets.
const MAX=16,MIN_X=2**-50,MAX_X=40,TERMS=96,PI=Math.PI,EPS=Number.EPSILON;
function integer(x,a,b){if(!Number.isInteger(x)||x<a||x>b)throw new RangeError('bounded integer');return x;}
function argument(x){if(typeof x!=='number'||!Number.isFinite(x)||Math.abs(x)>MAX_X||(x!==0&&Math.abs(x)<MIN_X))throw new RangeError('bounded real argument: zero or 2^-50 ≤ |x| ≤ 40');return x;}
function sign(n){return n%2===0?1:-1;}
function newSum(){return {s:0,c:0,m:0};}
function add(a,x){const t=a.s+x;a.c+=Math.abs(a.s)>=Math.abs(x)?(a.s-t)+x:(x-t)+a.s;a.s=t;a.m+=Math.abs(x);}
const value=a=>a.s+a.c;
function factorial(n){let f=1n;for(let i=2;i<=n;i++)f*=BigInt(i);return f;}
function logFact(n){let f=0;for(let i=2;i<=n;i++)f+=Math.log(i);return f;}
export function besselSeriesCoefficients(n,terms){
 n=integer(n,-MAX,MAX);terms=integer(terms,1,12);const k=Math.abs(n),leadingNumerator=n<0?sign(k):1,leadingDenominator=(1n<<BigInt(k))*factorial(k);let d=1n;
 const coefficients=[];for(let j=0;j<terms;j++){if(j>0)d*=4n*BigInt(j)*BigInt(k+j);coefficients.push([String(sign(j)),String(d)]);}
 return {order:n,leadingNumerator:String(leadingNumerator),leadingDenominator:String(leadingDenominator),coefficients};
}
function series(n,x){
 let lead=1;for(let j=1;j<=n;j++)lead*=x/(2*j);
 const a=[newSum(),newSum(),newSum()],factor=[lead,lead/x,lead/(x*x)];let t=1;
 for(let k=0;k<=TERMS;k++){
  const p=n+2*k;add(a[0],t);add(a[1],p*t);add(a[2],p*(p-1)*t);
  t*=-(x*x)/(4*(k+1)*(n+k+1));
 }
 const z=a.map((s,j)=>factor[j]*value(s)),mass=a.map((s,j)=>factor[j]*s.m);
 // Analytic omitted-series magnitude bound in log units, evaluated numerically,
 // not an outward-rounded bound on floating computation.
 const K=TERMS+1,p=n+2*K,logTerm=p*Math.log(x/2)-logFact(K)-logFact(n+K),ratio=2*x*x/(4*(K+1)*(n+K+1));
 const tailLogs=[logTerm,logTerm+Math.log(p)-Math.log(x),logTerm+Math.log(p*(p-1))-2*Math.log(x)].map(v=>v-Math.log1p(-ratio));
 return {z,method:'series',absoluteRoundoffIndicators:mass.map(m=>64*EPS*m),analyticTailLogBounds:tailLogs,comparison:null,terms:TERMS+1,samples:0};
}
function rule(n,x,N){
 const a=[newSum(),newSum(),newSum()];
 for(let j=0;j<N;j++){
  const theta=2*PI*j/N,s=j===0||j===N/2?0:j===N/4?1:j===3*N/4?-1:Math.sin(theta),p=n*theta-x*s,c=Math.cos(p),u=Math.sin(p);
  add(a[0],c);add(a[1],s*u);add(a[2],-s*s*c);
 }
 return {z:a.map(v=>value(v)/N),mass:a.map(v=>v.m/N)};
}
function integral(n,x){
 const a=rule(n,x,256),b=rule(n,x,128),L=256-n-2;
 const logAlias=Math.log(2)+L*Math.log(x/2)-logFact(L)+x*x/(4*(L+1))-Math.log1p(-x/(2*(L+1)));
 return {z:a.z,method:'periodic-quadrature',absoluteRoundoffIndicators:a.mass.map(m=>64*EPS*(1+n+x)*m),analyticTailLogBounds:[logAlias,logAlias,logAlias],comparison:a.z.map((v,j)=>Math.abs(v-b.z[j])),terms:0,samples:256};
}
export function besselJJet(n,x){
 n=integer(n,-MAX,MAX);x=argument(x);const k=Math.abs(n),s=n<0?sign(k):1;
 if(x===0){const z=[k===0?1:0,k===1?.5:0,k===0?-.5:k===2?.25:0].map(v=>s*v);
  return {value:z[0],derivative:z[1],secondDerivative:z[2],method:'origin',absoluteRoundoffIndicators:[0,0,0],analyticTailLogBounds:null,comparison:null,relativeResolved:[z[0]!==0,z[1]!==0,z[2]!==0],terms:0,samples:0};}
 const a=Math.abs(x),r=a<=Math.max(6,k/2+4)?series(k,a):integral(k,a),p=x<0?sign(k):1,z=r.z.map((v,j)=>s*p*(x<0&&j===1?-1:1)*v);
 if(z.some(v=>!Number.isFinite(v)))throw new Error('Bessel numerical result unresolved');
 return {value:z[0],derivative:z[1],secondDerivative:z[2],method:r.method,absoluteRoundoffIndicators:r.absoluteRoundoffIndicators,analyticTailLogBounds:r.analyticTailLogBounds,comparison:r.comparison,relativeResolved:z.map((v,j)=>Math.abs(v)>100*r.absoluteRoundoffIndicators[j]),terms:r.terms,samples:r.samples};
}
export function besselPositiveZeros(n,count){
 n=integer(n,-MAX,MAX);count=integer(count,1,3);const modes=[];let prev=.25,last=besselJJet(n,prev).value;
 for(let x=.5;x<=MAX_X&&modes.length<count;x+=.25){
  const fx=besselJJet(n,x).value;if(fx===0)continue;
  if(last!==0&&(last<0)!==(fx<0)){
   const scanBracket=[prev,x],scanValues=[last,fx];let a=prev,b=x,fa=last,fb=fx,iterations=0,hit=null;
   for(;iterations<80;iterations++){
    const c=a+(b-a)/2;if(c===a||c===b)break;
    const f=besselJJet(n,c).value;if(f===0){hit=c;break;}
    if((f<0)===(fa<0)){a=c;fa=f;}else{b=c;fb=f;}
   }
   const root=hit!==null?hit:Math.abs(fa)<=Math.abs(fb)?a:b,v=besselJJet(n,root);
   if(!(fa*fb<0)||Math.abs(v.value)>2e-12||!(root>0&&root<=MAX_X))throw new Error('root bracket numerical certificate unresolved');
   modes.push({root,value:v.value,derivative:v.derivative,scanBracket,scanValues,refinedBracket:[a,b],refinedValues:[fa,fb],iterations,radialNormAtRootEstimate:.5*v.derivative*v.derivative,certificateValid:true});
  }
  prev=x;last=fx;
 }
 return {status:modes.length===count?'complete-scan':'partial-scan',requested:count,scanStep:.25,scanLimit:MAX_X,modes};
}
