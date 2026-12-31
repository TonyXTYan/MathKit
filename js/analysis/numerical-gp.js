// Bounded normalized covariance/Cholesky reference, no added jitter.
const EPS=Number.EPSILON,MINVAR=1e-100,MAXVAR=1e100;
function real(x,lo,hi){if(!Number.isFinite(x)||x<lo||x>hi)throw new RangeError('real domain');return x;}
function points(a,kind,d=null){if(!Array.isArray(a)||a.length<1||a.length>32)throw new RangeError('point count');const q=Array.from(a,r=>{if(!Array.isArray(r)||r.length<1||r.length>4)throw new RangeError('coordinate shape');return Array.from(r,v=>{v=real(v,kind==='linear'?-1:-1e6,kind==='linear'?1:1e6);if(kind==='linear'&&v!==0&&Math.abs(v)<2**-200)throw new RangeError('feature magnitude under resolution');return v;});});d=d??q[0].length;if(q.some(r=>r.length!==d))throw new RangeError('coordinate dimension');return q;}
function model(kind,length,variance){if(!['rbf','matern12','matern32','linear'].includes(kind))throw new RangeError('kernel kind');length=real(length,1e-6,1e6);if(kind==='linear'&&length!==1)throw new RangeError('linear kernel length must be 1');return {kind,length,variance:real(variance,MINVAR,MAXVAR)};}
function sum(a){let e=[];for(const x of a){if(!Number.isFinite(x))throw new RangeError('arithmetic range');let q=x,out=[];for(const v of e){const t=q+v,b=t-q,l=(q-(t-b))+(v-b);if(l!==0)out.push(l);q=t;}if(q!==0)out.push(q);e=out;}return e.reduce((s,v)=>s+v,0);}
function product(a,b){const p=a*b;if(!Number.isFinite(p))throw new RangeError('arithmetic range');if(a===0||b===0)return [0,0];const split=x=>{const c=134217729*x,h=c-(c-x);return [h,x-h];};const[ah,al]=split(a),[bh,bl]=split(b);return [p,al*bl-(((p-ah*bh)-al*bh)-ah*bl)];}
function dot(a,b,offset=0,sign=1){let terms=[offset];for(let i=0;i<a.length;i++)terms.push(...product(a[i],sign*b[i]));return sum(terms);}
function k(a,b,m){if(m.kind==='linear')return dot(a,b);const d=Math.hypot(...a.map((x,i)=>(x-b[i])/m.length));if(m.kind==='rbf')return Math.exp(-.5*d*d);if(m.kind==='matern12')return Math.exp(-d);const r=Math.sqrt(3)*d;return Math.exp(Math.log1p(r)-r);}
function matrix(a,b,m){return a.map(x=>b.map(y=>k(x,y,m)));}
function scaleMatrix(a,v){return a.map(r=>r.map(x=>x*v));}
export function covarianceKernel(first,second,kind,length,variance=1){const m=model(kind,length,variance),a=points(first,kind),b=points(second,kind,a[0].length);return scaleMatrix(matrix(a,b,m),variance);}
function zeros(n,m){return Array.from({length:n},()=>Array(m).fill(0));}
function chol(A){const n=A.length,L=zeros(n,n),scale=Math.max(...A.map((r,i)=>r[i])),guard=64*n*EPS;let minPivot=Infinity;
 if(!(scale>0))return {resolved:false,reason:'nonpositive or unresolved pivot'};
 for(let i=0;i<n;i++)for(let j=0;j<=i;j++){const s=dot(L[i].slice(0,j),L[j].slice(0,j),A[i][j],-1);if(i===j){if(!(s>guard*scale))return {resolved:false,reason:'nonpositive or unresolved pivot'};minPivot=Math.min(minPivot,s);L[i][j]=Math.sqrt(s);}else L[i][j]=s/L[j][j];}
 let reconstructionResidual=0;for(let i=0;i<n;i++)for(let j=0;j<n;j++)reconstructionResidual=Math.max(reconstructionResidual,Math.abs(dot(L[i],L[j],A[i][j],-1))/scale);
 if(reconstructionResidual>guard)return {resolved:false,reason:'factor residual unresolved'};
 return {resolved:true,L,minPivotRelative:minPivot/scale,reconstructionResidual};
}
function forward(L,b){let x=[];for(let i=0;i<b.length;i++)x.push(dot(L[i].slice(0,i),x,b[i],-1)/L[i][i]);return x;}
function backward(L,b){let x=Array(b.length).fill(0);for(let i=b.length-1;i>=0;i--)x[i]=dot(x.slice(i+1),L.slice(i+1).map(r=>r[i]),b[i],-1)/L[i][i];return x;}
function norm(x){return Math.max(...x.map(Math.abs));}
function solveResidual(A,x,b){const den=Math.max(...A.map(r=>sum(r.map(Math.abs))))*norm(x)+norm(b);const num=Math.max(...A.map((r,i)=>Math.abs(dot(r,x,b[i],-1))));return den===0?0:num/den;}
function scaledValues(a,n,s){if(!Array.isArray(a)||a.length!==n)throw new RangeError('vector shape');return Array.from(a,x=>{x=real(x,-Number.MAX_VALUE,Number.MAX_VALUE);const v=x/s;real(v,-1e6,1e6);if(x!==0&&Math.abs(v)<2**-200)throw new RangeError('scaled vector magnitude under resolution');return v;});}
function prepare(train,y,test,kind,length,variance,noiseVariance){const m=model(kind,length,variance),a=points(train,kind),b=points(test,kind,a[0].length),n=a.length,t=b.length,s=Math.sqrt(variance),obs=scaledValues(y,n,s);noiseVariance=real(noiseVariance,0,Number.MAX_VALUE);const eta=real(noiseVariance/variance,2**-40,2**20);
 const A=matrix(a,a,m),C=matrix(a,b,m),B=matrix(b,b,m);for(let i=0;i<n;i++)A[i][i]+=eta;
 const f=chol(A);if(!f.resolved)return f;const z=forward(f.L,obs),alpha=backward(f.L,z),v=Array.from({length:t},(_,j)=>forward(f.L,C.map(r=>r[j]))),guard=64*n*EPS;
 let back=solveResidual(A,alpha,obs);for(let j=0;j<t;j++)back=Math.max(back,solveResidual(A,backward(f.L,v[j]),C.map(r=>r[j])));
 if(back>guard)return {resolved:false,reason:'solve residual unresolved'};
 const post=zeros(t,t);let maxVarianceSensitivity=0;
 for(let i=0;i<t;i++)for(let j=0;j<=i;j++){const d=dot(v[i],v[j],B[i][j],-1);if(i===j){const source=B[i][i],loss=dot(v[i],v[i]);if(source===0&&loss===0){post[i][i]=0;continue;}if(!(d>0))return {resolved:false,reason:'posterior variance unresolved'};const sensitivity=guard*(source+loss)/d;if(sensitivity>1e-3)return {resolved:false,reason:'posterior variance cancellation unresolved'};maxVarianceSensitivity=Math.max(maxVarianceSensitivity,sensitivity);}post[i][j]=post[j][i]=d;}
 const mean=v.map(r=>dot(r,z)*s),latent=scaleMatrix(post,variance),logMarginalLikelihood=-.5*(dot(z,z)+2*sum(f.L.map((r,i)=>Math.log(r[i])))+n*(Math.log(variance)+Math.log(2*Math.PI)));
 const publicResult={resolved:true,mean,latentCovariance:latent,latentVariance:latent.map((r,i)=>r[i]),observationVariance:latent.map((r,i)=>sum([r[i],noiseVariance])),logMarginalLikelihood,minPivotRelative:f.minPivotRelative,reconstructionResidual:f.reconstructionResidual,solveResidual:back,varianceSensitivity:maxVarianceSensitivity,noiseRatio:eta};
 return {resolved:true,post,publicResult};
}
export function gaussianProcessCondition(train,observations,test,kind,length,variance,noiseVariance){const r=prepare(train,observations,test,kind,length,variance,noiseVariance);return r.resolved?r.publicResult:r;}
function drawNormalized(B,mean,variance,normals){const z=scaledValues(normals,B.length,1),f=chol(B);if(!f.resolved)return f;const s=Math.sqrt(variance),draw=f.L.map((r,i)=>sum([mean[i],dot(r,z)*s]));return {resolved:true,draw,minPivotRelative:f.minPivotRelative,reconstructionResidual:f.reconstructionResidual};}
export function gaussianPriorDraw(at,kind,length,variance,normals){const m=model(kind,length,variance),a=points(at,kind);return drawNormalized(matrix(a,a,m),a.map(()=>0),variance,normals);}
export function gaussianPosteriorDraw(train,y,test,kind,length,variance,noiseVariance,normals){if(!Array.isArray(test))throw new RangeError('test point shape');scaledValues(normals,test.length,1);const r=prepare(train,y,test,kind,length,variance,noiseVariance);if(!r.resolved)return r;return drawNormalized(r.post,r.publicResult.mean,variance,normals);}
