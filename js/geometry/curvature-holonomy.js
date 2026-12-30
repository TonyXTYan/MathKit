// Exact bounded warped metrics and affine U(1) connection line integrals.
function integer(x,lo,hi){if(!Number.isSafeInteger(x)||x<lo||x>hi)throw new RangeError('bounded integer');return x===0?0:x;}
function vector(a,n,bound=16){if(!Array.isArray(a)||a.length!==n)throw new RangeError('shape');return Array.from(a,x=>integer(x,-bound,bound));}
function coordinates(path,s){if(!Array.isArray(path)||path.length<2||path.length>33)throw new RangeError('path length');return Array.from(path,p=>vector(p,2,16*s));}
function rat(n,d=1){if(!d)throw new RangeError('zero denominator');if(d<0){n=-n;d=-d;}let a=Math.abs(n),b=d;while(b)[a,b]=[b,a%b];n/=a;d/=a;return d===1?String(n):n+'/'+d;}
const sum=a=>a.reduce((s,x)=>s+x,0),zero='0';
const F=(f,x,s)=>f[0]*s*s+f[1]*x*s+f[2]*x*x, D=(f,x,s)=>f[1]*s+2*f[2]*x;
function positiveWarp(f,xs,s){
 const a=Math.min(...xs),b=Math.max(...xs);
 if(F(f,a,s)<=0||F(f,b,s)<=0)throw new RangeError('warp not positive');
 const [c0,c1,c2]=f;
 if(c2>0&&2*c2*a<=-c1*s&&-c1*s<=2*c2*b&&4*c2*c0-c1*c1<=0)throw new RangeError('warp zero or negative inside path x interval');
}
/** g=dx²+f(x)²dy², where f=c0+c1 x+c2 x², x=numerator/scale. */
export function warpedMetric(coefficients,numerator,scale){
 const s=integer(scale,1,16),x=integer(numerator,-16*s,16*s),f=vector(coefficients,3);positiveWarp(f,[x],s);
 const w=F(f,x,s),d=D(f,x,s),e=2*f[2],ss=s*s,qq=ss*ss;
 const cross=rat(d*s,w),yy=rat(-w*d,s*ss),K=rat(-e*ss,w),R=rat(-e*w,ss),trace=rat(-2*e*ss,w);
 return {warp:rat(w,ss),warpPrime:rat(d,s),warpSecond:rat(e),metric:['1',zero,zero,rat(w*w,qq)],inverseMetric:['1',zero,zero,rat(qq,w*w)],
  christoffel:[zero,zero,zero,yy,zero,cross,cross,zero],riemannXYXY:R,ricci:[K,zero,zero,R],gaussian:K,scalar:trace,
  metricYYDerivative:rat(2*w*d,s*ss),metricYYConnectionTerm:rat(2*w*d,s*ss)};
}
function pathDetails(path){const a=path[0],b=path.at(-1);const closed=a[0]===b[0]&&a[1]===b[1],edges=path.slice(1).map((q,i)=>[path[i],q]);return {closed,edges,area2:sum(edges.map(([p,q])=>p[0]*q[1]-p[1]*q[0]))};}
/** Exact unwrapped parallel transport angle in positively oriented orthonormal frame. */
export function warpedParallelTransport(coefficients,path,scale){
 const s=integer(scale,1,16),points=coordinates(path,s),f=vector(coefficients,3);positiveWarp(f,points.map(p=>p[0]),s);
 const {closed,edges,area2}=pathDetails(points),den=2*s*s;
 const phases=edges.map(([p,q])=>-(D(f,p[0],s)+D(f,q[0],s))*(q[1]-p[1]));
 return {closed,edgeAngles:phases.map(n=>rat(n,den)),angle:rat(sum(phases),den),signedArea:closed?rat(area2,den):null,curvatureFlux:closed?rat(-2*f[2]*area2,den):null};
}
// A = (a0+ax*x+ay*y)dx + (b0+bx*x+by*y)dy.
function edgePhase(a,p,q,s){const u=p[0]+q[0],v=p[1]+q[1];return (2*a[0]*s+a[1]*u+a[2]*v)*(q[0]-p[0])+(2*a[3]*s+a[4]*u+a[5]*v)*(q[1]-p[1]);}
function chi(g,p,s){const [x,y]=p;return g[0]*s*s+g[1]*x*s+g[2]*y*s+g[3]*x*x+g[4]*x*y+g[5]*y*y;}
/** Exact unwrapped U(1) phase for exp(i∫A), with A' = A+dχ. */
export function gaugeHolonomy(connection,gauge,path,scale){
 const s=integer(scale,1,16),points=coordinates(path,s),a=vector(connection,6),g=vector(gauge,6);
 const b=a.map((v,i)=>v+[g[1],2*g[3],g[4],g[2],g[4],2*g[5]][i]),den=2*s*s;
 const {closed,edges,area2}=pathDetails(points),p=edges.map(([x,y])=>edgePhase(a,x,y,s)),q=edges.map(([x,y])=>edgePhase(b,x,y,s)),c=a[4]-a[2],d=b[4]-b[2];
 return {closed,connectionAfter:b.map(v=>rat(v)),edgePhases:p.map(n=>rat(n,den)),gaugedEdgePhases:q.map(n=>rat(n,den)),phase:rat(sum(p),den),gaugedPhase:rat(sum(q),den),
  gaugeEndpointDifference:rat(chi(g,points.at(-1),s)-chi(g,points[0],s),s*s),curvature:rat(c),gaugedCurvature:rat(d),
  signedArea:closed?rat(area2,den):null,curvatureFlux:closed?rat(c*area2,den):null};
}
