// Bounded exact real projective and transfer-matrix reference certificates.
const integer=(x,lo,hi)=>{if(!Number.isSafeInteger(x)||x<lo||x>hi)throw new RangeError('bounded integer');return x===0?0:x;};
const list=(x,n)=>{if(!Array.isArray(x)||x.length!==n)throw new RangeError('shape');return Array.from(x);};
const pow=(a,n)=>a**n;
/** t=tanh K=n/d, RG blocking by powers of two; normalized transfer matrix. */
export function isingDecimationCertificate(n,d,steps){
 d=integer(d,1,8);n=integer(n,-d,d);steps=integer(steps,0,3);
 let u=n,v=d,b=1;const rows=[];
 for(let i=0;i<=steps;i++){
  rows.push([b,u,v,v+u,v-u,2*v,2*u,v,b*pow(n,b-1),pow(d,b-1)]);
  if(i===steps)break;
  const diag=v+u,off=v-u,nu=u*u,nv=v*v;
  if(diag*diag+off*off!==2*(nv+nu)||2*diag*off!==2*(nv-nu))throw new Error('transfer square certificate');
  u=nu;v=nv;b*=2;
 }
 return {rows,fixedPoints:[[0,1,0,1],[1,1,2,1]]};
}
function matrix(m){const a=list(m,4).map(x=>integer(x,-4,4)),det=a[0]*a[3]-a[1]*a[2];if(!det)throw new RangeError('singular projective matrix');return [a,det];}
function point(p){const a=list(p,2).map(x=>integer(x,-4,4));if(!a[0]&&!a[1])throw new RangeError('zero homogeneous point');return a;}
const wedge=(p,q)=>p[0]*q[1]-p[1]*q[0];
const image=(a,p)=>[(a[0]*p[0]+a[1]*p[1])||0,(a[2]*p[0]+a[3]*p[1])||0];
function wedges(p){const r=[];for(let i=0;i<p.length;i++)for(let j=i+1;j<p.length;j++)r.push(wedge(p[i],p[j]));return r;}
const equalRatio=(a,b)=>a[0]*b[1]===b[0]*a[1];
/** Four distinct RP¹ points; cross ratio [ac][bd]/([ad][bc]). */
export function projectiveCrossRatioCertificate(m,points){
 const [a,det]=matrix(m),p=list(points,4).map(point),w=wedges(p);
 if(w.some(x=>!x))throw new RangeError('distinct projective points required');
 const transformed=p.map(q=>image(a,q)),z=wedges(transformed);
 if(z.some((x,i)=>x!==det*w[i]))throw new Error('wedge certificate');
 const ratio=[w[1]*w[4],w[2]*w[3]],transformedRatio=[z[1]*z[4],z[2]*z[3]];
 if(!equalRatio(ratio,transformedRatio))throw new Error('cross ratio certificate');
 return {determinant:det,transformed,wedgeProducts:w,transformedWedges:z,ratio,transformedRatio};
}
/** Finite affine chart, G(x,y)=1/(x-y)^2 and weight one. */
export function twoPointWeightCertificate(m,p,q){
 const [a,det]=matrix(m),x=point(p),y=point(q),w=wedge(x,y),u=image(a,x),v=image(a,y),z=wedge(u,v);
 if(!w||!x[1]||!y[1]||!u[1]||!v[1])throw new RangeError('distinct finite input and output chart points required');
 if(z!==det*w)throw new Error('wedge certificate');
 const correlator=[(x[1]*y[1])**2,w*w],transformedCorrelator=[(u[1]*v[1])**2,z*z],dx=[det*x[1]**2,u[1]**2],dy=[det*y[1]**2,v[1]**2];
 const weighted=[transformedCorrelator[0]*dx[0]*dy[0],transformedCorrelator[1]*dx[1]*dy[1]];
 if(!equalRatio(correlator,weighted))throw new Error('weight covariance certificate');
 return {determinant:det,transformed:[u,v],correlator,transformedCorrelator,derivatives:[dx,dy],weighted};
}
