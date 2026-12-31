// Euclidean parallel-beam reference; uses the reviewed normalized radix-2 FFT.
import {radix2Fft} from './radix2-fft.js';
const PI=Math.PI,EPS=Number.EPSILON;
function integer(x,a,b){if(!Number.isInteger(x)||x<a||x>b)throw new RangeError("bounded integer");return x;}
function real(x,a,b){if(typeof x!=="number"||!Number.isFinite(x)||x<a||x>b)throw new RangeError("bounded finite real");return x;}
function detectorCount(n){n=integer(n,8,256);if((n&(n-1))!==0)throw new RangeError("detector power of two");return n;}
function sample(x){x=real(x,-1e60,1e60);if(x!==0&&Math.abs(x)<1e-100)throw new RangeError("sample under-resolution");return x;}
function sum(xs){let s=0,c=0;for(const v of xs){const t=s+v;c+=Math.abs(s)>=Math.abs(v)?(s-t)+v:(v-t)+s;s=t;}return s+c;}
function geometry(n,m,h,span){
 n=detectorCount(n);m=integer(m,2,128);h=real(h,1e-3,1e3);span=real(span,PI/16,PI);
 const spacing=2*h/n,angleStep=span/m,detectors=Array.from({length:n},(_,j)=>(j-(n-1)/2)*spacing);
 const angles=Array.from({length:m},(_,j)=>(j+.5)*angleStep);
 const cosines=angles.map((a,j)=>span===PI&&2*j+1===m?0:Math.cos(a));
 const sines=angles.map((a,j)=>span===PI&&2*j+1===m?1:Math.sin(a));
 return {n,m,h,span,spacing,angleStep,detectors,angles,cosines,sines,fullAngle:span===PI};
}
function checkedDisks(ds,h){
 if(!Array.isArray(ds)||ds.length>16)throw new RangeError("at most 16 disks");
 return Array.from(ds,q=>{
  if(!Array.isArray(q)||q.length!==4)throw new RangeError("disk [cx,cy,radius,amplitude]");
  const x=real(q[0],-h,h),y=real(q[1],-h,h),r=real(q[2],h/1024,h),a=real(q[3],-1e50,1e50);
  if(Math.hypot(x,y)+r>.8*h)throw new RangeError("disk outside bounded detector field");
  if(a!==0&&Math.abs(a)<1e-50)throw new RangeError("disk amplitude under-resolution");
  return [x,y,r,a];
 });
}
export function diskParallelSinogram(disks,detectors,angles,halfRange,angleSpan=PI){
 const g=geometry(detectors,angles,halfRange,angleSpan),ds=checkedDisks(disks,g.h);
 let nearTangentCount=0;
 const projections=g.angles.map((_,i)=>g.detectors.map(t=>{
  const terms=ds.map(([x,y,r,a])=>{
   const d=Math.abs(sum([t,-x*g.cosines[i],-y*g.sines[i]])),gap=r-d;
   if(Math.abs(gap)<=64*EPS*g.h)nearTangentCount++;
   return gap<=0?0:2*a*Math.sqrt(gap*(r+d));
  });return sample(sum(terms));
 }));
 return {projections,detectors:g.detectors,angles:g.angles,detectorSpacing:g.spacing,angleStep:g.angleStep,angleSpan:g.span,fullAngle:g.fullAngle,nearTangentCount};
}
function filterArgs(halfRange,filter,padding){
 const h=real(halfRange,1e-3,1e3);
 if(filter!=="ramp"&&filter!=="hann")throw new RangeError("ramp or hann filter");
 if(padding!==2&&padding!==4)throw new RangeError("padding factor 2 or 4");
 return h;
}
export function rampFilteredProjection(row,halfRange,filter="ramp",padding=2){
 if(!Array.isArray(row))throw new RangeError("projection row");
 const n=detectorCount(row.length),h=filterArgs(halfRange,filter,padding),r=Array.from(row,sample),p=n*padding,spacing=2*h/n,maxFrequency=1/(2*spacing);
 const padded=Array.from({length:p},(_,i)=>[i<n?r[i]:0,0]);
 const spectrum=radix2Fft(padded),frequencyWeights=Array.from({length:p},(_,k)=>{
  const b=Math.min(k,p-k),ramp=b/(p*spacing);
  return filter==="hann"?ramp*(b===p/2?0:.5*(1+Math.cos(2*PI*b/p))):ramp;
 });
 const inverse=radix2Fft(spectrum.map((v,k)=>[v[0]*frequencyWeights[k],v[1]*frequencyWeights[k]]),true);
 const filtered=inverse.slice(0,n).map(v=>v[0]),maxImaginary=Math.max(...inverse.map(v=>Math.abs(v[1])));
 const maxSample=Math.max(...r.map(Math.abs)),roundoffIndicator=128*EPS*(1+Math.log2(p))*maxSample*maxFrequency*Math.sqrt(p);
 if(!Number.isFinite(maxImaginary)||maxImaginary>roundoffIndicator||filtered.some(v=>!Number.isFinite(v)))throw new RangeError("filter residue unresolved");
 return {filtered,fftLength:p,detectorSpacing:spacing,maxFrequency,frequencyWeights,maxImaginary,roundoffIndicator};
}
function interp(r,u){
 const n=r.length;
 // Domain is prechecked for all image pixel centers.
 if(u<0||u>n-1)throw new RangeError("pixel outside sampled detector interval");
 if(u===n-1)return r[n-1];
 const j=Math.floor(u),f=u-j;return (1-f)*r[j]+f*r[j+1];
}
export function parallelFilteredBackprojection(projections,halfRange,imageSize,imageHalfExtent,angleSpan=PI,filter="ramp",padding=2){
 if(!Array.isArray(projections)||!Array.isArray(projections[0]))throw new RangeError("sinogram shape");
 const g=geometry(projections[0].length,projections.length,halfRange,angleSpan),n=integer(imageSize,8,128),extent=real(imageHalfExtent,g.h/1024,g.h);
 const farthest=extent*(1-1/n)*Math.SQRT2,maxDetector=g.detectors.at(-1);
 if(farthest>maxDetector*(1-64*EPS))throw new RangeError("image grid outside sampled detector field");
 const rs=Array.from(projections,row=>{if(!Array.isArray(row)||row.length!==g.n)throw new RangeError("rectangular sinogram");return rampFilteredProjection(row,g.h,filter,padding);});
 const filteredProjections=rs.map(r=>r.filtered);
 const grid=Array.from({length:n},(_,j)=>(j-(n-1)/2)*(2*extent/n));
 const image=grid.map(y=>grid.map(x=>g.angleStep*sum(rs.map((r,i)=>{
  const s=sum([x*g.cosines[i],y*g.sines[i]]),u=s/g.spacing+(g.n-1)/2;return interp(r.filtered,u);
 }))));
 const roundoffIndicator=g.angleStep*sum(rs.map(r=>r.roundoffIndicator+128*EPS*g.n*Math.max(...r.filtered.map(Math.abs))));
 const maxImaginary=Math.max(...rs.map(r=>r.maxImaginary));
 if(image.some(row=>row.some(v=>!Number.isFinite(v)))||!Number.isFinite(roundoffIndicator))throw new RangeError("reconstruction unresolved");
 return {image,grid,filteredProjections,detectors:g.detectors,angles:g.angles,angleSpan:g.span,angleStep:g.angleStep,fullAngle:g.fullAngle,detectorSpacing:g.spacing,fftLength:rs[0].fftLength,filter,padding,maxImaginary,roundoffIndicator,relativeResolved:image.map(row=>row.map(v=>Math.abs(v)>1024*roundoffIndicator))};
}
