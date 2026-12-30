// Prime finite torus, integer modular lines. Not Euclidean ray intersections.
const prime=p=>[2,3,5,7].includes(p);
const integer=(x,lo,hi)=>Number.isSafeInteger(x)&&lo<=x&&x<=hi;
const vec=(a,n,cap)=>Array.isArray(a)&&a.length===n&&Array.from(a).every(x=>integer(x,-cap,cap));
const mod=(x,p)=>(x%p+p)%p;
function dirs(p,d){
  if(!prime(p)||!Array.isArray(d)||d.length<1||d.length>p+1||!Array.from(d).every(x=>integer(x,0,p))||new Set(d).size!==d.length)throw new RangeError('bad finite Radon directions');
}
const bin=(p,d,x,y)=>d===p?x:mod(y-d*x,p);
export function radonForward(p,image,directions){
  dirs(p,directions);
  if(!vec(image,p*p,10000))throw new RangeError('bad finite image');
  return directions.map(d=>{
    const row=Array(p).fill(0);
    for(let i=0;i<p*p;i++)row[bin(p,d,i%p,Math.floor(i/p))]+=image[i];
    return row;
  });
}
export function radonAdjoint(p,rays,directions){
  dirs(p,directions);
  if(!Array.isArray(rays)||rays.length!==directions.length||!Array.from(rays).every(r=>vec(r,p,1000000)))throw new RangeError('bad finite projections');
  return Array.from({length:p*p},(_,i)=>directions.reduce((v,d,j)=>v+rays[j][bin(p,d,i%p,Math.floor(i/p))],0));
}
export function radonSlice(p,image,direction,k){
  dirs(p,[direction]);
  if(!integer(k,0,p-1))throw new RangeError('bad slice frequency');
  const projection=radonForward(p,image,[direction])[0],frequency=direction===p?[k+0,0]:[mod(-k*direction,p),k+0];
  const projectionBuckets=Array(p).fill(0),imageBuckets=Array(p).fill(0);
  for(let b=0;b<p;b++)projectionBuckets[mod(k*b,p)]+=projection[b];
  for(let i=0;i<p*p;i++)imageBuckets[mod(frequency[0]*(i%p)+frequency[1]*Math.floor(i/p),p)]+=image[i];
  return {frequency,projectionBuckets,imageBuckets};
}
export function radonReconstruct(p,rays,ridge=0){
  if(!prime(p)||!integer(ridge,0,100))throw new RangeError('bad finite reconstruction');
  const directions=Array.from({length:p+1},(_,i)=>i),backprojection=radonAdjoint(p,rays,directions);
  const a=p+ridge,n=p*p,totalBack=backprojection.reduce((x,y)=>x+y,0),denominator=a*(a+n);
  const numerators=backprojection.map(v=>(a+n)*v-totalBack+0),totalN=numerators.reduce((x,y)=>x+y,0);
  const normalResidual=numerators.map((v,i)=>a*v+totalN-denominator*backprojection[i]+0);
  return {numerators,denominator,normalResidual,backprojection};
}
export function radonDisk(radius,offset,scale){
  if(!integer(radius,1,10000)||!integer(offset,-10000,10000)||!integer(scale,1,10000))throw new RangeError('bad uniform disk');
  const s=Math.abs(offset),product=s>=radius?0:(radius-s)*(radius+s);
  return {chordSquared:[4*product,scale*scale],chord:2*Math.sqrt(product)/scale};
}
