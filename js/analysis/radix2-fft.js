// Iterative radix-2 complex FFT: forward normalized by N, inverse unscaled.
const tau=2*Math.PI,maxN=65536;
function twiddle(j,m,inverse){
 const q=Math.floor(4*j/m+0.5),angle=tau*(j-q*m/4)/m,c=Math.cos(angle),s=Math.sin(angle);
 const [x,y]=q===0?[c,s]:q===1?[-s,c]:[-c,-s];
 return [x||0,(inverse?y:-y)||0];
}
export function radix2Fft(samples,inverse=false){
 if(typeof inverse!=='boolean'||!Array.isArray(samples))throw new RangeError('FFT shape/direction');
 const n=samples.length,limit=inverse?2e100:1e100;
 if(n<1||n>maxN||(n&(n-1))!==0)throw new RangeError('FFT length must be a power of two, at most 65536');
 const a=Array.from(samples,p=>{
  if(!Array.isArray(p)||p.length!==2||!Number.isFinite(p[0])||!Number.isFinite(p[1])||Math.abs(p[0])>limit||Math.abs(p[1])>limit)throw new RangeError('FFT finite component range');
  return [p[0],p[1]];
 });
 for(let i=1,j=0;i<n;i++){let bit=n>>1;while(j&bit){j^=bit;bit>>=1;}j^=bit;if(i<j)[a[i],a[j]]=[a[j],a[i]];}
 for(let m=2;m<=n;m*=2){
  const h=m/2,w=Array.from({length:h},(_,j)=>twiddle(j,m,inverse));
  for(let start=0;start<n;start+=m)for(let j=0;j<h;j++){
   const i=start+j,k=i+h,[xr,xi]=a[i],[yr,yi]=a[k],[wr,wi]=w[j],tr=yr*wr-yi*wi,ti=yr*wi+yi*wr;
   a[i]=[xr+tr,xi+ti];a[k]=[xr-tr,xi-ti];
  }
 }
 if(!inverse)for(const p of a){p[0]/=n;p[1]/=n;}
 return a;
}
