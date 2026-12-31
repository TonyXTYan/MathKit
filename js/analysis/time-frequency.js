// STFT + weighted overlap-add using the existing Fourier and radix-2 FFT APIs.
import {fourierCoefficients} from './fourier.js';
import {radix2Fft} from './radix2-fft.js';
const LIMIT=1e100,MIN=1e-150,MAX_N=16384,MAX_FRAME=2048,MAX_FFT=4096,MAX_CELLS=262144;
const power2=n=>n>0&&(n&(n-1))===0;
const integer=(v,lo,hi)=>Number.isInteger(v)&&v>=lo&&v<=hi;
const bounded=v=>Number.isFinite(v)&&Math.abs(v)<=LIMIT&&(v===0||Math.abs(v)>=MIN);
function realInput(x,cap=MAX_N){
  if(!(Array.isArray(x)||x instanceof Float64Array)||x.length<1||x.length>cap||Array.from(x).some(v=>!bounded(v)))throw new RangeError('bad real samples');
  return Array.from(x);
}
function sum(values){let a=0,c=0;for(const v of values){const t=a+v;c+=Math.abs(a)>=Math.abs(v)?(a-t)+v:(v-t)+a;a=t;}return a+c;}
function transform(a,inverse=false){
  if(power2(a.length))return radix2Fft(a,inverse);
  // Existing normalized DFT: inverse by conjugation and multiplication by N.
  const t=fourierCoefficients(a.map(([x,y])=>({x,y:inverse?-y:y})));
  return t.map(({x,y})=>inverse?[x*a.length,-y*a.length]:[x,y]);
}
function realTransform(a){
  const f=transform(a.map(v=>[v,0])),n=a.length;
  // A real signal has an exactly real DC and (even length) Nyquist coefficient.
  // Compensated sums keep resolved cancellation-sensitive cardinal residuals.
  f[0]=[sum(a)/n,0];
  if(n%2===0)f[n/2]=[sum(a.map((v,i)=>i%2?-v:v))/n,0];
  for(let k=1;k<n-k;k++){
    const r=(f[k][0]+f[n-k][0])/2,i=(f[k][1]-f[n-k][1])/2;
    f[k]=[r,i];f[n-k]=[r,-i];
  }
  return f;
}
export function frameWindow(n,kind='hann'){
  if(!integer(n,1,MAX_FRAME)||!['rectangular','hann','hamming'].includes(kind))throw new RangeError('bad frame window');
  return Array.from({length:n},(_,j)=>kind==='rectangular'||n===1?1:kind==='hann'?Math.sin(Math.PI*j/n)**2:0.08+0.92*Math.sin(Math.PI*j/n)**2);
}
function plan(n,L,hop,F,fs,kind,boundary,center){
  if(!integer(n,1,MAX_N)||!integer(L,1,MAX_FRAME)||!integer(hop,1,MAX_FFT)||!integer(F,L,MAX_FFT)||(!power2(F)&&F>256)||!Number.isFinite(fs)||fs<1e-12||fs>1e12||
     !['zero','valid'].includes(boundary)||typeof center!=='boolean'||(boundary==='valid'&&center))throw new RangeError('bad STFT plan');
  const w=frameWindow(L,kind),offset=center?Math.floor(L/2):0,first=-offset;
  const last=boundary==='valid'?Math.floor((n-L)/hop):center?Math.ceil((n-1)/hop):Math.floor((n-1)/hop);
  if(last<0||(last+1)*F>MAX_CELLS)throw new RangeError('empty or oversized STFT plan');
  const starts=Array.from({length:last+1},(_,i)=>first+i*hop),times=starts.map(s=>(s+(L-1)/2)/fs);
  return {starts,times,windowWeights:w,windowPower:sum(w.map(v=>v*v)),frequencyHz:Array.from({length:Math.floor(F/2)+1},(_,k)=>k*fs/F),backend:power2(F)?'radix2':'direct'};
}
export function stft(samples,L,hop,F=L,fs=1,kind='hann',boundary='zero',center=true){
  const x=realInput(samples),p=plan(x.length,L,hop,F,fs,kind,boundary,center),w=p.windowWeights;
  const frames=p.starts.map(start=>realTransform(Array.from({length:F},(_,j)=>j<L&&start+j>=0&&start+j<x.length?x[start+j]*w[j]:0)));
  const amplitude=frames.map(f=>f.slice(0,p.frequencyHz.length).map(([r,i],k)=>Math.hypot(r,i)*Math.sqrt((k===0||(F%2===0&&k===F/2)?1:2)*F/p.windowPower)));
  const power=amplitude.map(r=>r.map(v=>v*v));
  const density=amplitude.map(r=>r.map(v=>(v*Math.sqrt(F/fs))**2));
  return {...p,frames,power,density,signalLength:x.length,frameLength:L,hop,fftLength:F,sampleRate:fs,kind,boundary,center,binWidthHz:fs/F};
}
function checkFrame(f,F){
  if(!Array.isArray(f)||f.length!==F||Array.from(f).some(v=>!Array.isArray(v)||v.length!==2||Array.from(v).some(x=>!Number.isFinite(x)||Math.abs(x)>2e100)))throw new RangeError('bad inverse frame');
  
  for(let k=0;k<F;k++){const r=f[(F-k)%F];if(f[k][0]!==r[0]||f[k][1]!==-r[1])throw new RangeError('non-Hermitian inverse frame');}
}
export function inverseStft(frames,n,L,hop,F=L,fs=1,kind='hann',boundary='zero',center=true){
  const p=plan(n,L,hop,F,fs,kind,boundary,center),w=p.windowWeights;
  if(!Array.isArray(frames)||frames.length!==p.starts.length)throw new RangeError('inverse frame count');
  const num=Array(n).fill(0),cor=Array(n).fill(0),coverage=Array(n).fill(0);
  p.starts.forEach((start,i)=>{
    const f=frames[i];checkFrame(f,F);const y=transform(f,true),sc=Math.max(...y.flat().map(Math.abs))||1;
    if(y.some(v=>Math.abs(v[1])>1e-10*sc))throw new RangeError('nonreal inverse frame');
    for(let j=0;j<L;j++){const k=start+j;if(k<0||k>=n)continue;
      const v=w[j]*y[j][0],t=num[k]+v;cor[k]+=Math.abs(num[k])>=Math.abs(v)?(num[k]-t)+v:(v-t)+num[k];num[k]=t;coverage[k]+=w[j]*w[j];
    }
  });
  const maxCoverage=Math.max(...coverage),minCoverage=Math.min(...coverage);
  if(!(minCoverage>1e-12*maxCoverage))throw new RangeError('unresolved overlap-add coverage');
  const samples=num.map((v,i)=>(v+cor[i])/coverage[i]);
  if(samples.some(v=>!Number.isFinite(v)))throw new RangeError('nonfinite synthesis');
  return {samples,coverage,minCoverage,maxCoverage,backend:p.backend};
}
function convolution(a,b,circular){
  a=realInput(a,4096);b=realInput(b,4096);
  if(circular&&a.length!==b.length)throw new RangeError('circular length mismatch');
  const n=circular?a.length:a.length+b.length-1;
  let F=circular?n:1;while(F<n)F*=2;
  if(!power2(F)&&F>256)throw new RangeError('unsupported circular length');
  const sa=Math.max(...a.map(Math.abs))||1,sb=Math.max(...b.map(Math.abs))||1;
  const x=realTransform(Array.from({length:F},(_,i)=>i<a.length?a[i]/sa:0)),y=realTransform(Array.from({length:F},(_,i)=>i<b.length?b[i]/sb:0));
  // Normalized forward: convolution spectrum is F times the product.
  const z=transform(x.map(([r,i],k)=>[F*(r*y[k][0]-i*y[k][1]),F*(r*y[k][1]+i*y[k][0])]),true);
  const scale=sa*sb,samples=z.slice(0,n).map(v=>v[0]*scale);
  if(samples.some(v=>!Number.isFinite(v)))throw new RangeError('nonfinite convolution');
  // Bounded compensated physical-unit convolution checks FFT cancellation.
  // Only replace a component when the direct residual differs materially relative to itself.
  const directReference=a.length*b.length<=65536;let corrections=0,referenceResidual=directReference?0:null;
  if(directReference)for(let k=0;k<n;k++){
    const lo=circular?0:Math.max(0,k-b.length+1),hi=circular?a.length-1:Math.min(k,a.length-1);
    const ref=sum(Array.from({length:hi-lo+1},(_,j)=>{const i=lo+j;return a[i]*b[circular?(k-i+n)%n:k-i];}));
    const d=Math.abs(samples[k]-ref);referenceResidual=Math.max(referenceResidual,d/scale);
    if(d>5e-10*Math.max(Math.abs(samples[k]),Math.abs(ref))){samples[k]=ref;corrections++;}
  }
  return {samples,fftLength:F,backend:power2(F)?'radix2':'direct',directReference,corrections,referenceResidual};
}
export const linearConvolution=(a,b)=>convolution(a,b,false);
export const circularConvolution=(a,b)=>convolution(a,b,true);
