// Iterative FFT with optional native AVX f64 two-butterfly batches.
// Forward normalized by N, inverse unscaled; Rust standalone 2015/2021.
pub type Sample=[f64;2];
#[derive(Clone,Copy,Debug,PartialEq,Eq)]
pub enum Backend{Scalar,Auto,Simd}
#[derive(Debug)]
pub struct FftResult{pub values:Vec<Sample>,pub backend:&'static str}
const MAX_N:usize=65536;
fn twiddle(j:usize,m:usize,inverse:bool)->Sample{
 let q=(8*j+m)/(2*m);let angle=std::f64::consts::TAU*(j as f64-q as f64*m as f64/4.0)/m as f64;
 let(s,c)=angle.sin_cos();let(x,y)=match q{0=>(c,s),1=>(-s,c),_=>(-c,-s)};
 let y=if inverse{y}else{-y};[if x==0.0{0.0}else{x},if y==0.0{0.0}else{y}]
}
fn stage_scalar(a:&mut [Sample],m:usize,w:&[Sample]){
 let h=m/2;
 for start in (0..a.len()).step_by(m){for j in 0..h{let i=start+j;let k=i+h;let[xr,xi]=a[i];let[yr,yi]=a[k];let[wr,wi]=w[j];let tr=yr*wr-yi*wi;let ti=yr*wi+yi*wr;a[i]=[xr+tr,xi+ti];a[k]=[xr-tr,xi-ti];}}
}
pub fn simd_available()->bool{
 #[cfg(any(target_arch="x86",target_arch="x86_64"))]{std::arch::is_x86_feature_detected!("avx")}
 #[cfg(not(any(target_arch="x86",target_arch="x86_64")))]{false}
}
#[cfg(target_arch="x86")]use std::arch::x86::*;
#[cfg(target_arch="x86_64")]use std::arch::x86_64::*;
#[cfg(any(target_arch="x86",target_arch="x86_64"))]
#[target_feature(enable="avx")]
unsafe fn stage_avx(a:&mut [Sample],m:usize,w:&[Sample]){
 let h=m/2;if h==1{stage_scalar(a,m,w);return}
 // h is an even power of two, loads/stores span exactly two adjacent [re,im]
 // samples in disjoint halves. Permute swaps lanes within each complex pair.
 for start in (0..a.len()).step_by(m){for j in (0..h).step_by(2){
  let i=start+j;let k=i+h;
  let p=a.as_mut_ptr().add(i) as *mut f64;let q=a.as_mut_ptr().add(k) as *mut f64;
  let x=_mm256_loadu_pd(p);let y=_mm256_loadu_pd(q);
  let wr=_mm256_setr_pd(w[j][0],w[j][0],w[j+1][0],w[j+1][0]);
  let wi=_mm256_setr_pd(-w[j][1],w[j][1],-w[j+1][1],w[j+1][1]);
  let swapped=_mm256_permute_pd::<5>(y);
  let t=_mm256_add_pd(_mm256_mul_pd(y,wr),_mm256_mul_pd(swapped,wi));
  _mm256_storeu_pd(p,_mm256_add_pd(x,t));_mm256_storeu_pd(q,_mm256_sub_pd(x,t));
 }}
}
pub fn radix2_fft(samples:&[Sample],inverse:bool)->Result<Vec<Sample>,&'static str>{
 Ok(radix2_fft_with_backend(samples,inverse,Backend::Scalar)?.values)
}
pub fn radix2_fft_with_backend(samples:&[Sample],inverse:bool,mode:Backend)->Result<FftResult,&'static str>{
 let n=samples.len();if n==0||n>MAX_N||!n.is_power_of_two(){return Err("FFT length must be a power of two, at most 65536")}
 let limit=if inverse{2e100}else{1e100};for p in samples{for &x in p{if !x.is_finite()||x.abs()>limit{return Err("FFT finite component range")}}}
 let available=simd_available();if mode==Backend::Simd&&!available{return Err("AVX unavailable")}
 let use_avx=mode!=Backend::Scalar&&available&&n>=4;
 let mut a=samples.to_vec();let mut j=0;
 for i in 1..n{let mut bit=n>>1;while j&bit!=0{j^=bit;bit>>=1;}j^=bit;if i<j{a.swap(i,j);}}
 let mut m=2;
 while m<=n{let w:Vec<Sample>=(0..m/2).map(|j|twiddle(j,m,inverse)).collect();
  #[cfg(any(target_arch="x86",target_arch="x86_64"))]
  if use_avx{unsafe{stage_avx(&mut a,m,&w)}}else{stage_scalar(&mut a,m,&w)}
  #[cfg(not(any(target_arch="x86",target_arch="x86_64")))]
  stage_scalar(&mut a,m,&w);
  m*=2;
 }
 if !inverse{for p in &mut a{p[0]/=n as f64;p[1]/=n as f64;}}
 Ok(FftResult{values:a,backend:if use_avx{"avx"}else{"scalar"}})
}
