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
#[cfg(test)]
mod tests{
 use super::*;
 const FIXTURES:[&str;4]=[include_str!("../tests/fixtures/radix2-fft-1.txt"),include_str!("../tests/fixtures/radix2-fft-2.txt"),include_str!("../tests/fixtures/radix2-fft-3.txt"),include_str!("../tests/fixtures/radix2-fft-4.txt")];
 fn pairs(s:&str)->Vec<Sample>{let a:Vec<f64>=s.split(',').map(|x|x.parse().unwrap()).collect();a.chunks(2).map(|x|[x[0],x[1]]).collect()}
 fn error(a:&[Sample],b:&[Sample],scale:f64)->f64{assert_eq!(a.len(),b.len());a.iter().zip(b.iter()).flat_map(|(x,y)|[(x[0]-y[0]).abs()/scale,(x[1]-y[1]).abs()/scale]).fold(0.0_f64,f64::max)}
 #[test]fn fixtures(){
  let mut count=0;for fixture in &FIXTURES{for line in fixture.lines(){
   let a:Vec<_>=line.split('|').collect();let inverse=a[0]=="1";let x=pairs(a[1]);let expected=pairs(a[2]);
   let scale=x.iter().flatten().map(|v|v.abs()).fold(0.0_f64,f64::max)*if inverse{x.len() as f64}else{1.0};let scale=if scale==0.0{1.0}else{scale};
   let y=radix2_fft(&x,inverse).unwrap();assert!(error(&y,&expected,scale)<2e-12);
   let auto=radix2_fft_with_backend(&x,inverse,Backend::Auto).unwrap();assert!(error(&auto.values,&y,scale)<2e-12);assert_eq!(auto.backend,if simd_available()&&x.len()>=4{"avx"}else{"scalar"});count+=1;
  }}assert_eq!(count,84);
 }
 #[test]fn guards_and_cardinals(){
  let a=[[1.0,0.0],[0.0,1.0],[-1.0,0.0],[0.0,-1.0]];let f=radix2_fft(&a,false).unwrap();assert_eq!(f,vec![[0.0,0.0],[1.0,0.0],[0.0,0.0],[0.0,0.0]]);assert_eq!(radix2_fft(&f,true).unwrap(),a);
  let t=f64::from_bits(1);assert_eq!(radix2_fft(&[[t,0.0],[t,0.0]],false).unwrap()[0][0],t);
  for a in [vec![],vec![[0.0,0.0];3],vec![[f64::NAN,0.0]],vec![[f64::INFINITY,0.0]],vec![[1e101,0.0]],vec![[0.0,0.0];65537]]{assert!(radix2_fft(&a,false).is_err());}
  assert!(radix2_fft(&[[3e100,0.0]],true).is_err());assert_eq!(radix2_fft(&[[2e100,0.0]],true).unwrap(),vec![[2e100,0.0]]);
  if !simd_available(){assert!(radix2_fft_with_backend(&a,false,Backend::Simd).is_err());}
 }
 #[test]fn actual_large_simd_parity_and_roundtrip(){
  for n in [1024,8192,65536]{let a:Vec<_>=(0..n).map(|i|[(i as f64*0.317).sin(),(i as f64*0.193).cos()]).collect();
   let sc=radix2_fft(&a,false).unwrap();let auto=radix2_fft_with_backend(&a,false,Backend::Auto).unwrap();assert!(error(&sc,&auto.values,1.0)<2e-12);assert!(error(&radix2_fft(&sc,true).unwrap(),&a,1.0)<2e-12);
   if simd_available(){let v=radix2_fft_with_backend(&a,false,Backend::Simd).unwrap();assert_eq!(v.backend,"avx");assert!(error(&v.values,&sc,1.0)<2e-12);let back=radix2_fft_with_backend(&v.values,true,Backend::Simd).unwrap();assert!(error(&back.values,&a,1.0)<2e-12);}
  }
 }
}
