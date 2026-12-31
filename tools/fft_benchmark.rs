// Reproducible native release complete-transform benchmark (no external crate).
// rustc --edition=2021 -O tools/fft_benchmark.rs -o /tmp/mathkit-fft-bench
#[allow(dead_code)]
#[path="../rust/radix2_fft.rs"]mod fft;
#[allow(dead_code)]
#[path="../rust/fourier.rs"]mod direct;
use std::time::Instant;
use std::hint::black_box;
fn input(n:usize)->Vec<fft::Sample>{
 let mut s=0x1357_2468_u64;
 (0..n).map(|_|{s=s.wrapping_mul(6364136223846793005).wrapping_add(1);let x=((s>>11) as f64)/(1u64<<53) as f64-0.5;s=s.wrapping_mul(6364136223846793005).wrapping_add(1);let y=((s>>11) as f64)/(1u64<<53) as f64-0.5;[x,y]}).collect()
}
fn median(mut x:Vec<f64>)->f64{x.sort_by(|a,b|a.partial_cmp(b).unwrap());x[x.len()/2]}
fn timed(a:&[fft::Sample],mode:fft::Backend)->f64{
 let t=Instant::now();let r=fft::radix2_fft_with_backend(black_box(a),false,mode).unwrap();black_box(r.values);t.elapsed().as_secs_f64()*1e6
}
fn main(){
 println!("AVX available: {}",fft::simd_available());if !fft::simd_available(){println!("SIMD unavailable; scalar fallback only");return;}
 for n in [1024,16384,65536]{
  let a=input(n);let scalar=fft::radix2_fft_with_backend(&a,false,fft::Backend::Scalar).unwrap();let simd=fft::radix2_fft_with_backend(&a,false,fft::Backend::Simd).unwrap();assert_eq!(simd.backend,"avx");
  let parity=scalar.values.iter().zip(simd.values.iter()).flat_map(|(x,y)|[(x[0]-y[0]).abs(),(x[1]-y[1]).abs()]).fold(0.0_f64,f64::max);
  let inverse=fft::radix2_fft_with_backend(&simd.values,true,fft::Backend::Simd).unwrap();let roundtrip=a.iter().zip(inverse.values.iter()).flat_map(|(x,y)|[(x[0]-y[0]).abs(),(x[1]-y[1]).abs()]).fold(0.0_f64,f64::max);
  assert!(parity<2e-12&&roundtrip<2e-12);
  for _ in 0..4{black_box(timed(&a,fft::Backend::Scalar));black_box(timed(&a,fft::Backend::Simd));}
  let mut sc=Vec::new();let mut avx=Vec::new();
  for j in 0..21{if j%2==0{sc.push(timed(&a,fft::Backend::Scalar));avx.push(timed(&a,fft::Backend::Simd));}else{avx.push(timed(&a,fft::Backend::Simd));sc.push(timed(&a,fft::Backend::Scalar));}}
  let ms=median(sc);let ma=median(avx);
  println!("n={n} scalar median_us={ms:.3} AVX median_us={ma:.3} ratio={:.3} parity_max_abs={parity:.3e} roundtrip_max_abs={roundtrip:.3e}",ms/ma);
  if n==1024{
   let p:Vec<_>=a.iter().map(|x|(x[0],x[1])).collect();let t=Instant::now();let d=direct::fourier_coefficients(&p).unwrap();let dt=t.elapsed().as_secs_f64()*1e6;
   let er=d.iter().zip(scalar.values.iter()).flat_map(|(x,y)|[(x.1-y[0]).abs(),(x.2-y[1]).abs()]).fold(0.0_f64,f64::max);assert!(er<2e-12);
   println!("n=1024 existing DFT single_us={dt:.3} FFT_vs_DFT_max_abs={er:.3e}");
  }
 }
}
