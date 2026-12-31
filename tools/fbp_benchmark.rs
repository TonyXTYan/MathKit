//! Full FBP including parent FFT, filtering, allocation, interpolation.
#[path="../rust/euclidean_fbp.rs"]mod fbp;
use fbp::{Backend,disk_parallel_sinogram,parallel_filtered_backprojection_with_backend,simd_available};
use std::time::Instant;
use std::hint::black_box;
fn median(x:&mut [f64])->f64{x.sort_by(|a,b|a.partial_cmp(b).unwrap());x[x.len()/2]}
fn main(){
 if !simd_available(){println!("AVX unavailable; scalar only");return}
 for &(d,m,n,pad) in &[(64,32,32,2),(128,64,64,2),(256,128,32,4)]{
 let q=disk_parallel_sinogram(&[[0.1,-0.1,0.3,1.],[-0.2,0.1,0.15,-0.5]],d,m,1.,std::f64::consts::PI).unwrap();
 let run=|mode|parallel_filtered_backprojection_with_backend(&q.projections,1.,n,0.5,std::f64::consts::PI,"hann",pad,mode).unwrap();
 let sc=run(Backend::Scalar);let av=run(Backend::Simd);
 let mut err=0f64;for (a,b) in sc.image.iter().flatten().zip(av.image.iter().flatten()){err=err.max((a-b).abs());}
 for _ in 0..3{black_box(run(Backend::Scalar));black_box(run(Backend::Simd));}
 let mut st=Vec::new();let mut at=Vec::new();let mut checksum=0.;
 for i in 0..9{let modes=if i%2==0{[Backend::Scalar,Backend::Simd]}else{[Backend::Simd,Backend::Scalar]};for mode in modes{
 let t=Instant::now();let r=black_box(run(mode));let dt=t.elapsed().as_secs_f64()*1000.;checksum+=r.image[n/2][n/2];if mode==Backend::Scalar{st.push(dt)}else{at.push(dt)}
 }}
 let s=median(&mut st);let a=median(&mut at);println!("D{} M{} N{} pad{} scalar {:.6}ms SIMD {:.6}ms ratio {:.4} parity {:.4e} backend {} calls {} checksum {:.9}",d,m,n,pad,s,a,s/a,err,av.fft_backend,av.fft_calls,checksum);
 }
}
