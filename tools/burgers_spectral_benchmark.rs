// Build rustc -O tools/burgers_spectral_benchmark.rs -o /tmp/burgers-bench.
#[path="../rust/burgers_spectral.rs"] mod burgers;
use burgers::{Backend,spectral_burgers_solve_with_backend};
use std::time::Instant;
fn main(){
 for &(k,n) in &[(16,64),(64,256),(128,512)]{
  let c=(1..=k).map(|i|[0.003*(i as f64*0.41).sin(),0.002*(i as f64*0.23).cos()]).collect::<Vec<_>>();
  let run=|mode|spectral_burgers_solve_with_backend(0.2,&c,n,0.005,0.0005,24,24,mode).unwrap();
  let a=run(Backend::Scalar);let b=run(Backend::Auto);assert!(a.resolved&&b.resolved);let parity=a.modes.iter().zip(&b.modes).flat_map(|(x,y)|[(x[0]-y[0]).abs(),(x[1]-y[1]).abs()]).fold(0f64,f64::max);assert_eq!(a.fft_calls,b.fft_calls);assert_eq!(a.direct_components_total,b.direct_components_total);
  let mut scalar=vec![];let mut auto=vec![];
  for _ in 0..3{std::hint::black_box(run(Backend::Scalar));std::hint::black_box(run(Backend::Auto));}
  for i in 0..11{for mode in if i%2==0{[Backend::Scalar,Backend::Auto]}else{[Backend::Auto,Backend::Scalar]}.iter().copied(){let now=Instant::now();let z=run(mode);let elapsed=now.elapsed().as_secs_f64()*1e3;assert!(z.resolved&&z.modes==a.modes);std::hint::black_box(z);if mode==Backend::Scalar{scalar.push(elapsed)}else{auto.push(elapsed)}}}
  scalar.sort_by(|a,b|a.partial_cmp(b).unwrap());auto.sort_by(|a,b|a.partial_cmp(b).unwrap());println!("K={} N={} steps24 FFTs={} directComponents={} scalarMedianMs={:.6} autoMedianMs={:.6} actualBackend={} ratio={:.3} maxAbsParity={:e}",k,n,a.fft_calls,a.direct_components_total,scalar[5],auto[5],b.backend,scalar[5]/auto[5],parity);
 }
}
