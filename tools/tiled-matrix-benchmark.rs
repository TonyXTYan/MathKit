#[path="../rust/tiled_matrix.rs"] mod tiled;
use tiled::{Mode,tiled_matmul};
use std::time::Instant;
fn hash(v:&[f64])->u64{v.iter().fold(0xcbf29ce484222325,|a,x|(a^x.to_bits()).wrapping_mul(1099511628211))}
fn main(){
 println!("simd_available={} available_parallelism={}",tiled::simd_available(),std::thread::available_parallelism().map(|x|x.get()).unwrap_or(1));
 for &(m,k,n) in &[(64,64,64),(143,119,97),(128,128,128),(256,256,256),(384,384,384)]{
  let mut seed=150_u64;let mut sample=||{seed=seed.wrapping_mul(6364136223846793005).wrapping_add(1);(((seed>>32)%2049) as f64-1024.)/1024.};
  let a:Vec<_>=(0..m*k).map(|_|sample()).collect();let b:Vec<_>=(0..k*n).map(|_|sample()).collect();
  let base=tiled_matmul(&a,&b,m,k,n,32,Mode::Scalar,1).unwrap();let expected=hash(&base.values);let expected_recovered=base.recovered;
  let modes=[(Mode::Scalar,1),(Mode::Auto,1),(Mode::Auto,4)];let mut times=[Vec::<f64>::new(),Vec::new(),Vec::new()];let mut labels=[("",0);3];
  for round in 0..10{for idx in 0..3{let j=(idx+round)%3;let(mode,workers)=modes[j];let start=Instant::now();let out=tiled_matmul(&a,&b,m,k,n,32,mode,workers).unwrap();let elapsed=start.elapsed().as_secs_f64()*1000.;
   assert_eq!(hash(&out.values),expected);assert!(out.values.iter().zip(&base.values).all(|(a,b)|a.to_bits()==b.to_bits()));assert_eq!(out.recovered,expected_recovered);labels[j]=(out.mode,out.workers);if round>=3{times[j].push(elapsed);}
  }}
  for j in 0..3{times[j].sort_by(|a,b|a.partial_cmp(b).unwrap());println!("{}x{}x{} requested={:?}/{} actual={}/{} median_ms={:.6} min_ms={:.6} max_ms={:.6} speedup={:.3} products={} recovered={} checksum={:016x}",m,k,n,modes[j].0,modes[j].1,labels[j].0,labels[j].1,times[j][3],times[j][0],times[j][6],times[0][3]/times[j][3],m*k*n,expected_recovered,expected);}
 }
}
