// Complete batched STFT and inverse benchmark, including inherited FFT runtime.
#[path="../rust/time_frequency.rs"] mod tf;
use tf::{stft,inverse_stft,Backend,Window,Boundary,StftConfig};
use std::time::Instant;
fn main(){
 let x=(0..8192).map(|i|(i as f64*0.317).sin()+0.2*(i as f64*0.193).cos()).collect::<Vec<_>>();
 let c=StftConfig{frame_length:512,hop:256,fft_length:512,sample_rate:16384.,window:Window::Hann,boundary:Boundary::Zero,center:true,mode:Backend::Scalar};
 let mut ca=c;ca.mode=Backend::Auto;
 let a=stft(&x,c).unwrap();let b=stft(&x,ca).unwrap();
 assert_eq!(a.frames.len(),b.frames.len());
 let err=a.frames.iter().zip(&b.frames).flat_map(|(r,s)|r.iter().zip(s).flat_map(|(u,v)|[(u[0]-v[0]).abs(),(u[1]-v[1]).abs()])).fold(0f64,f64::max);
 let inv=inverse_stft(&b.frames,x.len(),ca).unwrap();let back=inv.samples.iter().zip(&x).map(|(a,b)|(a-b).abs()).fold(0f64,f64::max);assert!(err<2e-12&&back<2e-12);
 let run=|cfg:StftConfig|{let t=Instant::now();let r=stft(std::hint::black_box(&x),cfg).unwrap();let y=inverse_stft(&r.frames,x.len(),cfg).unwrap();std::hint::black_box(y.samples);t.elapsed().as_secs_f64()*1e6};
 for _ in 0..4{run(c);run(ca);}
 let(mut scalar,mut auto)=(vec![],vec![]);for i in 0..21{if i%2==0{scalar.push(run(c));auto.push(run(ca));}else{auto.push(run(ca));scalar.push(run(c));}}
 scalar.sort_by(|a,b|a.partial_cmp(b).unwrap());auto.sort_by(|a,b|a.partial_cmp(b).unwrap());
 println!("N={} L={} H={} F={} frames={} auto={} scalar_us={:.3} auto_us={:.3} ratio={:.3} max_spectrum_component_error={:.6e} max_inverse_error={:.6e}",x.len(),c.frame_length,c.hop,c.fft_length,a.frames.len(),b.backend,scalar[10],auto[10],scalar[10]/auto[10],err,back);
}
