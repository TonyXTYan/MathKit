// Finite time-frequency reference using existing main DFT and #136 FFT.
#[path="radix2_fft.rs"] mod radix2_fft;
#[path="fourier.rs"] mod fourier;
pub use self::radix2_fft::{Backend,Sample};
use self::radix2_fft::radix2_fft_with_backend;
type Checked<T>=Result<T,&'static str>;
const LIMIT:f64=1e100;const MIN:f64=1e-150;const MAX_N:usize=16384;const MAX_FRAME:usize=2048;const MAX_FFT:usize=4096;const MAX_CELLS:usize=262144;
fn real_input(x:&[f64],cap:usize)->Checked<()>{if x.is_empty()||x.len()>cap||x.iter().any(|v|!v.is_finite()||v.abs()>LIMIT||(*v!=0.&&v.abs()<MIN)){Err("bad real samples")}else{Ok(())}}
fn sum(v:impl Iterator<Item=f64>)->f64{let(mut a,mut c)=(0f64,0.);for v in v{let t=a+v;c+=if a.abs()>=v.abs(){(a-t)+v}else{(v-t)+a};a=t;}a+c}
fn transform(a:&[Sample],inverse:bool,mode:Backend)->Checked<(Vec<Sample>,&'static str)>{
    if a.len().is_power_of_two(){let r=radix2_fft_with_backend(a,inverse,mode)?;return Ok((r.values,r.backend))}
    if mode==Backend::Simd{return Err("direct fallback has no SIMD mode")}
    let n=a.len() as f64;
    let x:Vec<_>=a.iter().map(|p|(p[0],if inverse{-p[1]}else{p[1]})).collect();
    let t=fourier::fourier_coefficients(&x)?;
    Ok((t.iter().map(|&(_,x,y)|if inverse{[x*n,-y*n]}else{[x,y]}).collect(),"direct"))
}
fn real_transform(a:&[f64],mode:Backend)->Checked<(Vec<Sample>,&'static str)>{
    let n=a.len();let (mut f,backend)=transform(&a.iter().map(|&v|[v,0.]).collect::<Vec<_>>(),false,mode)?;
    f[0]=[sum(a.iter().copied())/n as f64,0.];
    if n%2==0{f[n/2]=[sum(a.iter().enumerate().map(|(i,&v)|if i%2==0{v}else{-v}))/n as f64,0.]}
    for k in 1..(n+1)/2{let r=(f[k][0]+f[n-k][0])/2.;let i=(f[k][1]-f[n-k][1])/2.;f[k]=[r,i];f[n-k]=[r,-i];}
    Ok((f,backend))
}
#[derive(Clone,Copy,Debug,PartialEq,Eq)]pub enum Window{Rectangular,Hann,Hamming}
#[derive(Clone,Copy,Debug,PartialEq,Eq)]pub enum Boundary{Zero,Valid}
#[derive(Clone,Copy,Debug)]pub struct StftConfig{pub frame_length:usize,pub hop:usize,pub fft_length:usize,pub sample_rate:f64,pub window:Window,pub boundary:Boundary,pub center:bool,pub mode:Backend}
pub fn frame_window(n:usize,kind:Window)->Checked<Vec<f64>>{
    if n==0||n>MAX_FRAME{return Err("bad frame window")}
    Ok((0..n).map(|j|if kind==Window::Rectangular||n==1{1.}else{let s=(std::f64::consts::PI*j as f64/n as f64).sin().powi(2);if kind==Window::Hann{s}else{0.08+0.92*s}}).collect())
}
#[derive(Debug)]pub struct FramePlan{pub starts:Vec<i64>,pub times:Vec<f64>,pub window_weights:Vec<f64>,pub window_power:f64,pub frequency_hz:Vec<f64>}
fn plan(n:usize,c:StftConfig)->Checked<FramePlan>{
    let StftConfig{frame_length:l,hop,fft_length:f,sample_rate:fs,window,boundary,center,mode}=c;
    if n==0||n>MAX_N||l==0||l>MAX_FRAME||hop==0||hop>MAX_FFT||f<l||f>MAX_FFT||(!f.is_power_of_two()&&f>256)||!(1e-12..=1e12).contains(&fs)||(boundary==Boundary::Valid&&center)||(!f.is_power_of_two()&&mode==Backend::Simd){return Err("bad STFT plan")}
    let w=frame_window(l,window)?;let first=if center{-((l/2) as i64)}else{0};
    let last=if boundary==Boundary::Valid{if n<l{return Err("empty STFT plan")}(n-l)/hop}else if center{(n-1+hop-1)/hop}else{(n-1)/hop};
    if (last+1)*f>MAX_CELLS{return Err("oversized STFT plan")}
    let starts:Vec<_>=(0..=last).map(|i|first+(i*hop) as i64).collect();let times=starts.iter().map(|&s|(s as f64+(l-1) as f64/2.)/fs).collect();
    let window_power=sum(w.iter().map(|v|v*v));let frequency_hz=(0..=f/2).map(|k|k as f64*fs/f as f64).collect();
    Ok(FramePlan{starts,times,window_weights:w,window_power,frequency_hz})
}
#[derive(Debug)]pub struct StftResult{pub plan:FramePlan,pub frames:Vec<Vec<Sample>>,pub power:Vec<Vec<f64>>,pub density:Vec<Vec<f64>>,pub signal_length:usize,pub config:StftConfig,pub bin_width_hz:f64,pub backend:&'static str}
pub fn stft(x:&[f64],c:StftConfig)->Checked<StftResult>{
    real_input(x,MAX_N)?;let p=plan(x.len(),c)?;let f=c.fft_length;let l=c.frame_length;let mut frames=vec![];let mut backend="direct";
    for &s in &p.starts{let a=(0..f).map(|j|{let k=s+j as i64;if j<l&&k>=0&&k<x.len() as i64{x[k as usize]*p.window_weights[j]}else{0.}}).collect::<Vec<_>>();
        let (y,b)=real_transform(&a,c.mode)?;frames.push(y);backend=b;}
    let amplitude:Vec<Vec<f64>>=frames.iter().map(|r|r[..f/2+1].iter().enumerate().map(|(k,&[x,y])|x.hypot(y)*((if k==0||f%2==0&&k==f/2{1.}else{2.})*f as f64/p.window_power).sqrt()).collect()).collect();
    let power=amplitude.iter().map(|r|r.iter().map(|v|v*v).collect()).collect();let density=amplitude.iter().map(|r|r.iter().map(|v|(v*(f as f64/c.sample_rate).sqrt()).powi(2)).collect()).collect();
    Ok(StftResult{plan:p,frames,power,density,signal_length:x.len(),config:c,bin_width_hz:c.sample_rate/f as f64,backend})
}
fn max_abs(a:&[Sample])->f64{a.iter().flatten().map(|v|v.abs()).fold(0.,f64::max)}
fn check_frame(f:&[Sample],n:usize)->Checked<()>{
    if f.len()!=n||f.iter().flatten().any(|v|!v.is_finite()||v.abs()>2e100){return Err("bad inverse frame")}
    for k in 0..n{let r=f[(n-k)%n];if f[k][0]!=r[0]||f[k][1]!=-r[1]{return Err("non-Hermitian inverse frame")}}
    Ok(())
}
#[derive(Debug)]pub struct InverseStftResult{pub samples:Vec<f64>,pub coverage:Vec<f64>,pub min_coverage:f64,pub max_coverage:f64,pub backend:&'static str}
pub fn inverse_stft(frames:&[Vec<Sample>],n:usize,c:StftConfig)->Checked<InverseStftResult>{
    let p=plan(n,c)?;if frames.len()!=p.starts.len(){return Err("inverse frame count")}
    let(mut num,mut cor,mut coverage)=(vec![0f64;n],vec![0f64;n],vec![0f64;n]);let mut backend="direct";
    for (&start,f) in p.starts.iter().zip(frames){check_frame(f,c.fft_length)?;let (y,b)=transform(f,true,c.mode)?;backend=b;
        let sc=max_abs(&y);let sc=if sc==0.{1.}else{sc};if y.iter().any(|v|v[1].abs()>1e-10*sc){return Err("nonreal inverse frame")}
        for j in 0..c.frame_length{let k=start+j as i64;if k<0||k>=n as i64{continue}let k=k as usize;
            let w=p.window_weights[j];let v=w*y[j][0];let t=num[k]+v;cor[k]+=if num[k].abs()>=v.abs(){(num[k]-t)+v}else{(v-t)+num[k]};num[k]=t;coverage[k]+=w*w;
        }
    }
    let min=coverage.iter().copied().fold(f64::INFINITY,f64::min);let max=coverage.iter().copied().fold(0.,f64::max);
    if !(min>1e-12*max){return Err("unresolved overlap-add coverage")}
    let samples:Vec<_>=num.iter().zip(&cor).zip(&coverage).map(|((v,c),d)|(v+c)/d).collect();
    if samples.iter().any(|v|!v.is_finite()){return Err("nonfinite synthesis")}
    Ok(InverseStftResult{samples,coverage,min_coverage:min,max_coverage:max,backend})
}
#[derive(Debug)]pub struct ConvolutionResult{pub samples:Vec<f64>,pub fft_length:usize,pub backend:&'static str,pub direct_reference:bool,pub corrections:usize,pub reference_residual:Option<f64>}
fn convolution(a:&[f64],b:&[f64],circular:bool,mode:Backend)->Checked<ConvolutionResult>{
    real_input(a,4096)?;real_input(b,4096)?;
    if circular&&a.len()!=b.len(){return Err("circular length mismatch")}
    let n=if circular{a.len()}else{a.len()+b.len()-1};let f=if circular{n}else{n.next_power_of_two()};
    if !f.is_power_of_two()&&f>256{return Err("unsupported circular length")}
    let sa=a.iter().map(|v|v.abs()).fold(0.,f64::max);let sb=b.iter().map(|v|v.abs()).fold(0.,f64::max);let sa=if sa==0.{1.}else{sa};let sb=if sb==0.{1.}else{sb};
    let (x,_)=real_transform(&(0..f).map(|i|if i<a.len(){a[i]/sa}else{0.}).collect::<Vec<_>>(),mode)?;
    let (y,_)=real_transform(&(0..f).map(|i|if i<b.len(){b[i]/sb}else{0.}).collect::<Vec<_>>(),mode)?;
    let z=x.iter().zip(&y).map(|(&[r,i],&[u,v])|[f as f64*(r*u-i*v),f as f64*(r*v+i*u)]).collect::<Vec<_>>();
    let (z,backend)=transform(&z,true,mode)?;let scale=sa*sb;let mut samples:Vec<_>=z[..n].iter().map(|v|v[0]*scale).collect();
    if samples.iter().any(|v|!v.is_finite()){return Err("nonfinite convolution")}
    let direct=a.len()*b.len()<=65536;let mut corrections=0;let mut reference_residual=if direct{Some(0f64)}else{None};
    if direct{for k in 0..n{
        let lo=if circular{0}else{k.saturating_sub(b.len()-1)};let hi=if circular{a.len()-1}else{k.min(a.len()-1)};
        let r=sum((lo..=hi).map(|i|a[i]*b[if circular{(k+n-i)%n}else{k-i}]));
        let d=(samples[k]-r).abs();reference_residual=Some(reference_residual.unwrap().max(d/scale));
        if d>5e-10*samples[k].abs().max(r.abs()){samples[k]=r;corrections+=1;}
    }}
    Ok(ConvolutionResult{samples,fft_length:f,backend,direct_reference:direct,corrections,reference_residual})
}
pub fn linear_convolution(a:&[f64],b:&[f64],mode:Backend)->Checked<ConvolutionResult>{convolution(a,b,false,mode)}
pub fn circular_convolution(a:&[f64],b:&[f64],mode:Backend)->Checked<ConvolutionResult>{convolution(a,b,true,mode)}
#[cfg(test)]mod tests{
use super::*;
fn arr(s:&str)->Vec<f64>{s.split(',').map(|x|x.parse().unwrap()).collect()}
fn sc(v:&[f64])->f64{let s=v.iter().map(|v|v.abs()).fold(0.,f64::max);if s==0.{1.}else{s}}
fn close(a:&[f64],b:&[f64],s:f64){assert_eq!(a.len(),b.len());for (&u,&v) in a.iter().zip(b){assert!((u-v).abs()<=3e-10*s+f64::from_bits(1),"{} vs {} scale {}",u,v,s)}}
fn cfg(l:usize,hop:usize,f:usize,fs:f64,window:Window,boundary:Boundary,center:bool)->StftConfig{StftConfig{frame_length:l,hop,fft_length:f,sample_rate:fs,window,boundary,center,mode:Backend::Auto}}
#[test]fn fixtures(){for f in std::fs::read_dir("tests/fixtures").unwrap(){let p=f.unwrap().path();if !p.file_name().unwrap().to_string_lossy().starts_with("time-frequency-"){continue}for line in std::fs::read_to_string(p).unwrap().lines(){
 let x=line.split('|').collect::<Vec<_>>();
 if x[0]=="C"{let a=arr(x[2]);let b=arr(x[3]);let r=if x[1]=="1"{circular_convolution(&a,&b,Backend::Auto)}else{linear_convolution(&a,&b,Backend::Auto)}.unwrap();close(&r.samples,&arr(x[4]),sc(&a)*sc(&b));continue}
 let a=arr(x[1]);let l=x[2].parse().unwrap();let hop=x[3].parse().unwrap();let f=x[4].parse().unwrap();let fs=x[5].parse().unwrap();
 let w=match x[6]{"rectangular"=>Window::Rectangular,"hann"=>Window::Hann,_=>Window::Hamming};
 let c=cfg(l,hop,f,fs,w,if x[7]=="valid"{Boundary::Valid}else{Boundary::Zero},x[8]=="1");
 let g=stft(&a,c).unwrap();assert_eq!(g.plan.starts,arr(x[10]).iter().map(|v|*v as i64).collect::<Vec<_>>());
 close(&g.frames.iter().flatten().flatten().copied().collect::<Vec<_>>(),&arr(x[11]),sc(&a));let pow=arr(x[12]);let den=arr(x[13]);close(&g.power.iter().flatten().copied().collect::<Vec<_>>(),&pow,sc(&pow));close(&g.density.iter().flatten().copied().collect::<Vec<_>>(),&den,sc(&den));
 for frame in &g.frames{check_frame(frame,f).unwrap();}
 if x[9]=="1"{let inv=inverse_stft(&g.frames,a.len(),c).unwrap();close(&inv.samples,&a,sc(&a));let cov=arr(x[14]);close(&inv.coverage,&cov,sc(&cov))}
 else{assert_eq!(inverse_stft(&g.frames,a.len(),c).unwrap_err(),"unresolved overlap-add coverage")}
}}}
#[test]fn guards_units_simd(){
 let tm=stft(&[1.,2.,3.,4.,5.],cfg(4,2,8,10.,Window::Hann,Boundary::Zero,true)).unwrap();assert_eq!(tm.plan.starts,vec![-2,0,2]);close(&tm.plan.times,&[-0.05,0.15,0.35],1.);close(&tm.plan.frequency_hz,&[0.,1.25,2.5,3.75,5.],5.);
 let c=cfg(4,4,4,16.,Window::Rectangular,Boundary::Valid,false);let s=stft(&[1.,-1.,1.,-1.],c).unwrap();assert_eq!(s.frames[0],vec![[0.,0.],[0.,0.],[1.,0.],[0.,0.]]);close(&s.power[0],&[0.,0.,1.],1.);close(&s.density[0],&[0.,0.,0.25],1.);assert_eq!(s.plan.frequency_hz,vec![0.,4.,8.]);
 let c=cfg(1,1,4096,1e-12,Window::Rectangular,Boundary::Zero,true);let one=stft(&[1e-150],c).unwrap();close(&[one.density[0][0]],&[1e-288],1e-288);close(&inverse_stft(&one.frames,1,c).unwrap().samples,&[1e-150],1e-150);
 let x=(0..8).map(|j|(2.*std::f64::consts::PI*2.*j as f64/8.+0.3).cos()).collect::<Vec<_>>();let a=stft(&x,cfg(8,8,8,8.,Window::Rectangular,Boundary::Valid,false)).unwrap();let b=stft(&x,cfg(8,8,16,8.,Window::Rectangular,Boundary::Valid,false)).unwrap();
 close(&a.frames[0].iter().flatten().map(|v|v*8.).collect::<Vec<_>>(),&b.frames[0].iter().step_by(2).flatten().map(|v|v*16.).collect::<Vec<_>>(),8.);
 close(&[sum(a.power[0].iter().copied()),sum(b.power[0].iter().copied())],&[0.5,0.5],1.);
 let dc=stft(&[1e100,1.,-1e100],cfg(3,3,3,1.,Window::Rectangular,Boundary::Valid,false)).unwrap();assert_eq!(dc.frames[0][0][0],1./3.);
 let aa=(0..16).map(|j|(2.*std::f64::consts::PI*3.*j as f64/16.+0.2).cos()).collect::<Vec<_>>();let bb=(0..16).map(|j|(2.*std::f64::consts::PI*19.*j as f64/16.+0.2).cos()).collect::<Vec<_>>();let c=cfg(8,4,8,16.,Window::Hann,Boundary::Zero,true);close(&stft(&aa,c).unwrap().power.iter().flatten().copied().collect::<Vec<_>>(),&stft(&bb,c).unwrap().power.iter().flatten().copied().collect::<Vec<_>>(),1.);
 let cancel=linear_convolution(&[1e100,1.,-1e100],&[1.,1.,1.],Backend::Auto).unwrap();assert_eq!(cancel.samples[2],1.);assert!(cancel.direct_reference&&cancel.corrections>0);
 let big=linear_convolution(&vec![1.;300],&vec![1.;300],Backend::Auto).unwrap();assert!(!big.direct_reference&&big.reference_residual.is_none());close(&[big.samples[299]],&[300.],300.);
 assert_eq!(frame_window(1,Window::Hann).unwrap(),vec![1.]);
 for x in [vec![],vec![f64::NAN],vec![1e-151]].iter(){assert!(stft(x,c).is_err())}
 for bad in [cfg(0,1,1,1.,Window::Hann,Boundary::Zero,true),cfg(1,0,1,1.,Window::Hann,Boundary::Zero,true),cfg(2,1,1,1.,Window::Hann,Boundary::Zero,true),cfg(1,1,257,1.,Window::Hann,Boundary::Zero,true),cfg(1,1,1,f64::INFINITY,Window::Hann,Boundary::Zero,true),cfg(1,1,1,1.,Window::Hann,Boundary::Valid,true)].iter(){assert!(stft(&[1.],*bad).is_err())}
 assert!(stft(&vec![1.;1000],cfg(2048,1,4096,1.,Window::Hann,Boundary::Zero,true)).is_err());
 assert!(circular_convolution(&[1.],&[1.,2.],Backend::Scalar).is_err());assert!(circular_convolution(&vec![1.;257],&vec![1.;257],Backend::Scalar).is_err());
 assert!(inverse_stft(&[],2,c).is_err());assert!(inverse_stft(&[vec![[1.,1.]]],1,cfg(1,1,1,1.,Window::Hann,Boundary::Zero,true)).is_err());
 let c=cfg(3,1,4,1.,Window::Rectangular,Boundary::Zero,true);let mut g=stft(&[1.,2.,3.],c).unwrap();g.frames[0][1][0]+=1e-14;assert_eq!(inverse_stft(&g.frames,3,c).unwrap_err(),"non-Hermitian inverse frame");
 // Actual inherited scalar/AVX path on a batched, centered STFT.
 let t=(0..8192).map(|i|(i as f64*0.317).sin()+0.2*(i as f64*0.193).cos()).collect::<Vec<_>>();
 let mut c=cfg(512,256,512,16384.,Window::Hann,Boundary::Zero,true);c.mode=Backend::Scalar;let g=stft(&t,c).unwrap();assert_eq!(g.backend,"scalar");
 c.mode=Backend::Auto;let h=stft(&t,c).unwrap();assert_eq!(h.backend,if radix2_fft::simd_available(){"avx"}else{"scalar"});close(&g.frames.iter().flatten().flatten().copied().collect::<Vec<_>>(),&h.frames.iter().flatten().flatten().copied().collect::<Vec<_>>(),2.);
 close(&inverse_stft(&h.frames,t.len(),c).unwrap().samples,&t,2.);
 if radix2_fft::simd_available(){c.mode=Backend::Simd;let h=stft(&t,c).unwrap();assert_eq!(h.backend,"avx");}
}
}
