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
    let power:Vec<Vec<f64>>=frames.iter().map(|r|r[..f/2+1].iter().enumerate().map(|(k,&[x,y])|if k==0||f%2==0&&k==f/2{(x*x+y*y)*f as f64/p.window_power}else{2.*(x*x+y*y)*f as f64/p.window_power}).collect()).collect();
    let density=power.iter().map(|r|r.iter().map(|v|v*f as f64/c.sample_rate).collect()).collect();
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
#[derive(Debug)]pub struct ConvolutionResult{pub samples:Vec<f64>,pub fft_length:usize,pub backend:&'static str}
fn convolution(a:&[f64],b:&[f64],circular:bool,mode:Backend)->Checked<ConvolutionResult>{
    real_input(a,4096)?;real_input(b,4096)?;
    if circular&&a.len()!=b.len(){return Err("circular length mismatch")}
    let n=if circular{a.len()}else{a.len()+b.len()-1};let f=if circular{n}else{n.next_power_of_two()};
    if !f.is_power_of_two()&&f>256{return Err("unsupported circular length")}
    let sa=a.iter().map(|v|v.abs()).fold(0.,f64::max);let sb=b.iter().map(|v|v.abs()).fold(0.,f64::max);let sa=if sa==0.{1.}else{sa};let sb=if sb==0.{1.}else{sb};
    let (x,_)=real_transform(&(0..f).map(|i|if i<a.len(){a[i]/sa}else{0.}).collect::<Vec<_>>(),mode)?;
    let (y,_)=real_transform(&(0..f).map(|i|if i<b.len(){b[i]/sb}else{0.}).collect::<Vec<_>>(),mode)?;
    let z=x.iter().zip(&y).map(|(&[r,i],&[u,v])|[f as f64*(r*u-i*v),f as f64*(r*v+i*u)]).collect::<Vec<_>>();
    let (z,backend)=transform(&z,true,mode)?;let samples:Vec<_>=z[..n].iter().map(|v|v[0]*sa*sb).collect();
    if samples.iter().any(|v|!v.is_finite()){return Err("nonfinite convolution")}
    Ok(ConvolutionResult{samples,fft_length:f,backend})
}
pub fn linear_convolution(a:&[f64],b:&[f64],mode:Backend)->Checked<ConvolutionResult>{convolution(a,b,false,mode)}
pub fn circular_convolution(a:&[f64],b:&[f64],mode:Backend)->Checked<ConvolutionResult>{convolution(a,b,true,mode)}
