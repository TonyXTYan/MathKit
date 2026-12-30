//! Bounded real sampled spectra and lock-in. See docs/signal-processing.md.
#[path="fourier.rs"]
#[allow(dead_code)]
mod fourier;
type Checked<T> = Result<T, &'static str>;
const MAX_SAMPLES:usize=2048;
const MAX_VALUE:f64=1e100;
const TAU:f64=std::f64::consts::TAU;

fn bound(x:f64,lo:f64,hi:f64)->Checked<f64>{
    if x.is_finite() && x>=lo && x<=hi {Ok(x)}else{Err("Expected bounded finite real")}
}
fn size(n:usize)->Checked<usize>{
    if (1..=MAX_SAMPLES).contains(&n){Ok(n)}else{Err("Expected 1–2048 samples")}
}
fn data(x:&[f64])->Checked<()>{
    size(x.len())?;
    for &v in x {bound(v,-MAX_VALUE,MAX_VALUE)?;}
    Ok(())
}
#[derive(Clone,Copy,Debug,PartialEq,Eq)]
pub enum Window {Rectangular,Hann}
pub fn window_weights(n:usize,kind:Window)->Checked<Vec<f64>>{
    size(n)?;
    Ok((0..n).map(|j|if kind==Window::Rectangular||n==1{1.}
        else{(std::f64::consts::PI*j as f64/n as f64).sin().powi(2)}).collect())
}
#[derive(Debug,PartialEq)]
pub struct SpectrumBin {pub frequency:f64,pub x:f64,pub y:f64,pub amplitude:f64,pub power:f64}
#[derive(Debug,PartialEq)]
pub struct Spectrum {pub coherent_gain:f64,pub mean_square:f64,pub bins:Vec<SpectrumBin>}
pub fn real_spectrum(samples:&[f64],sample_rate:f64,kind:Window,fft_length:usize)->Checked<Spectrum>{
    data(samples)?;let fs=bound(sample_rate,1e-100,1e100)?;let n=samples.len();let l=size(fft_length)?;
    if l<n{return Err("FFT length must not truncate samples")}
    let weights=window_weights(n,kind)?;
    let total=weights.iter().sum::<f64>();
    let mut padded=vec![(0.,0.);l];
    for j in 0..n{padded[j].0=samples[j]*weights[j];}
    let bins=fourier::fourier_coefficients(&padded)?.into_iter().take(l/2+1).map(|(k,x,y)|{
        let factor=if k==0||(l%2==0 && k==l as i64/2){1.}else{2.};
        SpectrumBin{frequency:k as f64/l as f64*fs,x,y,
          amplitude:factor*x.hypot(y)*l as f64/total,power:factor*(x*x+y*y)*l as f64/n as f64}
    }).collect();
    Ok(Spectrum{coherent_gain:total/n as f64,mean_square:padded.iter().map(|p|p.0*p.0).sum::<f64>()/n as f64,bins})
}
pub fn alias_frequency(frequency:f64,sample_rate:f64)->Checked<f64>{
    let fs=bound(sample_rate,1e-100,1e100)?;
    if !frequency.is_finite()||(frequency/fs).abs()>(1u64<<30) as f64{return Err("Frequency/rate ratio out of bounds")}
    let mut f=frequency%fs;
    if f<=-fs/2.{f+=fs;}else if f>fs/2.{f-=fs;}
    Ok(if f==0.{0.}else{f})
}
fn smooth(samples:&[f64],a:f64,initial:f64)->Vec<f64>{
    let mut y=initial;
    samples.iter().map(|&x|{y=(1.-a)*y+a*x;y}).collect()
}
pub fn low_pass(samples:&[f64],alpha:f64,initial:f64)->Checked<Vec<f64>>{
    data(samples)?;
    Ok(smooth(samples,bound(alpha,1e-12,1.)?,bound(initial,-MAX_VALUE,MAX_VALUE)?))
}
pub fn high_pass(samples:&[f64],alpha:f64)->Checked<Vec<f64>>{
    Ok(samples.iter().zip(low_pass(samples,alpha,0.)?).map(|(&x,y)|x-y).collect())
}
#[derive(Debug,PartialEq)]
pub struct ComplexValue {pub x:f64,pub y:f64}
#[derive(Debug,PartialEq)]
pub struct FilterResponse {pub low:ComplexValue,pub high:ComplexValue,pub noise_gain:f64}
pub fn filter_response(alpha:f64,frequency:f64)->Checked<FilterResponse>{
    let a=bound(alpha,1e-12,1.)?;let angle=TAU*bound(frequency,-0.5,0.5)?;let p=1.-a;
    let re=a+2.*p*(angle/2.).sin().powi(2);let im=p*angle.sin();let norm=re*re+im*im;
    let x=a*re/norm;let y=-a*im/norm;
    Ok(FilterResponse{low:ComplexValue{x,y},high:ComplexValue{x:1.-x,y:-y},noise_gain:a/(2.-a)})
}
#[derive(Debug,PartialEq)]
pub struct Quadrature {pub x:f64,pub y:f64,pub amplitude:f64,pub phase:f64}
fn quadrature(x:f64,y:f64)->Quadrature{
    Quadrature{x,y,amplitude:x.hypot(y),phase:if x==0.&&y==0.{0.}else{y.atan2(x)}}
}
#[derive(Debug,PartialEq)]
pub struct LockIn {pub mixed_x:Vec<f64>,pub mixed_y:Vec<f64>,pub filtered:Vec<Quadrature>,pub coherent:Quadrature}
pub fn lock_in(samples:&[f64],frequency:f64,reference_phase:f64,alpha:f64)->Checked<LockIn>{
    data(samples)?;let f=bound(frequency,-0.5,0.5)?;
    let phase=bound(reference_phase,-std::f64::consts::PI,std::f64::consts::PI)?;
    let a=bound(alpha,1e-12,1.)?;
    let mut mx=Vec::new();let mut my=Vec::new();
    for (j,&x) in samples.iter().enumerate(){
        let (s,c)=(TAU*f*j as f64+phase).sin_cos();
        mx.push(2.*x*c);my.push(-2.*x*s);
    }
    let filtered=smooth(&mx,a,0.).into_iter().zip(smooth(&my,a,0.)).map(|(x,y)|quadrature(x,y)).collect();
    let coherent=quadrature(mx.iter().sum::<f64>()/samples.len() as f64,my.iter().sum::<f64>()/samples.len() as f64);
    Ok(LockIn{mixed_x:mx,mixed_y:my,filtered,coherent})
}

#[cfg(test)]
mod tests{
    use super::*;
    fn near(a:f64,b:f64){assert!((a-b).abs()<=3e-12*b.abs().max(1.),"{} != {}",a,b);}
    fn q(v:Quadrature)->[f64;3]{[v.x,v.y,v.amplitude]}
    fn nums(v:&[&str])->Vec<f64>{v.iter().map(|s|s.parse().unwrap()).collect()}
    fn evaluate(kind:&str,args:&[&str])->Vec<f64>{
        if kind=="spectrum"{
            let w=if args[0]=="hann"{Window::Hann}else{Window::Rectangular};
            let s=real_spectrum(&nums(&args[3..]),args[1].parse().unwrap(),w,args[2].parse().unwrap()).unwrap();
            near(s.bins.iter().map(|b|b.power).sum(),s.mean_square);
            let mut v=vec![s.coherent_gain,s.mean_square];
            for b in s.bins{v.extend([b.frequency,b.x,b.y,b.amplitude,b.power]);}
            return v
        }
        let a=nums(args);
        match kind{
            "filter"=>{let mut v=low_pass(&a[2..],a[0],a[1]).unwrap();v.extend(high_pass(&a[2..],a[0]).unwrap());v},
            "alias"=>vec![alias_frequency(a[0],a[1]).unwrap()],
            "response"=>{let r=filter_response(a[0],a[1]).unwrap();vec![r.low.x,r.low.y,r.high.x,r.high.y,r.noise_gain]},
            "lockin"=>{let r=lock_in(&a[3..],a[0],a[1],a[2]).unwrap();let mut v=r.mixed_x;v.extend(r.mixed_y);for p in r.filtered{v.extend(q(p));}v.extend(q(r.coherent));v},
            _=>panic!("Unknown case")
        }
    }
    #[test]fn fixtures(){
        for line in include_str!("../tests/analysis/signal-fixtures.txt").lines(){
            let f:Vec<_>=line.split('|').collect();let args:Vec<_>=f[1].split(',').collect();
            let got=evaluate(f[0],&args);let want=nums(&f[2].split(',').collect::<Vec<_>>());
            assert_eq!(got.len(),want.len());
            for (a,b) in got.into_iter().zip(want){near(a,b);}
        }
    }
    #[test]fn calibration(){
        let f=3./32.;let phase=0.42;let reference=-0.30;
        let x:Vec<_>=(0..32).map(|j|2.5*(TAU*f*j as f64+phase+reference).cos()).collect();
        let r=lock_in(&x,f,reference,0.2).unwrap();
        near(r.coherent.amplitude,2.5);near(r.coherent.phase,phase);
        near(lock_in(&x,4./32.,reference,0.2).unwrap().coherent.amplitude,0.);
        let s=real_spectrum(&x,32.,Window::Hann,32).unwrap();let z=real_spectrum(&x,32.,Window::Hann,64).unwrap();
        near(s.bins[3].amplitude,2.5);near(z.bins[6].amplitude,2.5);
        near(z.mean_square,s.mean_square);near(z.bins.iter().map(|b|b.power).sum(),z.mean_square);
    }
    #[test]fn response_and_domain(){
        let a=0.2;let f=0.125;let r=filter_response(a,f).unwrap();
        let x:Vec<_>=(0..512).map(|j|(TAU*f*j as f64).cos()).collect();
        let y=low_pass(&x,a,0.).unwrap();let t=TAU*f*511.;
        near(y[511],r.low.x*t.cos()-r.low.y*t.sin());
        let mut impulse=vec![0.;512];impulse[0]=1.;
        near(low_pass(&impulse,a,0.).unwrap().iter().map(|x|x*x).sum(),r.noise_gain);
        near(low_pass(&[2.;3],0.25,0.).unwrap()[2],2.*(1.-0.75f64.powi(3)));
        assert!(window_weights(0,Window::Hann).is_err());
        assert!(real_spectrum(&[1.,2.],8.,Window::Hann,1).is_err());
        assert!(real_spectrum(&[1.],0.,Window::Hann,1).is_err());
        assert!(lock_in(&[1.],0.6,0.,0.2).is_err());
        assert!(lock_in(&[1.],0.2,4.,0.2).is_err());
        assert!(low_pass(&[1.],0.,0.).is_err());
        assert!(alias_frequency(2f64.powi(31),1.).is_err());
        assert_eq!(alias_frequency(-1e-100,1.).unwrap(),-1e-100);
        assert_eq!(alias_frequency(-4.,8.).unwrap(),4.);
        assert!(filter_response(1e-13,0.).is_err());
        assert!(real_spectrum(&[1e100,-1e100],8.,Window::Rectangular,2).unwrap().bins.iter().all(|b|b.power.is_finite()));
    }
    #[test] fn white_noise_ensemble(){
        let n=10;let a=0.25;let mut mean=0.;let mut second=0.;
        for mask in 0..1<<n {
            let x:Vec<_>=(0..n).map(|j|if mask>>j&1==1{1.}else{-1.}).collect();
            let y=low_pass(&x,a,0.).unwrap()[n-1];mean+=y;second+=y*y;
        }
        near(mean/(1<<n) as f64,0.);
        near(second/(1<<n) as f64,filter_response(a,0.).unwrap().noise_gain*(1.-(1.-a).powi(2*n as i32)));
    }
}
