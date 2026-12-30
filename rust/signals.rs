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
fn compensated_sum(values:&[f64])->f64{
    let(mut s,mut c)=(0.,0.);
    for &v in values{let t=s+v;c+=if f64::abs(s)>=v.abs(){(s-t)+v}else{(v-t)+s};s=t;}
    s+c
}
fn turn_pair(turns:f64,residual:f64)->(f64,f64){
    let r=turns%1.;let q=(4.*r).round() as i32;let quadrant=q.rem_euclid(4);
    // Remove the rounded quarter before adding the product residual.
    let delta=(r-q as f64/4.)+residual;
    if delta==0.{return [(1.,0.),(0.,1.),(-1.,0.),(0.,-1.)][quadrant as usize]}
    let(s,c)=(TAU*delta).sin_cos();
    match quadrant{0=>(c,s),1=>(-s,c),2=>(-c,-s),_=>(s,-c)}
}
fn sample_pair(f:f64,j:usize)->(f64,f64){
    let j=j as f64;let product=f*j;
    turn_pair(product.fract(),f.mul_add(j,-product))
}
fn reference_pair(phase:f64)->(f64,f64){
    if phase==0.{return (1.,0.)}
    if phase.abs()==std::f64::consts::PI{return (-1.,0.)}
    if phase==std::f64::consts::FRAC_PI_2{return (0.,1.)}
    if phase== -std::f64::consts::FRAC_PI_2{return (0.,-1.)}
    let(s,c)=phase.sin_cos();(c,s)
}
fn conditioning(v:f64,w:f64,d:f64)->f64{
    let scale=v.abs()+w.abs();if scale==0.{1.}else{d.abs()/scale}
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
    data(samples)?;let a=bound(alpha,1e-12,1.)?;let p=1.-a;
    let(mut low,mut high,mut previous)=(0.,0.,0.);
    Ok(samples.iter().map(|&x|{
        let delta=x-previous;let direct=x-low;let recursive=high+delta;
        high=p*(if conditioning(x,low,direct)>=conditioning(high,delta,recursive){direct}else{recursive});
        low=p*low+a*x;previous=x;high
    }).collect())
}
#[derive(Debug,PartialEq)]
pub struct ComplexValue {pub x:f64,pub y:f64}
#[derive(Debug,PartialEq)]
pub struct FilterResponse {pub low:ComplexValue,pub high:ComplexValue,pub noise_gain:f64}
pub fn filter_response(alpha:f64,frequency:f64)->Checked<FilterResponse>{
    let a=bound(alpha,1e-12,1.)?;let f=bound(frequency,-0.5,0.5)?;let p=1.-a;
    let sh=(std::f64::consts::PI*f).sin();let u=(2.*p*sh)*sh;let v=p*turn_pair(f,0.).1;let re=a+u;
    let t=v/re;let norm=1.+t*t;let ar=a/re;let ur=(2.*p*sh/re)*sh;
    let x=ar/norm;let y=-ar*t/norm;
    Ok(FilterResponse{low:ComplexValue{x,y},high:ComplexValue{x:(ur+t*t)/norm,y:ar*t/norm},noise_gain:a/(2.-a)})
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
    let(cr,sr)=reference_pair(phase);
    for (j,&x) in samples.iter().enumerate(){
        let(c,s)=sample_pair(f,j);
        mx.push(2.*x*(c*cr-s*sr));my.push(-2.*x*(s*cr+c*sr));
    }
    let filtered=smooth(&mx,a,0.).into_iter().zip(smooth(&my,a,0.)).map(|(x,y)|quadrature(x,y)).collect();
    let coherent=quadrature(compensated_sum(&mx)/samples.len() as f64,compensated_sum(&my)/samples.len() as f64);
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
    #[test] fn adverse_residuals(){
        let x=1e100;let a=1.-2f64.powi(-53);let p=1.-a;
        let relative=|v:f64,w:f64|assert!((v/w-1.).abs()<3e-12,"{} != {}",v,w);
        relative(high_pass(&[x],a).unwrap()[0],p*x);
        relative(high_pass(&[x;128],0.5).unwrap()[127],x*2f64.powi(-128));
        relative(high_pass(&[x,0.],1e-12).unwrap()[1],-(1.-1e-12)*1e-12*x);
        relative(high_pass(&[x,0.],a).unwrap()[1],-p*a*x);
        let r=filter_response(a,0.5).unwrap();relative(r.high.x,2.*p/(1.+p));assert_eq!(r.high.y,0.);
        relative(filter_response(a,0.125).unwrap().high.x,3.25176795283269e-17);
        let tiny=filter_response(1e-12,1e-162).unwrap();
        let t=(1.-1e-12)*2.*std::f64::consts::PI*1e-162/1e-12;
        relative(tiny.high.x,t*t+(2.*(1.-1e-12)*std::f64::consts::PI*1e-162/1e-12)*(std::f64::consts::PI*1e-162));
        relative(tiny.high.y,t);relative(filter_response(1e-12,-1e-162).unwrap().high.y,-t);
        relative(tiny.low.y,-t);relative(filter_response(1e-12,-1e-162).unwrap().low.y,t);
        let ny=0.5-2f64.powi(-54);let ny_imag=0.2*0.8*TAU*2f64.powi(-54)/1.8f64.powi(2);
        relative(filter_response(0.2,ny).unwrap().high.y,ny_imag);relative(filter_response(0.2,-ny).unwrap().high.y,-ny_imag);
        relative(filter_response(0.2,ny).unwrap().low.y,-ny_imag);relative(filter_response(0.2,-ny).unwrap().low.y,ny_imag);
        relative(lock_in(&[0.,1.],0.25+2f64.powi(-54),0.,0.5).unwrap().mixed_x[1],-2.*TAU*2f64.powi(-54));
        // The exact stored 1/12 is 1/12 - 2^-56/3; keep the
        // nonzero offset even when f*j rounds to a cardinal.
        let f=1./12.;let step=2f64.powi(-56);
        let sample=|freq:f64,j:usize|{let mut v=vec![0.;j+1];v[j]=x;lock_in(&v,freq,0.,0.5).unwrap()};
        for sign in [-1.,1.]{
            relative(sample(sign*f,3).mixed_x[3],2.*x*(TAU*step).sin());
            relative(sample(sign*f,6).mixed_y[6],-sign*2.*x*(TAU*2.*step).sin());
            relative(sample(sign*f,9).mixed_x[9],-2.*x*(TAU*3.*step).sin());
            relative(sample(sign*f,12).mixed_y[12],sign*2.*x*(TAU*4.*step).sin());
            relative(sample(sign*(f+step),3).mixed_x[3],-2.*x*(TAU*2.*step).sin());
            assert_eq!(sample(sign*0.25,3).mixed_x[3],0.);
            assert_eq!(sample(sign*0.25,4).mixed_y[4],0.);
            relative(sample(sign*0.125,1).mixed_x[1],2f64.sqrt()*x);
        }
        for l in [3,8]{
            let s=real_spectrum(&[x,1.,-x],1.,Window::Rectangular,l).unwrap();let b=&s.bins[0];
            relative(b.x,1./l as f64);relative(b.amplitude,1./3.);relative(b.power,1./(3.*l as f64));
        }
        let s=real_spectrum(&[1e-150,-1e-150],2.,Window::Rectangular,2).unwrap();
        relative(s.mean_square,1e-300);relative(s.bins[1].power,1e-300);
        relative(s.bins[1].amplitude,1e-150);assert_eq!(s.bins[1].y,0.);
        relative(lock_in(&[x,1.,-x],0.,0.,0.5).unwrap().coherent.x,2./3.);
        let q=lock_in(&[x,0.,-1.,0.,-x,0.,0.,0.],0.25,0.,0.5).unwrap().coherent;
        relative(q.x,0.25);assert_eq!(q.y,0.);
        relative(lock_in(&[1e-200],0.,0.,0.5).unwrap().coherent.amplitude,2e-200);
        assert_eq!(alias_frequency(0.5+2f64.powi(-53),1.).unwrap(),-0.5+2f64.powi(-53));
        assert_eq!(alias_frequency(-0.5+2f64.powi(-54),1.).unwrap(),-0.5+2f64.powi(-54));
        assert_eq!(alias_frequency(-0.5-2f64.powi(-53),1.).unwrap(),0.5-2f64.powi(-53));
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
