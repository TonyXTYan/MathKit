//! Bounded numerical unilateral Laplace pairs and causal analytic/discrete response.
type Res<T> = Result<T,&'static str>;
pub type Complex = (f64,f64);
fn bounded(x:f64,lo:f64,hi:f64)->Res<f64>{if x.is_finite()&&x>=lo&&x<=hi{Ok(x)}else{Err("outside numerical domain")}}
fn rate(a:f64)->Res<f64>{bounded(a,-50.,50.)}
fn vrate(a:f64)->Res<f64>{bounded(a,-20.,20.)}
fn time(t:f64)->Res<f64>{bounded(t,-10.,10.)}
fn ptime(t:f64)->Res<f64>{bounded(t,0.,10.)}
fn mul(x:Complex,y:Complex)->Complex{(x.0*y.0-x.1*y.1,x.0*y.1+x.1*y.0)}
fn scalar(x:Complex,k:f64)->Complex{(x.0*k,x.1*k)}
fn reciprocal(x:f64,y:f64)->Res<Complex>{
    let r=x.hypot(y);if r<1e-12{return Err("pole separation below 1e-12")}
    let d=r*r;Ok((x/d,-y/d))
}
fn shift(a:f64,sigma:f64,omega:f64)->Res<f64>{
    rate(a)?;bounded(sigma,-1000.,1000.)?;bounded(omega,-1000.,1000.)?;
    if sigma<=a{return Err("outside unilateral ROC")}
    Ok(sigma-a)
}
pub fn laplace_exponential_polynomial(a:f64,k:usize,sigma:f64,omega:f64)->Res<Complex>{
    let d=shift(a,sigma,omega)?;
    if k>8{return Err("degree bound")}
    let z=reciprocal(d,omega)?;let mut w=z;
    for j in 1..=k{w=scalar(mul(w,z),j as f64)}
    Ok(w)
}
#[derive(Clone,Copy,Debug)]
pub enum Oscillation{Cos,Sin}
pub fn laplace_oscillation(kind:Oscillation,a:f64,freq:f64,sigma:f64,omega:f64)->Res<Complex>{
    let d=shift(a,sigma,omega)?;rate(freq)?;
    if freq==0.{return match kind{Oscillation::Sin=>Ok((0.,0.)),Oscillation::Cos=>reciprocal(d,omega)}}
    let prod=mul(reciprocal(d,omega-freq)?,reciprocal(d,omega+freq)?);
    Ok(match kind{Oscillation::Cos=>mul((d,omega),prod),Oscillation::Sin=>scalar(prod,freq)})
}
pub fn causal_green(a:f64,t:f64,tau:f64)->Res<f64>{
    rate(a)?;time(t)?;time(tau)?;let dt=t-tau;
    if dt>10.{return Err("causal lag exceeds 10")}
    Ok(if dt<0.{0.}else{(a*dt).exp()})
}
fn exprel_negative(z:f64)->f64{
    if z.abs()<=1e-4{1.+z*(1./2.+z*(1./6.+z*(1./24.+z/120.)))}else{z.exp_m1()/z}
}
pub fn exponential_convolution(a:f64,b:f64,t:f64)->Res<f64>{
    rate(a)?;rate(b)?;time(t)?;
    Ok(if t<=0.{0.}else{(t*exprel_negative(-(a-b).abs()*t))*(a.max(b)*t).exp()})
}
pub fn first_order_response(a:f64,b:f64,y0:f64,t:f64)->Res<f64>{
    rate(a)?;rate(b)?;bounded(y0,-1e6,1e6)?;ptime(t)?;
    Ok(y0*(a*t).exp()+exponential_convolution(a,b,t)?)
}
pub fn volterra_exponential_response(a:f64,b:f64,lam:f64,t:f64)->Res<f64>{
    vrate(a)?;vrate(b)?;vrate(lam)?;ptime(t)?;
    let c=a+lam;let cv=exponential_convolution(c,b,t)?;
    Ok(if b>c{(c*t).exp()+(b-a)*cv}else{(b*t).exp()+lam*cv})
}
#[derive(Debug,Clone)]
pub struct VolterraGrid{
    pub times:Vec<f64>,pub values:Vec<f64>,pub auxiliary:Vec<f64>,pub step:f64,
    pub homogeneous_multiplier:f64,pub contractive:bool,
}
pub fn volterra_exponential_grid(a:f64,b:f64,lam:f64,tmax:f64,steps:usize)->Res<VolterraGrid>{
    vrate(a)?;vrate(b)?;vrate(lam)?;bounded(tmax,1e-10,10.)?;
    if !(1..=4096).contains(&steps){return Err("grid step bound")}
    let h=tmax/(steps as f64);let r=(a*h).exp();let q=r*(1.+lam*h);
    let mut times=Vec::with_capacity(steps+1);let mut values=Vec::with_capacity(steps+1);
    let mut auxiliary=Vec::with_capacity(steps+1);let mut z=0.;
    for i in 0..=steps{let t=i as f64*h;let f=(b*t).exp();let y=f+lam*z;
        times.push(t);values.push(y);auxiliary.push(z);
        if i<steps{z=q*z+(r*h)*f}
    }
    Ok(VolterraGrid{times,values,auxiliary,step:h,homogeneous_multiplier:q,contractive:q.abs()<1.})
}

#[derive(Clone,Copy,Debug)]
pub enum TransformFamily{Polynomial(usize),Cos(f64),Sin(f64)}
#[derive(Clone,Debug,PartialEq)]
pub struct TransformInfo{
    // None represents the entire plane for the identically-zero sine.
    pub boundary:Option<f64>,pub poles:Vec<(Complex,usize)>,pub evaluator_requires_real_greater_than:f64
}
pub fn laplace_transform_info(kind:TransformFamily,a:f64)->Res<TransformInfo>{
    rate(a)?;
    let poles=match kind{
        TransformFamily::Polynomial(k)=>{if k>8{return Err("degree bound")}vec![((a,0.),k+1)]},
        TransformFamily::Cos(v)|TransformFamily::Sin(v)=>{
            rate(v)?;
            if v==0.&&matches!(kind,TransformFamily::Sin(_)){return Ok(TransformInfo{boundary:None,poles:vec![],evaluator_requires_real_greater_than:a})}
            if v==0.{vec![((a,0.),1)]}else{vec![((a,-v.abs()),1),((a,v.abs()),1)]}
        }
    };
    Ok(TransformInfo{boundary:Some(a),poles,evaluator_requires_real_greater_than:a})
}
#[cfg(test)]
mod tests{
    use super::*;
    fn vals(s:&str)->Vec<f64>{s.split(',').map(|x|x.parse().unwrap()).collect()}
    fn close(x:f64,y:f64,scale:f64,label:&str){
        assert!(x.is_finite()&&(x-y).abs()<=5e-12*scale+4.*f64::from_bits(1),"{}: {} vs {}",label,x,y);
    }
    #[test]fn fixtures(){
        for line in include_str!("../tests/laplace-response.tsv").lines(){
            let s:Vec<_>=line.split('\t').collect();let(k,a,w)=(s[0],s[1],s[2]);let v=vals(a);
            match k{
                "poly"|"cos"|"sin"=>{
                    let got=if k=="poly"{laplace_exponential_polynomial(v[0],v[1]as usize,v[2],v[3]).unwrap()}
                    else{laplace_oscillation(if k=="cos"{Oscillation::Cos}else{Oscillation::Sin},v[0],v[1],v[2],v[3]).unwrap()};
                    let y=vals(w);let norm=y[0].hypot(y[1]);close(got.0,y[0],norm,line);close(got.1,y[1],norm,line);
                },
                "grid"=>{
                    let s:Vec<_>=w.split(';').collect();let q=vals(s[0]);
                    let g=volterra_exponential_grid(v[0],v[1],v[2],v[3],v[4]as usize).unwrap();
                    close(g.step,q[0],q[0].abs(),line);close(g.homogeneous_multiplier,q[1],q[1].abs().max(1.),line);
                    assert_eq!(g.contractive,s[1]=="1");
                    for(arr,x)in [(&g.times,s[2]),(&g.values,s[3]),(&g.auxiliary,s[4])]{let y=vals(x);assert_eq!(arr.len(),y.len());for(a,b)in arr.iter().zip(y){close(*a,b,b.abs().max(1.),line)}}
                },
                _=>{
                    let got=match k{"green"=>causal_green(v[0],v[1],v[2]),"conv"=>exponential_convolution(v[0],v[1],v[2]),
                    "ode"=>first_order_response(v[0],v[1],v[2],v[3]),"volterra"=>volterra_exponential_response(v[0],v[1],v[2],v[3]),_=>panic!("unknown fixture")}.unwrap();
                    let y=vals(w);close(got,y[0],y[1],line);
                }
            }
        }
    }
    #[test]fn guards(){
        assert_eq!(laplace_transform_info(TransformFamily::Polynomial(3),2.).unwrap().poles,vec![((2.,0.),4)]);
        assert_eq!(laplace_transform_info(TransformFamily::Cos(-4.),-1.).unwrap().poles,vec![((-1.,-4.),1),((-1.,4.),1)]);
        assert_eq!(laplace_transform_info(TransformFamily::Sin(0.),2.).unwrap().boundary,None);
        assert!(laplace_exponential_polynomial(0.,0,0.,1.).is_err());
        assert!(laplace_exponential_polynomial(0.,0,1e-13,0.).is_err());
        assert!(laplace_exponential_polynomial(0.,9,1.,0.).is_err());
        assert!(laplace_oscillation(Oscillation::Cos,0.,1.,1e-13,1.).is_err());
        assert!(causal_green(1.,10.,-10.).is_err());
        assert!(first_order_response(0.,1.,1.,-1.).is_err());
        assert!(volterra_exponential_response(21.,1.,1.,1.).is_err());
        assert!(volterra_exponential_grid(0.,0.,1.,0.,32).is_err());
        assert!(volterra_exponential_grid(0.,0.,1.,1.,4097).is_err());
        assert_eq!(laplace_oscillation(Oscillation::Sin,0.,0.,1e-15,0.).unwrap(),(0.,0.));
    }
    #[test]fn convergence(){
        close(volterra_exponential_response(20.,20.,-20.,10.).unwrap(),1.,1.,"cancellation");
        let v=(-400f64).exp();close(volterra_exponential_response(-20.,-20.,-20.,10.).unwrap(),v,v,"tiny cancellation");
        let exact=volterra_exponential_response(-1.,0.,0.5,1.).unwrap();
        let errors:Vec<_>=[32,64,128,4096].iter().map(|n|(volterra_exponential_grid(-1.,0.,0.5,1.,*n).unwrap().values[*n]-exact).abs()).collect();
        assert!(errors[1]<0.6*errors[0]&&errors[2]<0.6*errors[1]&&errors[3]<errors[2]);
    }
}
