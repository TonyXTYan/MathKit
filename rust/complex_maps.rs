//! Bounded complex maps and exact integer polygon geometry.
type Checked<T> = Result<T,&'static str>;
pub type Point=(f64,f64);
pub type IntPoint=(i64,i64);
const LIMIT:f64=1e100;
const GEO:i64=1_000_000;
fn point(z:Point)->Checked<Point>{
    if z.0.is_finite()&&z.1.is_finite()&&z.0.abs()<=LIMIT&&z.1.abs()<=LIMIT{Ok(z)}else{Err("Expected bounded finite complex coordinates")}
}
fn c(x:f64,y:f64)->Checked<Point>{if x.is_finite()&&y.is_finite(){Ok((x,y))}else{Err("Non-finite complex arithmetic")}}
fn add(a:Point,b:Point)->Checked<Point>{c(a.0+b.0,a.1+b.1)}
fn sub(a:Point,b:Point)->Checked<Point>{c(a.0-b.0,a.1-b.1)}
fn mul(a:Point,b:Point)->Checked<Point>{c(a.0*b.0-a.1*b.1,a.0*b.1+a.1*b.0)}
fn scale(a:Point,s:f64)->Checked<Point>{c(a.0*s,a.1*s)}
fn resolved(x:f64,r:f64)->Checked<f64>{if x!=0.&&r.abs()<f64::MIN_POSITIVE{Err("Unresolved subnormal complex division")}else{Ok(r)}}
fn div_product(x:f64,y:f64)->Checked<f64>{if x!=0.&&y!=0.{resolved(x,x*y)}else{Ok(x*y)}}
fn div(a:Point,b:Point)->Checked<Point>{
    let s=b.0.abs().max(b.1.abs());if s==0.{return Err("Complex division by zero")}
    if b.1==0.{return c(a.0/b.0,a.1/b.0)}
    if b.0==0.{return c(a.1/b.1,-a.0/b.1)}
    let (u,v)=(resolved(b.0,b.0/s)?,resolved(b.1,b.1/s)?);let n=u*u+v*v;let (ar,ai)=(a.0/s,a.1/s);
    if ar.is_finite()&&ai.is_finite(){
        resolved(a.0,ar)?;resolved(a.1,ai)?;
        return c(div_product(ar,u/n)?+div_product(ai,v/n)?,div_product(ai,u/n)?-div_product(ar,v/n)?)
    }
    let t=a.0.abs().max(a.1.abs());if t==0.{return Ok((0.,0.))}
    let (x,y)=(resolved(a.0,a.0/t)?,resolved(a.1,a.1/t)?);let ratio=t/s;
    let(re,im)=((div_product(x,u)?+div_product(y,v)?)/n,(div_product(y,u)?-div_product(x,v)?)/n);
    if ratio.is_finite(){c(re*ratio,im*ratio)}else{c(div_product(re,t)?/s,div_product(im,t)?/s)}
}
pub fn complex_add(a:Point,b:Point)->Checked<Point>{add(point(a)?,point(b)?)}
pub fn complex_multiply(a:Point,b:Point)->Checked<Point>{mul(point(a)?,point(b)?)}
pub fn complex_divide(a:Point,b:Point)->Checked<Point>{div(point(a)?,point(b)?)}
pub fn complex_branch(z:Point)->Checked<&'static str>{
    let(x,y)=point(z)?;Ok(if x==0.&&y==0.{"zero"}else if x<0.&&y==0.{"cut"}else{"regular"})
}
pub fn complex_log(z:Point)->Checked<Point>{
    let(x,y)=point(z)?;let m=x.abs().max(y.abs());if m==0.{return Err("Logarithm undefined at zero")}
    c(m.ln()+(x/m).hypot(y/m).ln(),if x<0.&&y==0.{std::f64::consts::PI}else{y.atan2(x)})
}
pub fn complex_sqrt(z:Point)->Checked<Point>{
    let(x,y)=point(z)?;let m=x.abs().max(y.abs());if m==0.{return Ok((0.,0.))}
    let r=(x/m).hypot(y/m);
    if x>=0.{let t=m.sqrt()*((r+x/m)/2.).sqrt();c(t,y/(2.*t))}
    else{let t=m.sqrt()*((r-x/m)/2.).sqrt();c(y.abs()/(2.*t),if y<0.{-t}else{t})}
}
pub fn complex_exp(z:Point)->Checked<Point>{
    let(x,y)=point(z)?;if x.abs()>700.||y.abs()>1e6{return Err("Expected |Re z| <= 700 and |Im z| <= 1e6")}
    let r=x.exp();let(s,t)=y.sin_cos();c(r*t,r*s)
}
#[derive(Debug,PartialEq)]
pub struct MapResult {pub value:Point,pub derivative:Point}
fn poly(a:&[Point],z:Point)->Checked<MapResult>{
    if !(1..=33).contains(&a.len()){return Err("Expected 1–33 coefficients")}
    for &p in a{point(p)?;}
    let mut v=a[a.len()-1];let mut d=(0.,0.);
    for &p in a[..a.len()-1].iter().rev(){d=add(mul(d,z)?,v)?;v=add(mul(v,z)?,p)?;}
    Ok(MapResult{value:v,derivative:d})
}
pub fn complex_polynomial(a:&[Point],z:Point)->Checked<MapResult>{poly(a,point(z)?)}
pub fn complex_rational(a:&[Point],b:&[Point],z:Point)->Checked<MapResult>{
    let z=point(z)?;let p=poly(a,z)?;let q=poly(b,z)?;let v=div(p.value,q.value)?;
    Ok(MapResult{value:v,derivative:div(sub(p.derivative,mul(v,q.derivative)?)?,q.value)?})
}
pub fn mobius_map(a:Point,b:Point,c0:Point,d:Point,z:Point)->Checked<MapResult>{
    let(a,b,c0,d,z)=(point(a)?,point(b)?,point(c0)?,point(d)?,point(z)?);
    let det=sub(mul(a,d)?,mul(b,c0)?)?;if det==(0.,0.){return Err("Degenerate Möbius map")}
    let den=add(mul(c0,z)?,d)?;
    Ok(MapResult{value:div(add(mul(a,z)?,b)?,den)?,derivative:div(div(det,den)?,den)?})
}
fn integer_point(p:IntPoint)->Checked<IntPoint>{
    if (-GEO..=GEO).contains(&p.0)&&(-GEO..=GEO).contains(&p.1){Ok(p)}else{Err("Expected integer geometry coordinates in [-1e6,1e6]")}
}
fn polygon(v:&[IntPoint])->Checked<()>{
    if !(2..=256).contains(&v.len()){return Err("Expected 2–256 vertices")}
    for &p in v{integer_point(p)?;}Ok(())
}
fn edges(v:&[IntPoint])->impl Iterator<Item=(IntPoint,IntPoint)>+'_{
    v.iter().copied().zip(v.iter().copied().cycle().skip(1))
}
fn cross(a:IntPoint,b:IntPoint,p:IntPoint)->i64{(b.0-a.0)*(p.1-a.1)-(b.1-a.1)*(p.0-a.0)}
fn on(a:IntPoint,b:IntPoint,p:IntPoint)->bool{
    cross(a,b,p)==0&&(a.0.min(b.0)..=a.0.max(b.0)).contains(&p.0)&&(a.1.min(b.1)..=a.1.max(b.1)).contains(&p.1)
}
fn distance(a:IntPoint,b:IntPoint,p:IntPoint)->f64{
    let(dx,dy,px,py)=(b.0-a.0,b.1-a.1,p.0-a.0,p.1-a.1);
    let l=dx*dx+dy*dy;let q=px*dx+py*dy;
    if l==0||q<=0{return (px as f64).hypot(py as f64)}
    if q>=l{return ((p.0-b.0) as f64).hypot((p.1-b.1) as f64)}
    (cross(a,b,p).abs() as f64)/(l as f64).sqrt()
}
fn winding(v:&[IntPoint],p:IntPoint)->Checked<(i64,f64)>{
    let mut n=0;let mut d=f64::INFINITY;
    for(a,b) in edges(v){
        let s=cross(a,b,p);if on(a,b,p){return Err("Pole lies on contour")}
        if a.1<=p.1&&p.1<b.1&&s>0{n+=1}else if b.1<=p.1&&p.1<a.1&&s<0{n-=1}
        d=d.min(distance(a,b,p));
    }Ok((n,d))
}
pub fn winding_number(v:&[IntPoint],p:IntPoint)->Checked<i64>{polygon(v)?;Ok(winding(v,integer_point(p)?)?.0)}
pub fn contour_hits_cut(v:&[IntPoint])->Checked<bool>{
    polygon(v)?;
    for(a,b)in edges(v){
        if (a.1==0&&a.0<=0)||(b.1==0&&b.0<=0){return Ok(true)}
        if (a.1<0&&b.1>0)||(a.1>0&&b.1<0){
            let n=a.0*b.1-b.0*a.1;let d=b.1-a.1;
            if n==0||(n<0)!=(d<0){return Ok(true)}
        }
    }Ok(false)
}
#[derive(Clone,Copy,Debug)]
pub struct LaurentTerm{pub pole:IntPoint,pub residue:Point,pub order:usize}
#[derive(Debug,PartialEq)]
pub struct ContourResult{pub integral:Point,pub prediction:Point,pub windings:Vec<i64>,
 pub min_distance:f64,pub truncation_bound:f64,pub error_estimate:f64,pub evaluations:usize}
// Error-free FastTwoSum expansions, preserving cancellation residuals.
fn insert_partial(parts:&mut Vec<f64>,mut x:f64){
    let mut out=Vec::new();
    for &p in parts.iter(){let mut y=p;if x.abs()<y.abs(){std::mem::swap(&mut x,&mut y);}
        let hi=x+y;let lo=y-(hi-x);if lo!=0.{out.push(lo);}x=hi;
    }
    if x!=0.{out.push(x);}*parts=out;
}
#[derive(Default)]
struct Sum{s:[Vec<f64>;2]}
impl Sum{
    fn add(&mut self,z:Point){insert_partial(&mut self.s[0],z.0);insert_partial(&mut self.s[1],z.1);}
    fn parts(&self)->Vec<Point>{
        (0..self.s[0].len().max(self.s[1].len())).map(|i|(*self.s[0].get(i).unwrap_or(&0.),*self.s[1].get(i).unwrap_or(&0.))).collect()
    }
    fn value(&self)->Checked<Point>{c(self.s[0].iter().sum(),self.s[1].iter().sum())}
}
fn float(p:IntPoint)->Point{(p.0 as f64,p.1 as f64)}
fn value(z:Point,terms:&[LaurentTerm])->Checked<Point>{
    let mut sum=Sum::default();
    for t in terms{let u=sub(z,float(t.pole))?;let mut d=u;
        for _ in 1..t.order{d=mul(d,u)?;}sum.add(div(t.residue,d)?);}
    sum.value()
}
fn integrate(v:&[IntPoint],terms:&[LaurentTerm],n:usize)->Checked<Point>{
    let mut sum=Sum::default();
    for(a,b) in edges(v){let a=float(a);let d=sub(float(b),a)?;let step=scale(d,1./n as f64)?;
        for j in 0..n{sum.add(mul(value(add(a,scale(d,(j as f64+0.5)/n as f64)?)?,terms)?,step)?);}
    }sum.value()
}
pub fn laurent_contour_integral(v:&[IntPoint],terms:&[LaurentTerm],subdivisions:usize)->Checked<ContourResult>{
    polygon(v)?;if !(1..=16).contains(&terms.len()){return Err("Expected 1–16 Laurent terms")}
    if !(1..=2048).contains(&subdivisions)||v.len()*3*subdivisions>32768{return Err("Subdivision budget exceeded")}
    let mut windings=Vec::new();let mut min_distance=f64::INFINITY;
    let mut groups:Vec<(IntPoint,usize,i64,f64,Sum)>=Vec::new();
    for t in terms{
        integer_point(t.pole)?;point(t.residue)?;
        if !(1..=4).contains(&t.order){return Err("Expected pole order 1–4")}
        let(n,d)=winding(v,t.pole)?;windings.push(n);min_distance=min_distance.min(d);
        if let Some(g)=groups.iter_mut().find(|g|g.0==t.pole&&g.1==t.order){g.4.add(t.residue);}
        else{let mut acc=Sum::default();acc.add(t.residue);groups.push((t.pole,t.order,n,d,acc));}
    }
    let mut equivalent=Vec::new();let mut res=Sum::default();let mut derivative_bound=0.;
    for(pole,order,n,d,acc) in groups{for residue in acc.parts(){
        derivative_bound+=residue.0.hypot(residue.1)*order as f64*(order+1) as f64/d.powi((order+2) as i32);
        if order==1{for _ in 0..n.abs(){res.add(scale(residue,n.signum() as f64)?);}}
        equivalent.push(LaurentTerm{pole,residue,order});
    }}
    let(r,s)=res.value()?;let prediction=c(-std::f64::consts::TAU*s,std::f64::consts::TAU*r)?;
    let coarse=integrate(v,&equivalent,subdivisions)?;let integral=integrate(v,&equivalent,2*subdivisions)?;
    let length_cube=edges(v).map(|(a,b)|((b.0-a.0) as f64).hypot((b.1-a.1) as f64).powi(3)).sum::<f64>();
    let truncation_bound=length_cube*derivative_bound/(24.*(2.*subdivisions as f64).powi(2));
    Ok(ContourResult{integral,prediction,windings,min_distance,truncation_bound,
      error_estimate:(integral.0-coarse.0).hypot(integral.1-coarse.1)/3.,
      evaluations:v.len()*3*subdivisions})
}
#[cfg(test)]
mod tests{
    use super::*;
    fn near(a:f64,b:f64,tol:f64){assert!((a-b).abs()<=tol*b.abs().max(1.),"{} != {}",a,b);}
    fn pairs(a:&[f64])->Vec<Point>{a.chunks_exact(2).map(|v|(v[0],v[1])).collect()}
    fn ip(p:Point)->IntPoint{(p.0 as i64,p.1 as i64)}
    fn points(a:&[f64])->Vec<IntPoint>{pairs(a).into_iter().map(ip).collect()}
    fn pvec(p:Point)->Vec<f64>{vec![p.0,p.1]}
    fn mvec(m:MapResult)->Vec<f64>{vec![m.value.0,m.value.1,m.derivative.0,m.derivative.1]}
    fn evaluate(k:&str,a:&[f64])->Checked<Vec<f64>>{
        let p=|j:usize|(a[j],a[j+1]);
        match k{
            "add"=>Ok(pvec(complex_add(p(0),p(2))?)),
            "mul"=>Ok(pvec(complex_multiply(p(0),p(2))?)),
            "div"=>Ok(pvec(complex_divide(p(0),p(2))?)),
            "exp"=>Ok(pvec(complex_exp(p(0))?)),"sqrt"=>Ok(pvec(complex_sqrt(p(0))?)),"log"=>Ok(pvec(complex_log(p(0))?)),
            "poly"=>Ok(mvec(complex_polynomial(&pairs(&a[3..]),p(0))?)),
            "rational"=>{let end=3+2*a[2] as usize;Ok(mvec(complex_rational(&pairs(&a[3..end]),&pairs(&a[end+1..]),p(0))?))},
            "mobius"=>Ok(mvec(mobius_map(p(0),p(2),p(4),p(6),p(8))?)),
            "winding"=>Ok(vec![winding_number(&points(&a[2..]),ip(p(0)))? as f64]),
            "cut"=>Ok(vec![if contour_hits_cut(&points(a))?{1.}else{0.}]),
            "contour"=>{let end=2+2*a[1] as usize;let v=points(&a[2..end]);
                let ts:Vec<_>=a[end+1..].chunks_exact(5).map(|t|LaurentTerm{pole:(t[0] as i64,t[1] as i64),residue:(t[2],t[3]),order:t[4] as usize}).collect();
                let r=laurent_contour_integral(&v,&ts,a[0] as usize)?;
                let mut out=vec![r.integral.0,r.integral.1,r.prediction.0,r.prediction.1,r.min_distance,r.truncation_bound,r.error_estimate,r.evaluations as f64];
                out.extend(r.windings.into_iter().map(|n|n as f64));Ok(out)},
            _=>Err("Unknown fixture")
        }
    }
    #[test]fn fixtures(){
        for line in include_str!("../tests/analysis/complex-fixtures.txt").lines(){
            let f:Vec<_>=line.split('|').collect();let nums=|s:&str|s.split(',').map(|x|x.parse::<f64>().unwrap()).collect::<Vec<_>>();
            let a=nums(f[1]);let got=evaluate(f[0],&a);
            if f[2]=="error"{assert!(got.is_err(),"{}",line);continue}
            let got=got.unwrap();let want=nums(f[2]);assert_eq!(got.len(),want.len(),"{}",line);
            for(a,b)in got.into_iter().zip(want){near(a,b,2e-11);}
        }
    }
    #[test]fn branches(){
        assert_eq!(complex_branch((-1.,-0.)).unwrap(),"cut");assert_eq!(complex_branch((0.,0.)).unwrap(),"zero");
        assert_eq!(complex_branch((-1.,1e-6)).unwrap(),"regular");
        near(complex_log((-1.,-0.)).unwrap().1,std::f64::consts::PI,2e-11);
        assert!(complex_log((-1.,-1e-6)).unwrap().1<0.);
        near(complex_sqrt((-4.,-0.)).unwrap().1,2.,2e-11);
        assert_eq!(complex_divide((1e100,1e-300),(1.,0.)).unwrap().1,1e-300);
        let tiny=f64::from_bits(1);
        assert_eq!(complex_divide((tiny,tiny),(1.,1.)),Err("Unresolved subnormal complex division"));
        assert_eq!(complex_divide((1e100,0.),(10.,tiny)),Err("Unresolved subnormal complex division"));
        assert_eq!(complex_divide((tiny,0.),(1.,0.)).unwrap(),(tiny,0.));
        assert_eq!(complex_divide((tiny,tiny),(tiny,tiny)).unwrap(),(1.,0.));
        let small=f64::from_bits(1);let r=small.sqrt();let(x,y)=complex_sqrt((small,small)).unwrap();
        near(x/r,((2f64.sqrt()+1.)/2.).sqrt(),2e-11);near(y/r,((2f64.sqrt()-1.)/2.).sqrt(),2e-11);
        near(complex_log((small,small)).unwrap().0,small.ln()+2f64.sqrt().ln(),2e-11);
        let z=(2.,-1.);let q=complex_sqrt(z).unwrap();let s=complex_multiply(q,q).unwrap();
        near(s.0,z.0,2e-11);near(s.1,z.1,2e-11);
    }
    #[test]fn convergence_and_derivative(){
        let(a,b,c,d,z)=((1.,1.),(2.,0.),(1.,-1.),(3.,1.),(-2.,1.));let h=1e-5;
        let r=mobius_map(a,b,c,d,z).unwrap();
        let u=mobius_map(a,b,c,d,(z.0+h,z.1)).unwrap().value;let v=mobius_map(a,b,c,d,(z.0-h,z.1)).unwrap().value;
        near((u.0-v.0)/(2.*h),r.derivative.0,1e-8);near((u.1-v.1)/(2.*h),r.derivative.1,1e-8);
        let e1=complex_multiply(r.derivative,(1.,0.)).unwrap();let e2=complex_multiply(r.derivative,(0.,1.)).unwrap();
        near(e1.0*e2.0+e1.1*e2.1,0.,2e-11);near(e1.0.hypot(e1.1),e2.0.hypot(e2.1),2e-11);
        let mut square=[(-2,-2),(2,-2),(2,2),(-2,2)];
        let terms=[LaurentTerm{pole:(0,0),residue:(1.,0.),order:1}];
        let r1=laurent_contour_integral(&square,&terms,16).unwrap();let r2=laurent_contour_integral(&square,&terms,32).unwrap();
        let e=(r2.integral.1-r2.prediction.1).abs();
        assert!((r1.integral.1-r1.prediction.1).abs()/e>3.7);near(r2.error_estimate/e,1.,0.01);
        square.reverse();let rev=laurent_contour_integral(&square,&terms,32).unwrap();
        near(rev.integral.1,-r2.integral.1,2e-11);assert_eq!(rev.windings,[ -1]);assert_eq!(r2.min_distance,2.);assert!(e<=r2.truncation_bound);
    }
    #[test]fn invalid(){
        let square=[(-2,-2),(2,-2),(2,2),(-2,2)];let term=LaurentTerm{pole:(2,0),residue:(0.,0.),order:1};
        assert!(winding_number(&square,(2,0)).is_err());
        assert!(winding_number(&[(0,0),(1000001,0)],(1,0)).is_err());
        assert!(contour_hits_cut(&[(0,0)]).is_err());
        assert!(laurent_contour_integral(&square,&[term],16).is_err());
        assert!(laurent_contour_integral(&square,&[LaurentTerm{pole:(0,0),order:0,..term}],16).is_err());
        assert!(laurent_contour_integral(&square,&[],16).is_err());
        assert!(laurent_contour_integral(&[(0,0);256],&[term],2048).is_err());
        assert!(complex_exp((701.,0.)).is_err());assert!(complex_polynomial(&[],(0.,0.)).is_err());
        assert!(complex_multiply((f64::INFINITY,0.),(0.,0.)).is_err());
    }
}
