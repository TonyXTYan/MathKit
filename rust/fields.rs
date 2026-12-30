//! Exact bounded sparse polynomial jets and oriented vector-field integrals.
//! The validated degree/size/domain limits bound every i128 intermediate.
type Checked<T>=Result<T,&'static str>;
pub type Polynomial=Vec<Vec<i64>>;
pub type Field=Vec<Polynomial>;
const DEN:i128=216000;
const MD:i128=60;
#[derive(Clone)]
struct Term{c:i128,e:Vec<u32>}
type Poly=Vec<Term>;
fn vector(x:&[i64],n:usize)->Checked<Vec<i128>>{
    if ![2,3].contains(&n)||x.len()!=n||x.iter().any(|v|!(-100..=100).contains(v)){return Err("Expected bounded 2D or 3D integer vector")}
    Ok(x.iter().map(|&v|v as i128).collect())
}
fn polynomial(p:&Polynomial,n:usize)->Checked<Poly>{
    if p.len()>64{return Err("Expected at most 64 terms")}
    p.iter().map(|t|{
        if t.len()!=n+1||!(-1000..=1000).contains(&t[0])||t[1..].iter().any(|v|!(0..=4).contains(v))||t[1..].iter().sum::<i64>()>4{
            return Err("Expected bounded coefficient and total degree <=4")
        }
        Ok(Term{c:t[0] as i128,e:t[1..].iter().map(|&v|v as u32).collect()})
    }).collect()
}
fn field(f:&Field,n:usize)->Checked<Vec<Poly>>{
    if f.len()!=n{return Err("Expected square vector field")}
    f.iter().map(|p|polynomial(p,n)).collect()
}
fn sign(o:i64)->Checked<i128>{if o==1||o== -1{Ok(o as i128)}else{Err("Orientation must be ±1")}}
fn eval(p:&Poly,x:&[i128])->i128{p.iter().map(|t|t.e.iter().zip(x).fold(t.c,|v,(&e,&x)|v*x.pow(e))).sum()}
fn partial(p:&Poly,j:usize)->Poly{
    p.iter().filter(|t|t.e[j]>0).map(|t|{let mut e=t.e.clone();let c=t.c*e[j] as i128;e[j]-=1;Term{c,e}}).collect()
}
fn gradient(p:&Poly,x:&[i128])->Vec<i128>{(0..x.len()).map(|j|eval(&partial(p,j),x)).collect()}
fn strings(x:&[i128])->Vec<String>{x.iter().map(|v|v.to_string()).collect()}
#[derive(Debug,PartialEq,Eq)]
pub struct MultivariablePolynomialJet{pub value:String,pub gradient:Vec<String>,pub hessian:Vec<Vec<String>>}
pub fn multivariable_polynomial_jet(terms:&Polynomial,point:&[i64])->Checked<MultivariablePolynomialJet>{
    let x=vector(point,point.len())?;let p=polynomial(terms,x.len())?;
    Ok(MultivariablePolynomialJet{value:eval(&p,&x).to_string(),gradient:strings(&gradient(&p,&x)),
        hessian:(0..x.len()).map(|i|strings(&gradient(&partial(&p,i),&x))).collect()})
}
#[derive(Debug,PartialEq,Eq)]
pub struct Directional{pub derivative:String,pub tangent:String}
pub fn polynomial_directional(terms:&Polynomial,point:&[i64],direction:&[i64])->Checked<Directional>{
    let x=vector(point,point.len())?;let d=vector(direction,x.len())?;let p=polynomial(terms,x.len())?;
    let derivative=gradient(&p,&x).iter().zip(d).map(|(a,b)|a*b).sum::<i128>();
    Ok(Directional{derivative:derivative.to_string(),tangent:(eval(&p,&x)+derivative).to_string()})
}
fn det(j:&[Vec<i128>])->i128{
    if j.len()==2{return j[0][0]*j[1][1]-j[0][1]*j[1][0]}
    j[0][0]*(j[1][1]*j[2][2]-j[1][2]*j[2][1])-j[0][1]*(j[1][0]*j[2][2]-j[1][2]*j[2][0])+j[0][2]*(j[1][0]*j[2][1]-j[1][1]*j[2][0])
}
#[derive(Debug,PartialEq,Eq)]
pub struct FieldJet{pub value:Vec<String>,pub jacobian:Vec<Vec<String>>,pub divergence:String,pub curl:Vec<String>,pub determinant:String}
pub fn field_jet(components:&Field,point:&[i64])->Checked<FieldJet>{
    let x=vector(point,point.len())?;let n=x.len();let f=field(components,n)?;
    let j:Vec<_>=f.iter().map(|p|gradient(p,&x)).collect();
    let curl=if n==2{vec![j[1][0]-j[0][1]]}else{vec![j[2][1]-j[1][2],j[0][2]-j[2][0],j[1][0]-j[0][1]]};
    Ok(FieldJet{value:f.iter().map(|p|eval(p,&x).to_string()).collect(),jacobian:j.iter().map(|v|strings(v)).collect(),
      divergence:(0..n).map(|i|j[i][i]).sum::<i128>().to_string(),curl:strings(&curl),determinant:det(&j).to_string()})
}
fn gcd(mut a:i128,mut b:i128)->i128{a=a.abs();while b!=0{(a,b)=(b,a%b);}a}
fn rational(n:i128)->String{let g=gcd(n,DEN);let d=DEN/g;if d==1{(n/g).to_string()}else{format!("{}/{}",n/g,d)}}
fn bounds(lower:&[i64],upper:&[i64],n:usize)->Checked<(Vec<i128>,Vec<i128>)>{
    let lo=vector(lower,n)?;let hi=vector(upper,n)?;
    if lo.iter().zip(&hi).any(|(a,b)|a>=b){return Err("Expected strictly increasing bounds")}
    Ok((lo,hi))
}
fn integral(p:&Poly,lo:&[i128],hi:&[i128],axes:&[usize])->i128{
    p.iter().map(|t|t.e.iter().enumerate().fold(t.c*MD.pow((3-axes.len()) as u32),|v,(i,&e)|{
        if axes.contains(&i){v*(hi[i].pow(e+1)-lo[i].pow(e+1))*(MD/(e+1) as i128)}else{v*lo[i].pow(e)}
    })).sum()
}
pub fn polynomial_box_integral(terms:&Polynomial,lower:&[i64],upper:&[i64])->Checked<String>{
    let (lo,hi)=bounds(lower,upper,lower.len())?;let p=polynomial(terms,lo.len())?;
    Ok(rational(integral(&p,&lo,&hi,&(0..lo.len()).collect::<Vec<_>>())))
}
fn face(p:&Poly,lo:&[i128],hi:&[i128],axis:usize,at:i128,axes:&[usize])->i128{
    let mut l=lo.to_vec();l[axis]=at;integral(p,&l,hi,axes)
}
#[derive(Debug,PartialEq,Eq)]
pub struct StokesResult{pub circulation:String,pub curl_integral:String,pub circulation_edges:Vec<String>}
#[derive(Debug,PartialEq,Eq)]
pub struct RectResult{pub stokes:StokesResult,pub flux:String,pub divergence_integral:String,pub flux_edges:Vec<String>}
fn rectangle(f:&[Poly],lo:&[i128],hi:&[i128],i:usize,j:usize,o:i128)->StokesResult{
    let edge=[face(&f[i],lo,hi,j,lo[j],&[i]),face(&f[j],lo,hi,i,hi[i],&[j]),
        -face(&f[i],lo,hi,j,hi[j],&[i]),-face(&f[j],lo,hi,i,lo[i],&[j])].map(|v|o*v);
    let curl=o*(integral(&partial(&f[j],i),lo,hi,&[i,j])-integral(&partial(&f[i],j),lo,hi,&[i,j]));
    StokesResult{circulation:rational(edge.iter().sum()),curl_integral:rational(curl),circulation_edges:edge.iter().map(|&v|rational(v)).collect()}
}
pub fn rectangle_theorems(components:&Field,lower:&[i64],upper:&[i64],orientation:i64)->Checked<RectResult>{
    let (lo,hi)=bounds(lower,upper,2)?;let f=field(components,2)?;let o=sign(orientation)?;
    let flux=[-face(&f[1],&lo,&hi,1,lo[1],&[0]),face(&f[0],&lo,&hi,0,hi[0],&[1]),
        face(&f[1],&lo,&hi,1,hi[1],&[0]),-face(&f[0],&lo,&hi,0,lo[0],&[1])].map(|v|v*o);
    let div=o*(integral(&partial(&f[0],0),&lo,&hi,&[0,1])+integral(&partial(&f[1],1),&lo,&hi,&[0,1]));
    Ok(RectResult{stokes:rectangle(&f,&lo,&hi,0,1,o),flux:rational(flux.iter().sum()),divergence_integral:rational(div),flux_edges:flux.iter().map(|&v|rational(v)).collect()})
}
#[derive(Debug,PartialEq,Eq)]
pub struct BoxResult{pub flux:String,pub divergence_integral:String,pub face_flux:Vec<String>}
pub fn box_theorem(components:&Field,lower:&[i64],upper:&[i64],orientation:i64)->Checked<BoxResult>{
    let (lo,hi)=bounds(lower,upper,3)?;let f=field(components,3)?;let o=sign(orientation)?;
    let mut flux=Vec::new();
    for i in 0..3{let axes:Vec<_>=(0..3).filter(|&j|j!=i).collect();flux.push(-o*face(&f[i],&lo,&hi,i,lo[i],&axes));flux.push(o*face(&f[i],&lo,&hi,i,hi[i],&axes));}
    let div=o*(0..3).map(|i|integral(&partial(&f[i],i),&lo,&hi,&[0,1,2])).sum::<i128>();
    Ok(BoxResult{flux:rational(flux.iter().sum()),divergence_integral:rational(div),face_flux:flux.into_iter().map(rational).collect()})
}
pub fn stokes_rectangle(components:&Field,axis:usize,fixed:i64,lower:&[i64],upper:&[i64],orientation:i64)->Checked<StokesResult>{
    if axis>2||!(-100..=100).contains(&fixed){return Err("Expected normal axis 0–2 and bounded fixed coordinate")}
    let (a,b)=bounds(lower,upper,2)?;let i=(axis+1)%3;let j=(axis+2)%3;
    let mut lo=vec![fixed as i128;3];let mut hi=lo.clone();lo[i]=a[0];lo[j]=a[1];hi[i]=b[0];hi[j]=b[1];
    Ok(rectangle(&field(components,3)?,&lo,&hi,i,j,sign(orientation)?))
}
#[cfg(test)]
mod tests{
    use super::*;
    struct Reader<'a>{a:&'a[i64],j:usize}
    impl Reader<'_>{
        fn take(&mut self,n:usize)->Vec<i64>{let a=self.a[self.j..self.j+n].to_vec();self.j+=n;a}
        fn scalar(&mut self)->i64{let x=self.a[self.j];self.j+=1;x}
        fn poly(&mut self,n:usize)->Polynomial{let m=self.scalar();(0..m).map(|_|self.take(n+1)).collect()}
        fn field(&mut self,n:usize)->Field{(0..n).map(|_|self.poly(n)).collect()}
    }
    fn stokes(r:StokesResult)->Vec<String>{let mut a=vec![r.circulation,r.curl_integral];a.extend(r.circulation_edges);a}
    fn evaluate(k:&str,a:&[i64])->Vec<String>{
        let mut r=Reader{a,j:0};
        match k{
            "jet"=>{let n=r.scalar() as usize;let x=r.take(n);let p=multivariable_polynomial_jet(&r.poly(n),&x).unwrap();
                let mut v=vec![p.value];v.extend(p.gradient);v.extend(p.hessian.into_iter().flatten());v},
            "direction"=>{let n=r.scalar() as usize;let x=r.take(n);let d=r.take(n);let p=polynomial_directional(&r.poly(n),&x,&d).unwrap();vec![p.derivative,p.tangent]},
            "field"=>{let n=r.scalar() as usize;let x=r.take(n);let p=field_jet(&r.field(n),&x).unwrap();
                let mut v=p.value;v.extend(p.jacobian.into_iter().flatten());v.push(p.divergence);v.extend(p.curl);v.push(p.determinant);v},
            "integral"=>{let n=r.scalar() as usize;let lo=r.take(n);let hi=r.take(n);vec![polynomial_box_integral(&r.poly(n),&lo,&hi).unwrap()]},
            "rect"=>{let lo=r.take(2);let hi=r.take(2);let o=r.scalar();let p=rectangle_theorems(&r.field(2),&lo,&hi,o).unwrap();
                let mut v=stokes(p.stokes);v.extend([p.flux,p.divergence_integral]);v.extend(p.flux_edges);v},
            "box"=>{let lo=r.take(3);let hi=r.take(3);let o=r.scalar();let p=box_theorem(&r.field(3),&lo,&hi,o).unwrap();
                let mut v=vec![p.flux,p.divergence_integral];v.extend(p.face_flux);v},
            "stokes"=>{let axis=r.scalar() as usize;let z=r.scalar();let lo=r.take(2);let hi=r.take(2);let o=r.scalar();
                stokes(stokes_rectangle(&r.field(3),axis,z,&lo,&hi,o).unwrap())},
            _=>panic!("Unknown fixture")
        }
    }
    #[test]fn fixtures(){
        for line in include_str!("../tests/analysis/fields-fixtures.txt").lines(){
            let a:Vec<_>=line.split('|').collect();let values:Vec<i64>=a[1].split(',').map(|s|s.parse().unwrap()).collect();
            let expected:Vec<String>=a[2].split(',').map(str::to_owned).collect();
            assert_eq!(evaluate(a[0],&values),expected,"{}",line);
        }
    }
    #[test]fn jets(){
        let p=vec![vec![1,2,0],vec![-1,0,2]];
        assert_eq!(multivariable_polynomial_jet(&p,&[0,0]).unwrap(),MultivariablePolynomialJet{value:"0".into(),gradient:vec!["0".into(),"0".into()],
            hessian:vec![vec!["2".into(),"0".into()],vec!["0".into(),"-2".into()]]});
        assert_eq!(polynomial_box_integral(&vec![vec![1,4,0]],&[0,0],&[1,1]).unwrap(),"1/5");
    }
    #[test]fn orientation_and_domain(){
        let rot=vec![vec![vec![-1,0,1]],vec![vec![1,1,0]]];
        let r=rectangle_theorems(&rot,&[0,0],&[2,3],1).unwrap();
        assert_eq!(r.stokes.circulation,"12");assert_eq!(r.stokes.curl_integral,"12");assert_eq!(r.flux,"0");
        assert_eq!(rectangle_theorems(&rot,&[0,0],&[2,3],-1).unwrap().stokes.circulation,"-12");
        let f=vec![vec![],vec![vec![-1,0,0,1]],vec![vec![1,0,1,0]]];
        assert_eq!(stokes_rectangle(&f,0,2,&[0,0],&[2,3],1).unwrap().circulation,"12");
        assert_eq!(stokes_rectangle(&f,0,2,&[0,0],&[2,3],-1).unwrap().curl_integral,"-12");
        assert!(multivariable_polynomial_jet(&vec![vec![1,1,4]],&[0,0]).is_err());
        assert!(multivariable_polynomial_jet(&vec![vec![1,-1,0]],&[0,0]).is_err());
        assert!(multivariable_polynomial_jet(&vec![vec![1001,0,0]],&[0,0]).is_err());
        assert!(multivariable_polynomial_jet(&vec![vec![1,0,0]],&[101,0]).is_err());
        assert!(multivariable_polynomial_jet(&vec![vec![1,0,0];65],&[0,0]).is_err());
        assert!(field_jet(&vec![vec![]],&[0,0]).is_err());
        assert!(polynomial_directional(&vec![],&[0,0],&[1,2,3]).is_err());
        assert!(rectangle_theorems(&rot,&[0,0],&[0,2],1).is_err());
        assert!(rectangle_theorems(&rot,&[0,0],&[1,1],0).is_err());
        assert!(stokes_rectangle(&f,3,0,&[0,0],&[1,1],1).is_err());
        assert!(stokes_rectangle(&f,0,101,&[0,0],&[1,1],1).is_err());
    }
}
