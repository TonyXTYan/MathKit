// Finite weighted outcomes with exact reduced integer fractions.
type R<T>=Result<T,&'static str>;
pub type Fraction=[i64;2];
const BOUND:i64=1_000_000;
fn row(x:&[i64],n:usize,l:i64,u:i64)->R<()>{if x.len()!=n||x.iter().any(|a|*a<l||*a>u){Err("invalid row")}else{Ok(())}}
fn weights(w:&[i64])->R<()>{if w.is_empty()||w.len()>128{Err("invalid outcome count")}else{row(w,w.len(),1,BOUND)}}
fn fraction(p:i64,q:i64)->Fraction{let (mut a,mut b)=(p.abs(),q);while b!=0{(a,b)=(b,a%b)}[p/a,q/a]}
fn mean(w:&[i64],v:&[i64])->Fraction{fraction(w.iter().zip(v).map(|(a,b)|a*b).sum(),w.iter().sum())}
fn conditional(w:&[i64],v:&[i64],p:&[i64])->Vec<Fraction>{
    let mut m=vec![0;w.len()];let mut s=m.clone();
    for i in 0..w.len(){let j=p[i] as usize;m[j]+=w[i];s[j]+=w[i]*v[i]}
    p.iter().map(|&j|fraction(s[j as usize],m[j as usize])).collect()
}
pub fn finite_conditional_mean_exact(w:&[i64],v:&[i64],p:&[i64])->R<Vec<Fraction>>{
    weights(w)?;row(v,w.len(),-BOUND,BOUND)?;row(p,w.len(),0,w.len() as i64-1)?;Ok(conditional(w,v,p))
}
fn measurable<T:Copy+PartialEq>(p:&[i64],v:&[T])->bool{
    let mut seen=vec![None;p.len()];
    for(&a,&b)in p.iter().zip(v){let j=a as usize;if let Some(x)=seen[j]{if x!=b{return false}}seen[j]=Some(b)}
    true
}
fn certificates(w:&[i64],p:&[Vec<i64>],x:&[Vec<i64>],refining:bool)->(bool,bool,Vec<Vec<Fraction>>){
    let adapted=p.iter().zip(x).all(|(a,b)|measurable(a,b));
    let next:Vec<_>=p.iter().zip(x.iter().skip(1)).map(|(a,b)|conditional(w,b,a)).collect();
    let martingale=refining&&adapted&&next.iter().zip(x).all(|(a,b)|a.iter().zip(b).all(|(&[n,d],&v)|d==1&&n==v));
    (adapted,martingale,next)
}
#[derive(Debug,PartialEq)]pub struct FiltrationCertificate{
    pub refining:bool,pub adapted:bool,pub martingale:bool,pub stopping_time:bool,pub next_means:Vec<Vec<Fraction>>,
    pub stopped:Vec<Vec<i64>>,pub stopped_adapted:bool,pub stopped_martingale:bool,
    pub initial_expectation:Fraction,pub terminal_expectation:Fraction,pub stopped_expectation:Fraction
}
pub fn finite_filtration_certificate(w:&[i64],p:&[Vec<i64>],x:&[Vec<i64>],tau:&[i64])->R<FiltrationCertificate>{
    weights(w)?;let n=w.len();let t=p.len();if t==0||t>32||x.len()!=t{return Err("invalid process shape")}
    for a in p{row(a,n,0,n as i64-1)?}for a in x{row(a,n,-BOUND,BOUND)?}row(tau,n,0,t as i64-1)?;
    let refining=p.iter().skip(1).zip(p).all(|(a,b)|measurable(a,b));
    let events=p.iter().enumerate().all(|(i,a)|measurable(a,&tau.iter().map(|&s|s<=i as i64).collect::<Vec<_>>()));
    let (adapted,martingale,next_means)=certificates(w,p,x,refining);
    let stopped:Vec<Vec<i64>>=(0..t).map(|i|tau.iter().enumerate().map(|(j,&s)|x[i.min(s as usize)][j]).collect()).collect();
    let (stopped_adapted,stopped_martingale,_)=certificates(w,p,&stopped,refining);
    Ok(FiltrationCertificate{refining,adapted,martingale,stopping_time:refining&&events,next_means,stopped_adapted,stopped_martingale,
        initial_expectation:mean(w,&x[0]),terminal_expectation:mean(w,&x[t-1]),stopped_expectation:mean(w,&stopped[t-1]),stopped})
}
fn real(x:f64,l:f64,u:f64)->R<f64>{if !x.is_finite()||x<l||x>u{Err("invalid real parameter")}else{Ok(if x==0.{0.}else{x})}}
fn non_tiny(x:f64)->R<f64>{if x!=0.&&x.abs()<1e-100{Err("outside supported scale")}else{Ok(x)}}
fn rate(x:f64)->R<f64>{real(x,1e-100,1e100)}
#[derive(Debug,PartialEq)]pub struct Exponential{pub pdf:f64,pub cdf:f64,pub survival:f64,pub log_pdf:Option<f64>,pub log_survival:f64,pub mean:f64,pub variance:f64}
pub fn exponential_distribution_reference(r:f64,x:f64)->R<Exponential>{
    let r=rate(r)?;let x=non_tiny(real(x,-1e100,1e100)?)?;let mean=1./r;let variance=mean*mean;
    if x<0.{return Ok(Exponential{pdf:0.,cdf:0.,survival:1.,log_pdf:None,log_survival:0.,mean,variance})}
    let z=r*x;let lp=r.ln()-z;let survival=(-z).exp();let pdf=if survival>=f64::MIN_POSITIVE{r*survival}else{lp.exp()};
    Ok(Exponential{pdf,cdf:if z==0.{0.}else{-(-z).exp_m1()},survival,log_pdf:Some(lp),log_survival:if z==0.{0.}else{-z},mean,variance})
}
pub fn exponential_quantile_reference(r:f64,u:f64)->R<f64>{
    let r=rate(r)?;let u=non_tiny(real(u,0.,1.)?)?;if u==1.{return Err("finite quantile requires u<1")}Ok(if u==0.{0.}else{-(-u).ln_1p()/r})
}
#[derive(Debug,PartialEq)]pub struct Geometric{pub pmf:f64,pub cdf:f64,pub survival:f64,pub log_pmf:Option<f64>,pub log_survival:Option<f64>,pub mean:f64,pub variance:f64}
pub fn geometric_distribution_reference(p:f64,k:i64)->R<Geometric>{
    let p=real(p,1e-100,1.)?;if !(0..=1_000_000).contains(&k){return Err("invalid failure count")}
    let q=1.-p;let mean=q/p;let variance=mean/p;
    if p==1.{return Ok(Geometric{pmf:if k==0{1.}else{0.},cdf:1.,survival:0.,log_pmf:if k==0{Some(0.)}else{None},log_survival:None,mean,variance})}
    let lq=(-p).ln_1p();let ls=(k+1) as f64*lq;let lp=p.ln()+k as f64*lq;let f=(k as f64*lq).exp();
    Ok(Geometric{pmf:if f>=f64::MIN_POSITIVE{p*f}else{lp.exp()},cdf:-ls.exp_m1(),survival:ls.exp(),log_pmf:Some(lp),log_survival:Some(ls),mean,variance})
}
#[cfg(test)]
mod tests{
    use super::*;
    fn seq(s:&str)->Vec<i64>{s.split(',').map(|x|x.parse().unwrap()).collect()}
    fn mat(s:&str)->Vec<Vec<i64>>{s.split(';').map(seq).collect()}
    fn pairs(v:Vec<i64>)->Vec<Fraction>{v.chunks(2).map(|p|[p[0],p[1]]).collect()}
    #[test]fn process(){
        let lines=include_str!("../tests/fixtures/finite-filtration.tsv");assert_eq!(lines.lines().count(),70);
        for line in lines.lines(){let s:Vec<_>=line.split('\t').collect();let w=seq(s[0]);let p=mat(s[1]);let x=mat(s[2]);let t=seq(s[3]);let f=seq(s[4]);let m=if s[5]=="-"{vec![]}else{mat(s[5]).into_iter().map(pairs).collect()};let y=mat(s[6]);let e=pairs(seq(s[7]));
            assert_eq!(finite_filtration_certificate(&w,&p,&x,&t).unwrap(),FiltrationCertificate{refining:f[0]==1,adapted:f[1]==1,martingale:f[2]==1,stopping_time:f[3]==1,next_means:m.clone(),stopped:y,stopped_adapted:f[4]==1,stopped_martingale:f[5]==1,initial_expectation:e[0],terminal_expectation:e[1],stopped_expectation:e[2]});
            if p.len()>1{assert_eq!(finite_conditional_mean_exact(&w,&x[1],&p[0]).unwrap(),m[0]);}
        }
    }
    fn close(a:Option<f64>,b:Option<f64>,log:bool){match(a,b){
        (None,None)=>(),(Some(x),Some(y))=>assert!((x-y).abs()<=(if log{1e-13_f64}else{f64::from_bits(1)}).max(y.abs()*5e-12),"{} vs {}",x,y),_=>panic!("undefined mismatch")
    }}
    #[test]fn distributions(){
        let lines=include_str!("../tests/fixtures/standard-distributions.tsv");assert_eq!(lines.lines().count(),136);
        for l in lines.lines(){let s:Vec<_>=l.split('\t').collect();let a:f64=s[1].parse().unwrap();let b:f64=s[2].parse().unwrap();
            let got=match s[0]{
                "E"=>{let g=exponential_distribution_reference(a,b).unwrap();vec![Some(g.pdf),Some(g.cdf),Some(g.survival),g.log_pdf,Some(g.log_survival),Some(g.mean),Some(g.variance)]},
                "G"=>{let g=geometric_distribution_reference(a,b as i64).unwrap();vec![Some(g.pmf),Some(g.cdf),Some(g.survival),g.log_pmf,g.log_survival,Some(g.mean),Some(g.variance)]},
                _=>vec![Some(exponential_quantile_reference(a,b).unwrap())]
            };
            for(i,(x,y))in got.into_iter().zip(s.iter().skip(3)).enumerate(){close(x,if *y=="-"{None}else{Some(y.parse().unwrap())},s[0]!="Q"&&(i==3||i==4));}
        }
    }
    #[test]fn guards(){
        let w=[1,1];let p=[vec![0,0],vec![0,1]];let x=[vec![0,0],vec![-1,1]];
        assert_eq!(finite_conditional_mean_exact(&[1,2],&[1,0],&[0,0]).unwrap(),vec![[1,3],[1,3]]);
        let c=finite_filtration_certificate(&w,&p,&x,&[1,1]).unwrap();assert!(c.martingale&&c.stopping_time&&c.stopped_martingale);assert_eq!(c.stopped_expectation,[0,1]);
        assert!(!finite_filtration_certificate(&w,&p,&x,&[0,1]).unwrap().stopping_time);
        for a in [vec![],vec![0,1],vec![-1,1],vec![1,BOUND+1],vec![1;129]]{assert!(finite_filtration_certificate(&a,&p,&x,&[1,1]).is_err());}
        for a in [vec![],vec![vec![0,0],vec![0,2]],vec![vec![0,0];33]]{assert!(finite_filtration_certificate(&w,&a,&x,&[1,1]).is_err());}
        for a in [vec![vec![0,0],vec![0,BOUND+1]],vec![vec![0,0],vec![1]]]{assert!(finite_filtration_certificate(&w,&p,&a,&[1,1]).is_err());}
        for a in [[0,2],[1,-1]]{assert!(finite_filtration_certificate(&w,&p,&x,&a).is_err());}
        for r in [0.,-1.,1e-110,1e101,f64::INFINITY,f64::NAN]{assert!(exponential_distribution_reference(r,0.).is_err());}
        for a in [1e-110,1e101,f64::INFINITY]{assert!(exponential_distribution_reference(1.,a).is_err());}
        for u in [-1.,1.,1.1,1e-110]{assert!(exponential_quantile_reference(1.,u).is_err());}
        for p in [0.,1.1,1e-110]{assert!(geometric_distribution_reference(p,0).is_err());}
        for k in [-1,1_000_001]{assert!(geometric_distribution_reference(0.5,k).is_err());}
        let a=exponential_distribution_reference(1e100,8e-98).unwrap();assert_eq!(a.survival,0.);assert!(a.pdf>0.);
        assert!(geometric_distribution_reference(1e-100,0).unwrap().cdf>0.);
    }
}
