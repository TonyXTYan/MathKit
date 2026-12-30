//! Exact bounded rectangular systems. All rational arithmetic is checked.
type Checked<T> = Result<T, &'static str>;
type Matrix=Vec<Vec<String>>;
const OVERFLOW:&str="Exact rational arithmetic exceeded i128";
#[derive(Clone,Copy,Debug,PartialEq,Eq)]
struct Q { n:i128,d:i128 }
fn gcd(mut a:u128,mut b:u128)->u128 {while b!=0{(a,b)=(b,a%b);} a}
impl Q {
    const ZERO:Self=Self{n:0,d:1};
    const ONE:Self=Self{n:1,d:1};
    fn new(mut n:i128,mut d:i128)->Checked<Self>{
        if d==0{return Err("Zero denominator")}
        if d<0{n=n.checked_neg().ok_or(OVERFLOW)?;d=d.checked_neg().ok_or(OVERFLOW)?;}
        let g=gcd(n.unsigned_abs(),d as u128) as i128;
        Ok(Self{n:n/g,d:d/g})
    }
    fn integer(x:i64)->Checked<Self>{
        if !(-1000..=1000).contains(&x){return Err("Expected integer in [-1000,1000]")}
        Ok(Self{n:x as i128,d:1})
    }
    fn neg(self)->Checked<Self>{Self::new(self.n.checked_neg().ok_or(OVERFLOW)?,self.d)}
    fn mul(self,b:Self)->Checked<Self>{
        // Cross-cancel before multiplication.
        let g=gcd(self.n.unsigned_abs(),b.d as u128) as i128;
        let h=gcd(b.n.unsigned_abs(),self.d as u128) as i128;
        Self::new((self.n/g).checked_mul(b.n/h).ok_or(OVERFLOW)?,
                  (self.d/h).checked_mul(b.d/g).ok_or(OVERFLOW)?)
    }
    fn div(self,b:Self)->Checked<Self>{self.mul(Self::new(b.d,b.n)?)}
    fn add(self,b:Self)->Checked<Self>{
        let g=gcd(self.d as u128,b.d as u128) as i128;
        let n=self.n.checked_mul(b.d/g).ok_or(OVERFLOW)?
           .checked_add(b.n.checked_mul(self.d/g).ok_or(OVERFLOW)?).ok_or(OVERFLOW)?;
        Self::new(n,self.d.checked_mul(b.d/g).ok_or(OVERFLOW)?)
    }
    fn sub(self,b:Self)->Checked<Self>{self.add(b.neg()?)}
    fn text(self)->String{if self.d==1{self.n.to_string()}else{format!("{}/{}",self.n,self.d)}}
}
fn matrix(a:&[Vec<i64>])->Checked<Vec<Vec<Q>>>{
    if a.is_empty()||a.len()>6||a[0].is_empty()||a[0].len()>6||a.iter().any(|r|r.len()!=a[0].len()){
        return Err("Expected 1–6 rows and columns, rectangular")
    }
    a.iter().map(|r|r.iter().map(|&v|Q::integer(v)).collect()).collect()
}
fn vector(b:&[i64],m:usize)->Checked<Vec<Q>>{
    if b.len()!=m{return Err("Expected matching right-hand side")}
    b.iter().map(|&x|Q::integer(x)).collect()
}
fn text(v:&[Q])->Vec<String>{v.iter().map(|q|q.text()).collect()}
#[derive(Debug,PartialEq,Eq)]
pub struct ExactSystem {
    pub rank:usize,pub pivots:Vec<usize>,pub free:Vec<usize>,pub reduced:Matrix,pub left:Matrix,
    pub operations:Matrix,pub kernel:Matrix,pub particular:Option<Vec<String>>,pub witness:Option<Vec<String>>
}
/// Exact first-nonzero Gauss–Jordan; zero-based column indices.
pub fn exact_linear_system(a:&[Vec<i64>],b:&[i64])->Checked<ExactSystem>{
    let mut r=matrix(a)?;let m=r.len();let n=r[0].len();let rhs=vector(b,m)?;
    for i in 0..m{r[i].push(rhs[i]);r[i].extend((0..m).map(|j|if i==j{Q::ONE}else{Q::ZERO}));}
    let mut pivots=Vec::new();let mut operations=Vec::new();let mut k=0;
    for j in 0..n {
        let Some(p)=(k..m).find(|&i|r[i][j]!=Q::ZERO) else{continue};
        if p!=k {operations.push(vec!["swap".into(),k.to_string(),p.to_string()]);}
        r.swap(k,p);let pivot=r[k][j];
        if pivot!=Q::ONE {operations.push(vec!["scale".into(),k.to_string(),Q::ONE.div(pivot)?.text()]);}
        for v in &mut r[k]{*v=v.div(pivot)?;}
        for i in 0..m{
            if i==k||r[i][j]==Q::ZERO{continue}
            let f=r[i][j];
            operations.push(vec!["subtract".into(),i.to_string(),k.to_string(),f.text()]);
            for l in 0..r[i].len(){r[i][l]=r[i][l].sub(f.mul(r[k][l])?)?;}
        }
        pivots.push(j);k+=1;if k==m{break}
    }
    let free:Vec<_>=(0..n).filter(|j|!pivots.contains(j)).collect();
    let bad=r.iter().position(|v|v[..n].iter().all(|q|*q==Q::ZERO)&&v[n]!=Q::ZERO);
    let mut kernel=Vec::new();
    for &f in &free{
        let mut v=vec![Q::ZERO;n];v[f]=Q::ONE;
        for (i,&j) in pivots.iter().enumerate(){v[j]=r[i][f].neg()?;}
        kernel.push(text(&v));
    }
    let mut particular=vec![Q::ZERO;n];
    for (i,&j) in pivots.iter().enumerate(){particular[j]=r[i][n];}
    Ok(ExactSystem{rank:k,pivots,free,operations,reduced:r.iter().map(|v|text(&v[..n+1])).collect(),
        left:r.iter().map(|v|text(&v[n+1..])).collect(),kernel,
        particular:bad.is_none().then(||text(&particular)),witness:bad.map(|i|text(&r[i][n+1..]))})
}
#[derive(Debug,PartialEq,Eq)]
pub struct ExactMap2 {pub image:Vec<String>,pub determinant:String}
pub fn exact_map2(a:&[Vec<i64>],v:&[i64])->Checked<ExactMap2>{
    let a=matrix(a)?;if a.len()!=2||a[0].len()!=2{return Err("Expected 2 × 2 matrix")}
    let x=vector(v,2)?;
    let image=a.iter().map(|r|Ok(r[0].mul(x[0])?.add(r[1].mul(x[1])?)?.text())).collect::<Checked<_>>()?;
    Ok(ExactMap2{image,determinant:a[0][0].mul(a[1][1])?.sub(a[0][1].mul(a[1][0])?)?.text()})
}
#[cfg(test)]
mod tests {
    use super::*;
    fn vec(s:&str)->Vec<String>{if s.is_empty(){vec![]}else{s.split(',').map(str::to_owned).collect()}}
    fn rows(s:&str)->Matrix{if s.is_empty(){vec![]}else{s.split(';').map(vec).collect()}}
    fn ints(s:&str)->Vec<i64>{vec(s).iter().map(|v|v.parse().unwrap()).collect()}
    fn opt(s:&str)->Option<Vec<String>>{(s!="-").then(||vec(s))}
    #[test] fn fixtures(){
        for line in include_str!("../tests/linear-algebra/exact-fixtures.txt").lines(){
            let f:Vec<_>=line.split('|').collect();
            let a:Vec<Vec<i64>>=f[0].split(';').map(ints).collect();
            let pivots:Vec<usize>=ints(f[2]).iter().map(|&v|v as usize).collect();
            let free=(0..a[0].len()).filter(|j|!pivots.contains(j)).collect();
            assert_eq!(exact_linear_system(&a,&ints(f[1])).unwrap_or_else(|e|panic!("{}: {}",e,line)),
              ExactSystem{rank:pivots.len(),pivots,free,kernel:rows(f[3]),particular:opt(f[4]),
                reduced:rows(f[5]),left:rows(f[6]),witness:opt(f[7]),operations:rows(f[8])},"{line}");
        }
    }
    #[test] fn map(){
        let a=vec![vec![0,-2],vec![1,0]];
        assert_eq!(exact_map2(&a,&[2,3]).unwrap(),ExactMap2{image:vec!["-6".into(),"2".into()],determinant:"2".into()});
        let a=vec![vec![2,4],vec![1,2]];
        assert_eq!(exact_map2(&a,&[2,3]).unwrap().determinant,"0");
        let a=vec![vec![2,3],vec![1,-1]];let b=vec![vec![0,1],vec![1,0]];let c=vec![vec![3,2],vec![-1,1]];
        let bx=exact_map2(&b,&[2,4]).unwrap();
        let cx=exact_map2(&c,&[2,4]).unwrap();
        let bxv:Vec<_>=bx.image.iter().map(|v|v.parse::<i64>().unwrap()).collect();
        assert_eq!(exact_map2(&a,&bxv).unwrap().image,cx.image);
        assert_eq!(cx.determinant,"5");
    }
    #[test] fn invalid(){
        for (a,b) in [(vec![],vec![]),(vec![vec![]],vec![0]),(vec![vec![1,2],vec![3]],vec![1,2]),(vec![vec![1]],vec![]),(vec![vec![1001]],vec![1])] {
            assert!(exact_linear_system(&a,&b).is_err());
        }
    }
}
