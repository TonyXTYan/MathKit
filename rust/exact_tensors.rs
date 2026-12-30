//! Exact bounded real integer tensor operations.
pub type Matrix = Vec<Vec<i64>>;
type Result<T> = std::result::Result<T, &'static str>;
fn validate(a:&Matrix)->Result<()> {
    if a.is_empty() || a.len()>8 || a[0].is_empty() || a[0].len()>8 ||
        a.iter().any(|r|r.len()!=a[0].len()||r.iter().any(|&x|!(-16..=16).contains(&x))) {Err("Invalid matrix")} else {Ok(())}
}
fn build(m:usize,n:usize,f:impl Fn(usize,usize)->i64)->Matrix{(0..m).map(|i|(0..n).map(|j|f(i,j)).collect()).collect()}
fn tr(a:&Matrix)->Matrix{build(a[0].len(),a.len(),|i,j|a[j][i])}
fn mul(a:&Matrix,b:&Matrix)->Matrix{build(a.len(),b[0].len(),|i,j|(0..b.len()).map(|k|a[i][k]*b[k][j]).sum())}
fn trace(a:&Matrix)->i64{(0..a.len()).map(|i|a[i][i]).sum()}
pub fn exact_tensor_contract(a:&Matrix,b:&Matrix)->Result<Matrix>{validate(a)?;validate(b)?;if a[0].len()!=b.len(){return Err("Contracted dimensions differ")}Ok(mul(a,b))}
pub fn exact_tensor_kronecker(a:&Matrix,b:&Matrix)->Result<Matrix>{validate(a)?;validate(b)?;let(m,n)=(b.len(),b[0].len());Ok(build(a.len()*m,a[0].len()*n,|i,j|a[i/m][j/n]*b[i%m][j%n]))}
pub fn exact_operator_commutator(a:&Matrix,b:&Matrix)->Result<(Matrix,i64,i64)>{validate(a)?;validate(b)?;let n=a.len();if a[0].len()!=n||b.len()!=n||b[0].len()!=n{return Err("Expected square operators")}let(ab,ba)=(mul(a,b),mul(b,a));Ok((build(n,n,|i,j|ab[i][j]-ba[i][j]),trace(a),trace(b)))}
#[derive(Debug,PartialEq)]
pub struct Reduction{pub left:Matrix,pub right:Matrix,pub denominator:i64,pub purity_numerator:i64,pub purity_denominator:i64}
pub fn exact_bipartite_reduction(a:&Matrix)->Result<Reduction>{
    validate(a)?;let(left,right)=(mul(a,&tr(a)),mul(&tr(a),a));let denominator=trace(&left);
    if denominator==0{return Err("Zero state")}let purity_numerator=left.iter().flatten().map(|v|v*v).sum();
    Ok(Reduction{left,right,denominator,purity_numerator,purity_denominator:denominator*denominator})
}
#[derive(Debug,PartialEq)]
pub struct Channel{pub completeness:Matrix,pub factors:Vec<Matrix>,pub out:Matrix,pub denominator:i64}
pub fn exact_real_kraus_channel(a:&Matrix,ks:&[Matrix],scale:i64)->Result<Channel>{
    validate(a)?;if ks.is_empty()||ks.len()>8||!(1..=16384).contains(&scale){return Err("Kraus count/scale")}
    let n=a.len();
    for k in ks{validate(k)?;if k.len()!=ks[0].len()||k[0].len()!=n{return Err("Kraus shapes")}}
    let products:Vec<_>=ks.iter().map(|k|mul(&tr(k),k)).collect();
    let completeness=build(n,n,|i,j|products.iter().map(|p|p[i][j]).sum());
    if (0..n).any(|i|(0..n).any(|j|completeness[i][j]!=if i==j{scale}else{0})){return Err("Kraus completeness")}
    let original=exact_bipartite_reduction(a)?;
    let factors:Vec<_>=ks.iter().map(|k|mul(k,a)).collect();
    let grams:Vec<_>=factors.iter().map(|f|mul(f,&tr(f))).collect();
    let out=build(ks[0].len(),ks[0].len(),|i,j|grams.iter().map(|g|g[i][j]).sum());
    Ok(Channel{completeness,factors,out,denominator:scale*original.denominator})
}
#[cfg(test)]mod tests{
    use super::*;
    fn parse(s:&str)->Matrix{s.split(';').map(|r|r.split(',').map(|v|v.parse().unwrap()).collect()).collect()}
    fn append(out:&mut Vec<i64>,m:Matrix){out.extend(m.into_iter().flatten());}
    #[test]fn fixtures(){
        for line in include_str!("../tests/fixtures/exact-tensors.tsv").lines(){
            let p:Vec<_>=line.split('|').collect();let a=parse(p[1]);let mut got=vec![];
            match p[0]{
                "contract"=>append(&mut got,exact_tensor_contract(&a,&parse(p[2])).unwrap()),
                "kron"=>append(&mut got,exact_tensor_kronecker(&a,&parse(p[2])).unwrap()),
                "commutator"=>{let(m,x,y)=exact_operator_commutator(&a,&parse(p[2])).unwrap();append(&mut got,m);got.extend([x,y]);},
                "reduction"=>{let r=exact_bipartite_reduction(&a).unwrap();append(&mut got,r.left);append(&mut got,r.right);got.extend([r.denominator,r.purity_numerator,r.purity_denominator]);},
                "channel"=>{let ks:Vec<_>=p[2].split('!').map(parse).collect();let r=exact_real_kraus_channel(&a,&ks,p[3].parse().unwrap()).unwrap();assert_eq!(trace(&r.out),r.denominator);append(&mut got,r.completeness);for f in r.factors{append(&mut got,f)}append(&mut got,r.out);got.push(r.denominator);},
                _=>panic!("Unknown fixture")
            }
            assert_eq!(got,p[4].split(',').map(|v|v.parse::<i64>().unwrap()).collect::<Vec<_>>(),"{}",p[0]);
        }
    }
    #[test]fn domains(){
        for a in [vec![],vec![vec![0]],vec![vec![17]],vec![vec![i64::MIN]],vec![vec![1],vec![2,3]]]{assert!(exact_bipartite_reduction(&a).is_err())}
        assert!(exact_tensor_contract(&vec![vec![1,2]],&vec![vec![1]]).is_err());
        assert!(exact_operator_commutator(&vec![vec![1,2]],&vec![vec![1,2]]).is_err());
        assert!(exact_real_kraus_channel(&vec![vec![1]],&[vec![vec![1]]],2).is_err());
    }
}
