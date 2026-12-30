type R<T>=Result<T,&'static str>;
const SCALE:i64=1_000_000;
fn integer(x:i64,l:i64,u:i64)->R<i64>{if x<l||x>u{Err("invalid bounded integer")}else{Ok(x)}}
fn weights(v:&[i64])->R<()>{if v.is_empty()||v.len()>128||v.iter().any(|&x|!(0..=SCALE).contains(&x))||v.iter().all(|&x|x==0){Err("invalid weight vector")}else{Ok(())}}
fn sum(v:impl IntoIterator<Item=f64>)->f64{let(mut s,mut c)=(0.,0.);for v in v{let y=v-c;let t=s+y;c=(t-s)-y;s=t;}s}
fn fdiv(pt:i64,qt:i64,p:i64,q:i64)->f64{
 if p==0{return q as f64/qt as f64}
 let a=p*qt;let b=q*pt;let d=a-b;if d==0{return 0.}let t=d as f64/b as f64;
 let f=if t.abs()<=0.125{let mut h=0.;for k in (2..=24).rev(){h=h*t+(if k%2==0{1.}else{-1.})/(k*(k-1)) as f64;}t*t*h}else{let r=a as f64/b as f64;r*r.ln()-r+1.};
 q as f64/qt as f64*f
}
fn kl(p:&[i64],q:&[i64],pt:i64,qt:i64)->Option<f64>{if p.iter().zip(q).any(|(&a,&b)|a>0&&b==0){None}else{Some(sum(p.iter().zip(q).filter(|(_,b)|**b!=0).map(|(&a,&b)|fdiv(pt,qt,a,b))))}}
#[derive(Debug,PartialEq)]pub struct Info{pub entropy:f64,pub cross_entropy:Option<f64>,pub kl_divergence:Option<f64>,pub support_mismatch:bool}
pub fn finite_information_metrics(p:&[i64],q:&[i64])->R<Info>{
 weights(p)?;weights(q)?;if p.len()!=q.len(){return Err("support length mismatch")}
 let pt=p.iter().sum::<i64>();let qt=q.iter().sum::<i64>();
 let entropy=sum(p.iter().filter(|&&v|v!=0).map(|&v|v as f64/pt as f64*((pt-v) as f64/v as f64).ln_1p()));
 let divergence=kl(p,q,pt,qt);let cross=divergence.map(|_|sum(p.iter().zip(q).filter(|(v,_)|**v!=0).map(|(&v,&w)|v as f64/pt as f64*((qt-w) as f64/w as f64).ln_1p())));
 Ok(Info{entropy,cross_entropy:cross,kl_divergence:divergence,support_mismatch:divergence.is_none()})
}
enum Tree{Leaf(usize),Branch(Box<Tree>,Box<Tree>)}
fn tree_for(w:&[i64])->(i64,Tree){
 let mut v:Vec<_>=w.iter().enumerate().filter(|(_,x)|**x!=0).map(|(i,&x)|(x,i,Tree::Leaf(i))).collect();
 while v.len()>1{v.sort_by_key(|x|(x.0,x.1));let a=v.remove(0);let b=v.remove(0);v.push((a.0+b.0,a.1.min(b.1),Tree::Branch(Box::new(a.2),Box::new(b.2))))}
 let (total,_,root)=v.pop().unwrap();(total,root)
}
fn walk(t:&Tree,c:&mut[Option<String>],prefix:&mut String){match t{
 Tree::Leaf(i)=>c[*i]=Some(if prefix.is_empty(){"0".into()}else{prefix.clone()}),
 Tree::Branch(a,b)=>{prefix.push('0');walk(a,c,prefix);prefix.pop();prefix.push('1');walk(b,c,prefix);prefix.pop();}
}}
fn gcd(mut a:i64,mut b:i64)->i64{while b!=0{(a,b)=(b,a%b)}a}
#[derive(Debug,PartialEq)]pub struct Codebook{pub codes:Vec<Option<String>>,pub weighted_bits:i64,pub total_weight:i64,pub average_bits:[i64;2]}
pub fn huffman_codebook_exact(w:&[i64])->R<Codebook>{
 weights(w)?;let(total,root)=tree_for(w);let mut codes=vec![None;w.len()];walk(&root,&mut codes,&mut String::new());
 let cost=w.iter().zip(&codes).map(|(&v,c)|v*c.as_ref().map_or(0,|s|s.len()) as i64).sum::<i64>();let g=gcd(cost,total);
 Ok(Codebook{codes,weighted_bits:cost,total_weight:total,average_bits:[cost/g,total/g]})
}
pub fn huffman_encode_exact(w:&[i64],symbols:&[i64])->R<String>{
 let c=huffman_codebook_exact(w)?.codes;if symbols.len()>4096{return Err("invalid message length")}let mut out=String::new();
 for &x in symbols{let i=integer(x,0,c.len() as i64-1)? as usize;let s=c[i].as_ref().ok_or("zero-weight symbol")?;out.push_str(s);if out.len()>65536{return Err("bit limit exceeded")}}
 Ok(out)
}
pub fn huffman_decode_exact(w:&[i64],bits:&str)->R<Vec<i64>>{
 weights(w)?;if bits.len()>65536||bits.bytes().any(|b|b!=b'0'&&b!=b'1'){return Err("invalid bit string")}
 let(_,root)=tree_for(w);
 if let Tree::Leaf(i)=root{if bits.len()>4096||bits.contains('1'){return Err("invalid singleton code or length")}return Ok(vec![i as i64;bits.len()])}
 let mut out=Vec::new();let mut node=&root;
 for b in bits.bytes(){if let Tree::Branch(a,c)=node{node=if b==b'0'{a}else{c}}else{return Err("invalid code state")}
   if let Tree::Leaf(i)=node{out.push(*i as i64);if out.len()>4096{return Err("message limit exceeded")}node=&root;}
 }
 if !std::ptr::eq(node,&root){return Err("incomplete final code")}Ok(out)
}
fn logs(p:i64)->(f64,f64){if p<=SCALE/2{let z=p as f64/SCALE as f64;(z.ln(),(-z).ln_1p())}else{let z=(SCALE-p) as f64/SCALE as f64;((-z).ln_1p(),z.ln())}}
#[derive(Debug,PartialEq)]pub struct Cgf{pub cgf:f64,pub tilted_mean:f64,pub tilted_variance:f64}
pub fn bernoulli_cgf_reference(p:i64,t:f64)->R<Cgf>{
 integer(p,0,SCALE)?;if !t.is_finite()||t.abs()>1000.{return Err("invalid tilt")}
 if p==0{return Ok(Cgf{cgf:0.,tilted_mean:0.,tilted_variance:0.})}
 if p==SCALE{return Ok(Cgf{cgf:t,tilted_mean:1.,tilted_variance:0.})}
 let(lp,lq)=logs(p);let a=lq;let b=lp+t;let m=a.max(b);let cgf=if t.abs()<=0.5{(p as f64/SCALE as f64*t.exp_m1()).ln_1p()}else{m+(a.min(b)-m).exp().ln_1p()};
 let v=(-(b-a).abs()).exp();let den=1.+v;let(mean,comp)=if b>=a{(1./den,v/den)}else{(v/den,1./den)};
 Ok(Cgf{cgf,tilted_mean:mean,tilted_variance:mean*comp})
}
fn logmass(n:i64,k:i64,p:i64)->f64{let(lp,lq)=logs(p);let r=k.min(n-k);sum((1..=r).map(|j|((n-2*j+1) as f64/j as f64).ln_1p()))+k as f64*lp+(n-k) as f64*lq}
fn direct(n:i64,k:i64,p:i64,upper:bool)->R<f64>{
 let mut terms=vec![1.];let mut t=1.;
 if upper{for j in k..n{t*=((n-j)*p) as f64/((j+1)*(SCALE-p)) as f64;terms.push(t);if t==0.{break}}}
 else{for j in (1..=k).rev(){t*=(j*(SCALE-p)) as f64/((n-j+1)*p) as f64;terms.push(t);if t==0.{break}}}
 let l=logmass(n,k,p)+sum(terms).ln();if !l.is_finite()||l>=0.{Err("unresolved rounded tail")}else{Ok(l)}
}
#[derive(Debug,PartialEq)]pub struct BinomialTail{pub tail:f64,pub log_tail:Option<f64>,pub complement:f64,pub log_complement:Option<f64>,pub rate:Option<f64>,pub chernoff_bound:f64,pub log_chernoff:Option<f64>}
pub fn binomial_tail_rate_reference(n:i64,k:i64,p:i64)->R<BinomialTail>{
 integer(n,1,4096)?;integer(k,0,n+1)?;integer(p,0,SCALE)?;
 if k==0||p==SCALE&&k<=n{return Ok(BinomialTail{tail:1.,log_tail:Some(0.),complement:0.,log_complement:None,rate:Some(0.),chernoff_bound:1.,log_chernoff:Some(0.)})}
 if k>n||p==0{return Ok(BinomialTail{tail:0.,log_tail:None,complement:1.,log_complement:Some(0.),rate:None,chernoff_bound:0.,log_chernoff:None})}
 let up=k*SCALE>n*p;let l=direct(n,if up{k}else{k-1},p,up)?;let a=l.exp();let b=-l.exp_m1();let lb=if a<=0.5{(-a).ln_1p()}else{b.ln()};
 let rate=if up{kl(&[k,n-k],&[p,SCALE-p],n,SCALE).unwrap()}else{0.};let lc=-(n as f64)*rate;
 Ok(BinomialTail{tail:if up{a}else{b},log_tail:Some(if up{l}else{lb}),complement:if up{b}else{a},log_complement:Some(if up{lb}else{l}),rate:Some(rate),chernoff_bound:lc.exp(),log_chernoff:Some(lc)})
}
#[cfg(test)]
mod tests{
use super::*;
fn seq(s:&str)->Vec<i64>{s.split(',').map(|v|v.parse().unwrap()).collect()}
fn close(a:Option<f64>,b:&str,tol:f64){if b=="-"{assert_eq!(a,None)}else{let y:f64=b.parse().unwrap();let x=a.unwrap();assert!((x-y).abs()<=f64::from_bits(1).max(y.abs()*tol),"{} vs {}",x,y);}}
#[test]fn information(){
 let a=include_str!("../tests/fixtures/finite-information.tsv");assert_eq!(a.lines().count(),76);
 for l in a.lines(){let s:Vec<_>=l.split('\t').collect();let g=finite_information_metrics(&seq(s[0]),&seq(s[1])).unwrap();close(Some(g.entropy),s[2],5e-12);close(g.cross_entropy,s[3],5e-12);close(g.kl_divergence,s[4],5e-12);assert_eq!(g.support_mismatch,s[5]=="1");}
}
#[test]fn huffman(){
 let a=include_str!("../tests/fixtures/huffman.tsv");assert_eq!(a.lines().count(),72);
 for l in a.lines(){let s:Vec<_>=l.split('\t').collect();let w=seq(s[0]);let symbols=if s[1]=="-"{vec![]}else{seq(s[1])};let codes=s[2].split(',').map(|v|if v=="-"{None}else{Some(v.to_string())}).collect();let avg=seq(s[5]);let bits=if s[6]=="-"{""}else{s[6]};
 assert_eq!(huffman_codebook_exact(&w).unwrap(),Codebook{codes,weighted_bits:s[3].parse().unwrap(),total_weight:s[4].parse().unwrap(),average_bits:[avg[0],avg[1]]});
 assert_eq!(huffman_encode_exact(&w,&symbols).unwrap(),bits);assert_eq!(huffman_decode_exact(&w,bits).unwrap(),symbols);}
}
#[test]fn tails(){
 let a=include_str!("../tests/fixtures/bernoulli-cgf.tsv");let b=include_str!("../tests/fixtures/binomial-tail.tsv");assert_eq!(a.lines().count(),71);assert_eq!(b.lines().count(),79);
 for l in a.lines(){let s:Vec<_>=l.split('\t').collect();let g=bernoulli_cgf_reference(s[0].parse().unwrap(),s[1].parse().unwrap()).unwrap();for (v,w) in [g.cgf,g.tilted_mean,g.tilted_variance].iter().zip(&s[2..]){close(Some(*v),w,5e-11)}}
 for l in b.lines(){let s:Vec<_>=l.split('\t').collect();let g=binomial_tail_rate_reference(s[0].parse().unwrap(),s[1].parse().unwrap(),s[2].parse().unwrap()).unwrap();for (v,w) in [Some(g.tail),g.log_tail,Some(g.complement),g.log_complement,g.rate,Some(g.chernoff_bound),g.log_chernoff].iter().zip(&s[3..]){close(*v,w,5e-11)}}
}
#[test]fn guards(){
 assert_eq!(finite_information_metrics(&[1,2],&[2,4]).unwrap().kl_divergence,Some(0.));
 assert_eq!(finite_information_metrics(&[1,0],&[0,1]).unwrap().kl_divergence,None);
 assert!(finite_information_metrics(&[1000000,999999],&[999999,999998]).unwrap().kl_divergence.unwrap()>0.);
 assert_eq!(huffman_codebook_exact(&[0,5]).unwrap().codes,vec![None,Some("0".into())]);
 for w in [vec![],vec![0],vec![-1],vec![1000001],vec![1;129]]{assert!(huffman_codebook_exact(&w).is_err());}
 assert!(finite_information_metrics(&[1],&[1,1]).is_err());
 for s in [vec![0],vec![2],vec![1;4097]]{assert!(huffman_encode_exact(&[0,1],&s).is_err());}
 for b in ["1".to_string(),"x".to_string(),"0".repeat(4097),"0".repeat(65537)]{assert!(huffman_decode_exact(&[0,1],&b).is_err());}
 assert!(huffman_decode_exact(&[1,1,1],"1").is_err());
 let mut fib=vec![1,1];loop{let n=fib[fib.len()-1]+fib[fib.len()-2];if n>1_000_000{break}fib.push(n)}
 assert!(huffman_encode_exact(&fib,&vec![0;4096]).is_err());
 for(p,t)in [(-1,0.),(1000001,0.),(1,1001.),(1,f64::NAN)]{assert!(bernoulli_cgf_reference(p,t).is_err());}
 for[n,k,p]in [[0,0,1],[4097,1,1],[1,-1,1],[1,3,1],[1,1,-1],[1,1,1000001]]{assert!(binomial_tail_rate_reference(n,k,p).is_err());}
 assert!(binomial_tail_rate_reference(4096,4096,1).unwrap().log_tail.unwrap() < -50000.);
}
}
