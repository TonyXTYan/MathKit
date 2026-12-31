//! Bounded exact complex qubit channel, actual parent #121 real path reused.
#[path="exact_tensors.rs"] mod exact_tensors;
use self::exact_tensors::exact_real_kraus_channel;
pub type C=[i64;2];
pub type Matrix=Vec<Vec<C>>;
type R<T>=Result<T,&'static str>;
fn validate(a:&Matrix,lo:usize,hi:usize)->R<()>{
 if a.len()!=2 || !(lo..=hi).contains(&a[0].len()) || a.iter().any(|r|r.len()!=a[0].len()||r.iter().any(|z|z.iter().any(|v|!(-5..=5).contains(v)))){Err("bounded Gaussian matrix")}else{Ok(())}
}
fn add(a:C,b:C)->C{[a[0]+b[0],a[1]+b[1]]}
fn mul(a:C,b:C)->C{[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]]}
fn conj(a:C)->C{[a[0],-a[1]]}
fn abs2(a:C)->i128{let(x,y)=(a[0] as i128,a[1] as i128);x*x+y*y}
fn sum(xs:impl IntoIterator<Item=C>)->C{xs.into_iter().fold([0,0],add)}
fn make(m:usize,n:usize,f:impl Fn(usize,usize)->C)->Matrix{(0..m).map(|i|(0..n).map(|j|f(i,j)).collect()).collect()}
fn dag(a:&Matrix)->Matrix{make(a[0].len(),a.len(),|i,j|conj(a[j][i]))}
fn product(a:&Matrix,b:&Matrix)->Matrix{make(a.len(),b[0].len(),|i,j|sum((0..a[0].len()).map(|k|mul(a[i][k],b[k][j]))))}
fn gram(a:&Matrix)->Matrix{product(a,&dag(a))}
fn trace(a:&Matrix)->C{sum((0..a.len()).map(|i|a[i][i]))}
fn real(a:&Matrix)->bool{a.iter().flatten().all(|z|z[1]==0)}
fn reals(a:&Matrix)->Vec<Vec<i64>>{a.iter().map(|r|r.iter().map(|v|v[0]).collect()).collect()}
fn ck(v:bool)->R<()>{if v{Ok(())}else{Err("internal exact channel certificate failure")}}
fn det(a:&Matrix)->R<i128>{let(x,y)=(a[0][0],a[1][1]);ck(x[1]==0&&y[1]==0&&a[0][1]==conj(a[1][0]))?;Ok(x[0] as i128*y[0] as i128-abs2(a[0][1]))}
fn rat(n:i128,d:i128)->String{let(mut a,mut b)=(n.abs(),d);while b!=0{let r=a%b;a=b;b=r;}let(n,d)=(n/a,d/a);if d==1{n.to_string()}else{format!("{}/{}",n,d)}}
#[derive(Debug,PartialEq)]
pub struct Fidelity{pub overlap:String,pub determinant_product:String,pub squared_fidelity:f64,pub exact_zero:bool,pub exact_one:bool}
fn fidelity(a:&Matrix,t:i64,b:&Matrix,u:i64)->R<Fidelity>{
 let den=t as i128*u as i128;let tr=trace(&product(a,b));let overlap=tr[0] as i128;let(da,db)=(det(a)?,det(b)?);let rad=da*db;let gap=den-overlap;
 ck(tr[1]==0&&da>=0&&db>=0&&overlap>=0&&overlap<=den&&gap*gap>=4*rad)?;
 let one=gap*gap==4*rad;let zero=overlap==0&&rad==0;let score=if one{1.0}else if zero{0.0}else{overlap as f64/den as f64+2.0*(rad as f64).sqrt()/den as f64};
 Ok(Fidelity{overlap:rat(overlap,den),determinant_product:rat(rad,den*den),squared_fidelity:score,exact_zero:zero,exact_one:one})
}
#[derive(Debug,PartialEq)]
pub struct State{pub input_numerator:Matrix,pub input_denominator:i64,pub kraus_factors:Vec<Matrix>,pub output_numerator:Matrix,pub output_denominator:i64,pub choi_action_numerator:Matrix,pub real_parent_parity:Option<bool>}
fn state(a:&Matrix,k:&[Matrix],scale:i64,choi:&Matrix,completeness:&Matrix)->R<State>{
 let g=gram(a);let [t,im]=trace(&g);if t==0{return Err("zero state cannot be normalized")}ck(im==0&&det(&g)? >=0)?;
 let factors:Vec<_>=k.iter().map(|v|product(v,a)).collect();let grams:Vec<_>=factors.iter().map(gram).collect();
 let h=make(2,2,|i,j|sum(grams.iter().map(|v|v[i][j])));let u=scale*t;
 let action=make(2,2,|o,p|sum((0..2).flat_map(|i|(0..2).map(move |j|(i,j))).map(|(i,j)|mul(g[i][j],choi[2*i+o][2*j+p]))));
 ck(h==action&&trace(&h)==[u,0]&&det(&h)? >=0)?;
 let parity=if k.iter().all(real)&&real(a){let p=exact_real_kraus_channel(&reals(a),&k.iter().map(reals).collect::<Vec<_>>(),scale)?;
 ck(p.denominator==u&&p.out==reals(&h)&&p.completeness==reals(completeness)&&p.factors==factors.iter().map(reals).collect::<Vec<_>>())?;Some(true)}else{None};
 Ok(State{input_numerator:g,input_denominator:t,kraus_factors:factors,output_numerator:h,output_denominator:u,choi_action_numerator:action,real_parent_parity:parity})
}
#[derive(Debug,PartialEq)]
pub struct ChannelFidelity{pub input:Fidelity,pub output:Fidelity}
#[derive(Debug,PartialEq)]
pub struct Channel{pub completeness:Matrix,pub choi_columns:Vec<Vec<C>>,pub choi_numerator:Matrix,pub choi_denominator:i64,pub choi_trace_out_numerator:Matrix,pub first:State,pub second:Option<State>,pub fidelity:Option<ChannelFidelity>}
pub fn qubit_channel_exact(a:&Matrix,k:&[Matrix],scale:i64,other:Option<&Matrix>)->R<Channel>{
 validate(a,1,4)?;if let Some(b)=other{validate(b,1,4)?;}if !(1..=400).contains(&scale)||!(1..=4).contains(&k.len()){return Err("Kraus count/scale")}
 for v in k{validate(v,2,2)?}
 let complete:Vec<_>=k.iter().map(|v|product(&dag(v),v)).collect();
 let completeness=make(2,2,|i,j|sum(complete.iter().map(|v|v[i][j])));
 if completeness!=make(2,2,|i,j|[if i==j{scale}else{0},0]){return Err("Kraus completeness failed")}
 let columns:Vec<Vec<C>>=k.iter().map(|v|(0..4).map(|i|v[i%2][i/2]).collect()).collect();
 let choi=make(4,4,|i,j|sum(columns.iter().map(|v|mul(v[i],conj(v[j])))));
 let ptr=make(2,2,|i,j|sum((0..2).map(|o|choi[2*i+o][2*j+o])));
 ck(ptr==make(2,2,|i,j|conj(completeness[i][j]))&&trace(&choi)==[2*scale,0])?;
 let first=state(a,k,scale,&choi,&completeness)?;
 let second=match other{Some(b)=>Some(state(b,k,scale,&choi,&completeness)?),None=>None};
 let fid=if let Some(ref b)=second{Some(ChannelFidelity{input:fidelity(&first.input_numerator,first.input_denominator,&b.input_numerator,b.input_denominator)?,output:fidelity(&first.output_numerator,first.output_denominator,&b.output_numerator,b.output_denominator)?})}else{None};
 Ok(Channel{completeness,choi_columns:columns,choi_numerator:choi,choi_denominator:scale,choi_trace_out_numerator:ptr,first,second,fidelity:fid})
}
