#[path="inference_softmax.rs"] pub mod inference_softmax;
use self::inference_softmax::{dense_layer,stable_softmax,softmax_cross_entropy,Activation,Softmax};
type R<T>=Result<T,&'static str>;
#[derive(Clone,Debug,PartialEq)]
pub struct Parameters{pub weights:Vec<Vec<f64>>,pub bias:Vec<f64>}
fn real(x:f64,lo:f64,hi:f64)->R<f64>{if x.is_finite()&&lo<=x&&x<=hi{Ok(x)}else{Err("numeric bound")}}
fn count(n:usize,lo:usize,hi:usize)->R<usize>{if lo<=n&&n<=hi{Ok(n)}else{Err("integer bound")}}
fn vector(x:&[f64],n:usize,lo:f64,hi:f64)->R<()> {if x.len()!=n{return Err("vector shape")}for v in x{real(*v,lo,hi)?;}Ok(())}
pub fn digit_model(m:&[Parameters])->R<Vec<Parameters>>{count(m.len(),1,2)?;let mut d=0;for (i,l) in m.iter().enumerate(){let last=i==m.len()-1;let n=count(l.weights.len(),if last{2}else{1},if last{10}else{20})?;if i==0{d=count(l.weights[0].len(),1,64)?}for w in &l.weights{vector(w,d,-20.,20.)?;}vector(&l.bias,n,-20.,20.)?;d=n;}Ok(m.to_vec())}
fn dim(s:&str)->R<usize>{if s.is_empty()||s.len()>2||!s.bytes().all(|c|c.is_ascii_digit()){return Err("dimension token")}s.parse().map_err(|_|"dimension token")}
fn decimal(s:&str)->R<f64>{let u=s.strip_prefix('-').unwrap_or(s);let p:Vec<_>=u.split('.').collect();if p.len()!=2||p[0].is_empty()||p[0].len()>2||p[1].len()!=12||!p.iter().all(|x|x.bytes().all(|c|c.is_ascii_digit())){return Err("weight token")}s.parse().map_err(|_|"weight token")}
pub fn parse_digit_model(text:&str)->R<Vec<Parameters>>{if text.len()>40000{return Err("model text size")}let lines:Vec<_>=text.trim_end().lines().collect();let first=lines.first().ok_or("dimension token")?;let dims=first.split('\t').map(dim).collect::<R<Vec<_>>>()?;count(dims.len(),2,3)?;count(dims[0],1,64)?;count(*dims.last().unwrap(),2,10)?;if dims.len()==3{count(dims[1],1,20)?;}if lines.len()!=1+dims[1..].iter().sum::<usize>(){return Err("row count")}
 let(mut row,mut m)=(1,vec![]);for d in dims.windows(2){let(mut w,mut b)=(vec![],vec![]);for _ in 0..d[1]{let v=lines[row].split('\t').map(decimal).collect::<R<Vec<_>>>()?;row+=1;if v.len()!=d[0]+1{return Err("weight row shape")}b.push(v[0]);w.push(v[1..].to_vec());}m.push(Parameters{weights:w,bias:b});}digit_model(&m)}
pub fn normalize_digit_pixels(pixels:&[u8])->R<Vec<f64>>{if pixels.len()!=64||pixels.iter().any(|v|*v>16){return Err("pixel shape or bound")}Ok(pixels.iter().map(|v|*v as f64/16.).collect())}
#[derive(Clone,Debug)]
pub struct TraceLayer{pub input:Vec<f64>,pub pre_activation:Vec<f64>,pub activation:Vec<f64>,pub used_activation:Vec<f64>}
#[derive(Clone,Debug)]
pub struct Trace{pub input:Vec<f64>,pub layers:Vec<TraceLayer>,pub logits:Vec<f64>,pub softmax:Softmax,pub intervention:Option<(usize,f64)>}
fn block(w:&[Vec<f64>],b:&[f64],x:&[f64],act:Activation)->R<TraceLayer>{let(mut pre,mut activation)=(vec![],vec![]);for (r,wb) in w.chunks(16).enumerate(){let a=dense_layer(wb,&b[16*r..16*r+wb.len()],x,act)?;pre.extend(a.pre_activation);activation.extend(a.activation);}Ok(TraceLayer{input:x.to_vec(),pre_activation:pre,used_activation:activation.clone(),activation})}
fn transpose(a:&[Vec<f64>])->Vec<Vec<f64>>{(0..a[0].len()).map(|j|a.iter().map(|r|r[j]).collect()).collect()}
fn forward(m:&[Parameters],x:&[f64],intervention:Option<(usize,f64)>)->R<Trace>{vector(x,m[0].weights[0].len(),0.,1.)?;if m.len()==1&&intervention.is_some(){return Err("linear model has no hidden activation")}
 let(mut traces,mut a)=(vec![],x.to_vec());for (i,l) in m.iter().enumerate(){let hidden=i<m.len()-1;let mut r=block(&l.weights,&l.bias,&a,if hidden{Activation::Relu}else{Activation::Linear})?;
 if hidden{if let Some((j,v))=intervention{count(j,0,l.weights.len()-1)?;r.used_activation[j]=real(v,0.,1300.)?;}}
 a=r.used_activation.clone();traces.push(r);}let softmax=stable_softmax(&a)?;Ok(Trace{input:x.to_vec(),layers:traces,logits:a,softmax,intervention})}
pub fn digit_forward(m:&[Parameters],x:&[f64],intervention:Option<(usize,f64)>)->R<Trace>{forward(&digit_model(m)?,x,intervention)}
pub fn digit_contributions(m:&[Parameters],x:&[f64],layer:usize,row:usize,intervention:Option<(usize,f64)>)->R<(Vec<f64>,f64,f64)>{let m=digit_model(m)?;let f=forward(&m,x,intervention)?;count(layer,0,m.len()-1)?;count(row,0,m[layer].weights.len()-1)?;let r=&f.layers[layer];Ok((m[layer].weights[row].iter().zip(&r.input).map(|(w,v)|w*v).collect(),m[layer].bias[row],r.pre_activation[row]))}
fn mean_outer(ds:&[Vec<f64>],xs:&[Vec<f64>])->R<Parameters>{let d=transpose(ds);let x=transpose(xs);let n=ds.len();let b=vec![0.;d.len()];let mut cols=vec![];for c in x{cols.push(block(&d,&b,&c,Activation::Linear)?.pre_activation.iter().map(|v|v/n as f64).collect());}
 Ok(Parameters{weights:transpose(&cols),bias:block(&d,&b,&vec![1.;n],Activation::Linear)?.pre_activation.iter().map(|v|v/n as f64).collect()})}
#[derive(Debug)]
pub struct Gradient{pub gradients:Vec<Parameters>,pub mean_loss:f64,pub correct:usize,pub count:usize,pub kinks:usize}
pub fn digit_batch_gradient(m:&[Parameters],features:&[Vec<f64>],labels:&[usize])->R<Gradient>{let m=digit_model(m)?;let n=count(features.len(),1,64)?;if labels.len()!=n{return Err("batch shape")}let k=m.last().unwrap().weights.len();let(mut fs,mut dl,mut s,mut comp,mut correct)=(vec![],vec![],0.,0.,0);
 for (x,y) in features.iter().zip(labels){count(*y,0,k-1)?;let f=forward(&m,x,None)?;let r=softmax_cross_entropy(&f.logits,*y)?;let z=r.loss-comp;let t=s+z;comp=(t-s)-z;s=t;correct+=usize::from(r.softmax.prediction==*y);dl.push(r.gradient);fs.push(f);}
 let hs:Vec<_>=fs.iter().map(|f|f.layers.last().unwrap().input.clone()).collect();let mut gradients=vec![mean_outer(&dl,&hs)?];let mut kinks=0;
 if m.len()==2{let vt=transpose(&m[1].weights);let b=vec![0.;vt.len()];let mut dh=vec![];for (d,f) in dl.iter().zip(&fs){let z=&f.layers[0].pre_activation;kinks+=z.iter().filter(|v|**v==0.).count();dh.push(block(&vt,&b,d,Activation::Linear)?.pre_activation.into_iter().zip(z).map(|(v,a)|if *a>0.{v}else{0.}).collect());}gradients.insert(0,mean_outer(&dh,features)?);}
 Ok(Gradient{gradients,mean_loss:s/n as f64,correct,count:n,kinks})}
pub fn digit_gradient_step(m:&[Parameters],features:&[Vec<f64>],labels:&[usize],rate:f64)->R<(Vec<Parameters>,Gradient)>{real(rate,f64::from_bits(1),1.)?;let mut m=digit_model(m)?;let before=digit_batch_gradient(&m,features,labels)?;for(l,g)in m.iter_mut().zip(&before.gradients){for(r,d)in l.weights.iter_mut().zip(&g.weights){for(w,v)in r.iter_mut().zip(d){*w-=rate*v}}for(b,d)in l.bias.iter_mut().zip(&g.bias){*b-=rate*d}}
 Ok((digit_model(&m)?,before))}
pub struct DigitEditor{baseline:Vec<Parameters>,current:Vec<Parameters>,past:Vec<Vec<Parameters>>,future:Vec<Vec<Parameters>>}
impl DigitEditor {
 pub fn new(m:&[Parameters])->R<Self>{let m=digit_model(m)?;Ok(Self{baseline:m.clone(),current:m,past:vec![],future:vec![]})}
 pub fn model(&self)->Vec<Parameters>{self.current.clone()} pub fn baseline(&self)->Vec<Parameters>{self.baseline.clone()}
 pub fn can_undo(&self)->bool{!self.past.is_empty()} pub fn can_redo(&self)->bool{!self.future.is_empty()}
 fn commit(&mut self,m:Vec<Parameters>)->R<bool>{let m=digit_model(&m)?;if m==self.current{return Ok(false)}self.past.push(std::mem::replace(&mut self.current,m));if self.past.len()>32{self.past.remove(0);}self.future.clear();Ok(true)}
 pub fn edit(&mut self,layer:usize,row:usize,column:Option<usize>,value:f64)->R<bool>{let mut m=self.model();count(layer,0,m.len()-1)?;count(row,0,m[layer].weights.len()-1)?;real(value,-20.,20.)?;if let Some(j)=column{count(j,0,m[layer].weights[row].len()-1)?;m[layer].weights[row][j]=value}else{m[layer].bias[row]=value}self.commit(m)}
 pub fn reset_layer(&mut self,layer:usize)->R<bool>{let mut m=self.model();count(layer,0,m.len()-1)?;m[layer]=self.baseline[layer].clone();self.commit(m)}
 pub fn reset_all(&mut self)->R<bool>{self.commit(self.baseline())}
 pub fn undo(&mut self)->bool{if let Some(m)=self.past.pop(){self.future.push(std::mem::replace(&mut self.current,m));true}else{false}}
 pub fn redo(&mut self)->bool{if let Some(m)=self.future.pop(){self.past.push(std::mem::replace(&mut self.current,m));true}else{false}}
}

#[cfg(test)]mod tests {
 use super::*;
 fn ns(s:&str)->Vec<f64>{s.split(',').map(|v|v.parse().unwrap()).collect()}
 fn ints(s:&str)->Vec<usize>{s.split(',').map(|v|v.parse().unwrap()).collect()}
 fn unpack(d:&[usize],v:&[f64])->Vec<Parameters>{let mut m=vec![];let mut j=0;for a in d.windows(2){let(mut w,mut b)=(vec![],vec![]);for _ in 0..a[1]{b.push(v[j]);w.push(v[j+1..j+1+a[0]].to_vec());j+=1+a[0]}m.push(Parameters{weights:w,bias:b})}assert_eq!(j,v.len());m}
 fn flatten(m:&[Parameters])->Vec<f64>{let mut a=vec![];for l in m{for(r,b)in l.weights.iter().zip(&l.bias){a.push(*b);a.extend(r)}}a}
 fn near(a:f64,b:f64,tiny:bool){assert!((a-b).abs()<=(if tiny{5e-323f64}else{2e-12f64}).max(1e-10*b.abs()),"{} != {}",a,b)}
 fn compare(a:&[f64],b:&[f64],tiny:bool){assert_eq!(a.len(),b.len());for(x,y)in a.iter().zip(b){near(*x,*y,tiny)}}
 fn mlp()->Vec<Parameters>{parse_digit_model(include_str!("../data/digits/mlp.tsv")).unwrap()}
 #[test]fn oracle(){let m=mlp();let l=parse_digit_model(include_str!("../data/digits/linear.tsv")).unwrap();let files=[include_str!("../tests/digit-depth-fixtures-1.tsv"),include_str!("../tests/digit-depth-fixtures-2.tsv"),include_str!("../tests/digit-depth-fixtures-3.tsv"),include_str!("../tests/digit-depth-fixtures-4.tsv")];for line in files.iter().flat_map(|f|f.lines()).filter(|s|!s.starts_with('#')){let a:Vec<_>=line.split('\t').collect();if a[0]=="F"{let ov=if a[3]=="-"{None}else{let v=ns(a[3]);Some((v[0]as usize,v[1]))};let f=digit_forward(if a[1]=="mlp"{&m}else{&l},&ns(a[2]),ov).unwrap();let p:Vec<_>=f.layers.iter().flat_map(|x|x.pre_activation.iter().copied()).collect();let h:Vec<_>=f.layers.iter().flat_map(|x|x.activation.iter().copied()).collect();let u:Vec<_>=f.layers.iter().flat_map(|x|x.used_activation.iter().copied()).collect();compare(&p,&ns(a[4]),false);compare(&h,&ns(a[5]),false);compare(&u,&ns(a[6]),false);compare(&f.logits,&ns(a[7]),false);compare(&f.softmax.probabilities,&ns(a[8]),true);compare(&f.softmax.log_probabilities,&ns(a[9]),false);assert_eq!(f.softmax.prediction,a[10].parse().unwrap());}else{let m=unpack(&ints(a[1]),&ns(a[2]));let x:Vec<_>=a[3].split(';').map(ns).collect();let y=ints(a[4]);let g=digit_batch_gradient(&m,&x,&y).unwrap();let loss:f64=a[6].parse().unwrap();let tiny=loss>0.&&loss<1e-15;compare(&flatten(&g.gradients),&ns(a[5]),tiny);near(g.mean_loss,loss,tiny);assert_eq!(g.correct,a[7].parse().unwrap());assert_eq!(g.kinks,a[8].parse().unwrap());assert_eq!(g.count,x.len());}}}
 #[test]fn conditional_gradient(){let m=vec![Parameters{weights:vec![vec![0.5,0.25],vec![-0.1,0.4]],bias:vec![0.25,-0.7]},Parameters{weights:vec![vec![0.3,-0.4],vec![-0.5,0.1]],bias:vec![0.2,0.1]}];let x=vec![vec![0.5,0.75],vec![0.125,1.]];let y=[0,1];let g=digit_batch_gradient(&m,&x,&y).unwrap();assert_eq!(g.kinks,0);let loss=|p:&[Parameters]|digit_batch_gradient(p,&x,&y).unwrap().mean_loss;
 for l in 0..m.len(){for i in 0..m[l].weights.len(){for j in 0..=m[l].weights[i].len(){let(mut p,mut q)=(m.clone(),m.clone());let e=1e-5;let v=if j==0{p[l].bias[i]+=e;q[l].bias[i]-=e;g.gradients[l].bias[i]}else{p[l].weights[i][j-1]+=e;q[l].weights[i][j-1]-=e;g.gradients[l].weights[i][j-1]};assert!(((loss(&p)-loss(&q))/(2.*e)-v).abs()<2e-9)}}}
 assert!(loss(&digit_gradient_step(&m,&x,&y,0.02).unwrap().0)<g.mean_loss);
 let m=mlp();let x:Vec<_>=(0..64).map(|i|(i%17)as f64/16.).collect();let a=digit_forward(&m,&x,None).unwrap();let b=digit_forward(&m,&x,Some((19,2.25))).unwrap();assert_eq!(b.layers[0].used_activation[19],2.25);assert_eq!(a.layers[0].activation,b.layers[0].activation);assert_ne!(a.logits,b.logits);let(p,bias,pre)=digit_contributions(&m,&x,1,0,Some((19,2.25))).unwrap();assert_eq!(pre,b.logits[0]);near(p.iter().sum::<f64>()+bias,pre,false);
 let c=vec![Parameters{weights:vec![vec![1.,2f64.powi(-54),-1.],vec![0.;3]],bias:vec![0.;2]}];assert_eq!(digit_forward(&c,&[1.;3],None).unwrap().logits[0],2f64.powi(-54));}
 #[test]fn editor_guards(){let m=mlp();let mut e=DigitEditor::new(&m).unwrap();let mut x=e.model();x[0].weights[0][0]=20.;assert_eq!(e.model(),m);e.edit(0,19,Some(63),2.).unwrap();e.edit(1,9,None,-2.).unwrap();let edited=e.model();e.reset_layer(0).unwrap();assert_eq!(e.model()[0],m[0]);assert_ne!(e.model()[1],m[1]);assert!(e.undo());assert_eq!(e.model(),edited);assert!(e.redo());assert!(e.reset_all().unwrap());assert_eq!(e.model(),m);assert!(e.undo());assert!(e.edit(0,0,Some(0),5.).unwrap());assert!(!e.can_redo());assert!(!e.edit(0,0,Some(0),5.).unwrap());assert!(e.edit(0,0,Some(0),21.).is_err());
 let mut cap=DigitEditor::new(&m).unwrap();for i in 0..40{cap.edit(0,0,Some(0),if i%2==0{2.}else{1.}).unwrap();}let mut n=0;while cap.undo(){n+=1}assert_eq!(n,32);assert_eq!(normalize_digit_pixels(&[16;64]).unwrap(),vec![1.;64]);assert!(normalize_digit_pixels(&[17;64]).is_err());assert!(digit_model(&[]).is_err());assert!(digit_model(&[Parameters{weights:vec![vec![0.],vec![0.,1.]],bias:vec![0.,0.]}]).is_err());assert!(digit_model(&[Parameters{weights:vec![vec![f64::NAN],vec![0.]],bias:vec![0.,0.]}]).is_err());assert!(digit_forward(&m,&[1.;64],Some((20,0.))).is_err());assert!(digit_forward(&m,&[1.;63],None).is_err());assert!(parse_digit_model("2\t2\n0.000000000000\tbad").is_err());assert!(digit_batch_gradient(&m,&[vec![1.;64]],&[10]).is_err());}
}
