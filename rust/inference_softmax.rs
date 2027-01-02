//! Bounded Gaussian/Poisson likelihood and stable inspectable softmax classifier.
type Res<T>=Result<T,&'static str>;
const Z95:f64=1.959963984540054;
fn bound(x:f64,lo:f64,hi:f64)->Res<f64>{if x.is_finite()&&x>=lo&&x<=hi{Ok(x)}else{Err("numeric bound")}}
// Scaled error-free product expansions for bounded stored inputs.
const SCALE:f64=340282366920938463463374607431768211456.;
const UNSCALE:f64=8.636168555094445e-78;
fn grow(e:Vec<f64>,x:f64)->Vec<f64>{
    let mut out=Vec::new();let mut q=x;
    for v in e{let t=q+v;let b=t-q;let low=(q-(t-b))+(v-b);if low!=0.{out.push(low)}q=t;}
    if q!=0.{out.push(q)}out
}
fn ksum(xs:impl IntoIterator<Item=f64>)->f64{
    let mut e=Vec::new();for x in xs{e=grow(e,x);}e.iter().sum()
}
fn addprod(e:Vec<f64>,x:f64,y:f64)->Vec<f64>{
    let(a,b)=(x*SCALE,y*SCALE);if a==0.||b==0.{return e}
    let p=a*b;grow(grow(e,a.mul_add(b,-p)),p)
}
fn scaledtotal(e:Vec<f64>,d:f64)->f64{(ksum(e)/d)*UNSCALE}
fn dot(xs:impl IntoIterator<Item=(f64,f64)>,bias:f64,d:f64)->f64{
    let mut e=addprod(Vec::new(),bias,1.);for(a,b)in xs{e=addprod(e,a,b)}scaledtotal(e,d)
}
fn gaussian_obs(xs:&[f64])->Res<()>{
    if !(1..=4096).contains(&xs.len()){return Err("observation shape")}
    for x in xs{bound(*x,-1e6,1e6)?;}Ok(())
}
fn poisson_obs(xs:&[u32])->Res<()>{
    if !(1..=4096).contains(&xs.len())||xs.iter().any(|x|*x>4096){Err("observation shape/bound")}else{Ok(())}
}
#[derive(Debug,Clone)]
pub struct Gaussian{
    pub count:usize,pub estimate:f64,pub log_likelihood:f64,pub score:f64,pub fisher_information:f64,pub standard_error:f64,
}
pub fn gaussian_mean_likelihood(xs:&[f64],mu:f64,sigma:f64)->Res<Gaussian>{
    gaussian_obs(xs)?;bound(mu,-1e6,1e6)?;bound(sigma,1e-6,1e6)?;let n=xs.len();let nf=n as f64;
    let sq=ksum(xs.iter().map(|x|((x-mu)/sigma).powi(2)));
    Ok(Gaussian{count:n,estimate:ksum(xs.iter().copied())/nf,
        log_likelihood:-nf*(sigma.ln()+0.5*(2.*std::f64::consts::PI).ln())-0.5*sq,
        score:dot(xs.iter().map(|x|(*x,1.)).chain(std::iter::once((mu,-nf))),0.,sigma*sigma),fisher_information:nf/(sigma*sigma),standard_error:sigma/nf.sqrt()})
}
pub fn gaussian_mean_fit(xs:&[f64],sigma:f64)->Res<(Gaussian,[f64;2])>{
    gaussian_obs(xs)?;let mu=ksum(xs.iter().copied())/xs.len()as f64;let r=gaussian_mean_likelihood(xs,mu,sigma)?;
    let w=Z95*r.standard_error;Ok((r,[mu-w,mu+w]))
}
#[derive(Debug,Clone,PartialEq,Eq)]
pub enum PoissonStatus{Interior,ZeroBoundary,ImpossibleAtZero}
#[derive(Debug,Clone)]
pub struct Poisson{
    pub count:usize,pub total:u64,pub estimate:f64,pub log_likelihood:Option<f64>,pub score:Option<f64>,
    pub fisher_information:Option<f64>,pub standard_error:Option<f64>,pub status:PoissonStatus,
}
pub fn poisson_mean_likelihood(xs:&[u32],lam:f64)->Res<Poisson>{
    poisson_obs(xs)?;bound(lam,0.,1e6)?;if lam!=0.&&lam<1e-6{return Err("positive Poisson mean bound")}
    let n=xs.len();let total:u64=xs.iter().map(|x|*x as u64).sum();let estimate=total as f64/n as f64;
    if lam==0.{return Ok(Poisson{count:n,total,estimate,log_likelihood:if total==0{Some(0.)}else{None},
        score:None,fisher_information:None,standard_error:None,status:if total==0{PoissonStatus::ZeroBoundary}else{PoissonStatus::ImpossibleAtZero}})}
    let max=*xs.iter().max().unwrap()as usize;let mut fac=vec![0.;max+1];
    for i in 1..=max{fac[i]=fac[i-1]+(i as f64).ln();}
    Ok(Poisson{count:n,total,estimate,log_likelihood:Some(ksum(xs.iter().map(|k|*k as f64*lam.ln()-lam-fac[*k as usize]))),
       score:Some(dot([(lam,-(n as f64))],total as f64,lam)),fisher_information:Some(n as f64/lam),standard_error:Some((lam/n as f64).sqrt()),status:PoissonStatus::Interior})
}
pub fn poisson_mean_fit(xs:&[u32])->Res<Poisson>{poisson_obs(xs)?;let total:u64=xs.iter().map(|x|*x as u64).sum();poisson_mean_likelihood(xs,total as f64/xs.len()as f64)}
fn vector(v:&[f64],min:usize,max:usize,limit:f64,len:Option<usize>)->Res<()>{
    if v.len()<min||v.len()>max||len.is_some_and(|l|v.len()!=l){return Err("vector shape")}
    for x in v{bound(*x,-limit,limit)?;}Ok(())
}
#[derive(Debug,Clone)]
pub struct Softmax{
    pub probabilities:Vec<f64>,pub log_probabilities:Vec<f64>,pub prediction:usize,pub max_logit:f64,pub log_normalizer_offset:f64,
}
#[derive(Debug,Clone)]
pub struct CrossEntropy{pub softmax:Softmax,pub loss:f64,pub gradient:Vec<f64>}
pub fn stable_softmax(logits:&[f64])->Res<Softmax>{
    vector(logits,2,16,1e12,None)?;
    let m=logits.iter().copied().fold(f64::NEG_INFINITY,f64::max);
    let shifted:Vec<_>=logits.iter().map(|x|x-m).collect();let ex:Vec<_>=shifted.iter().map(|x|x.exp()).collect();
    let anchor=logits.iter().position(|x|*x==m).unwrap();let tail=ksum(ex.iter().enumerate().filter(|(i,_)|*i!=anchor).map(|(_,x)|*x));let den=1.+tail;let logd=tail.ln_1p();
    Ok(Softmax{probabilities:ex.iter().map(|x|x/den).collect(),log_probabilities:shifted.iter().map(|x|x-logd).collect(),
       prediction:logits.iter().position(|x|*x==m).unwrap(),max_logit:m,log_normalizer_offset:logd})
}
pub fn softmax_cross_entropy(logits:&[f64],label:usize)->Res<CrossEntropy>{
    let r=stable_softmax(logits)?;if label>=logits.len(){return Err("label bound")}
    let gradient=r.probabilities.iter().enumerate().map(|(i,p)|if i==label{-ksum(r.probabilities.iter().enumerate().filter(|(j,_)|*j!=label).map(|(_,v)|*v))}else{*p}).collect();
    Ok(CrossEntropy{loss:-r.log_probabilities[label],softmax:r,gradient})
}
fn parameters(w:&[Vec<f64>],b:&[f64],minclasses:usize)->Res<usize>{
    if w.len()<minclasses||w.len()>16{return Err("matrix shape")}
    let d=w[0].len();for r in w{vector(r,1,64,1000.,Some(d))?;}
    vector(b,minclasses,16,1000.,Some(w.len()))?;Ok(d)
}
fn affine(w:&[Vec<f64>],b:&[f64],x:&[f64])->Vec<f64>{
    w.iter().zip(b).map(|(r,bi)|dot(r.iter().zip(x).map(|(v,z)|(*v,*z)),*bi,1.)).collect()
}
#[derive(Clone,Copy,Debug)]
pub enum Activation{Linear,Relu}
#[derive(Debug,Clone)]
pub struct Layer{pub input:Vec<f64>,pub pre_activation:Vec<f64>,pub activation:Vec<f64>}
pub fn dense_layer(w:&[Vec<f64>],b:&[f64],x:&[f64],activation:Activation)->Res<Layer>{
    let d=parameters(w,b,1)?;vector(x,1,64,1e6,Some(d))?;
    let pre=affine(w,b,x);let act=pre.iter().map(|v|match activation{Activation::Linear=>*v,Activation::Relu=>v.max(0.)}).collect();
    Ok(Layer{input:x.to_vec(),pre_activation:pre,activation:act})
}
#[derive(Debug,Clone)]
pub struct Batch{
    pub mean_loss:f64,pub accuracy:f64,pub weight_gradient:Vec<Vec<f64>>,pub bias_gradient:Vec<f64>,
    pub safe_rate:f64,pub prediction_count:usize,pub count:usize,
}
pub fn linear_softmax_batch(w:&[Vec<f64>],b:&[f64],features:&[Vec<f64>],labels:&[usize])->Res<Batch>{
    let d=parameters(w,b,2)?;let n=features.len();let k=w.len();
    if !(1..=512).contains(&n)||labels.len()!=n||labels.iter().any(|y|*y>=k){return Err("batch shape or label")}
    for x in features{vector(x,1,64,1000.,Some(d))?;}
    let mut g=vec![vec![Vec::<f64>::new();d];k];let mut bg=vec![Vec::<f64>::new();k];let(mut losses,mut correct,mut norm)=(Vec::new(),0,0.);
    for(x,y)in features.iter().zip(labels){
        let r=softmax_cross_entropy(&affine(w,b,x),*y)?;losses.push(r.loss);correct+=usize::from(r.softmax.prediction==*y);
        norm+=1.+ksum(x.iter().map(|v|v*v));
        for i in 0..k{bg[i]=addprod(std::mem::take(&mut bg[i]),r.gradient[i],1.);for j in 0..d{g[i][j]=addprod(std::mem::take(&mut g[i][j]),r.gradient[i],x[j]);}}
    }
    let nf=n as f64;let g=g.into_iter().map(|r|r.into_iter().map(|e|scaledtotal(e,nf)).collect()).collect();let bg=bg.into_iter().map(|e|scaledtotal(e,nf)).collect();
    Ok(Batch{mean_loss:ksum(losses)/nf,accuracy:correct as f64/nf,weight_gradient:g,bias_gradient:bg,safe_rate:nf/norm,prediction_count:correct,count:n})
}
pub fn linear_softmax_step(w:&[Vec<f64>],b:&[f64],features:&[Vec<f64>],labels:&[usize],eta:f64)->Res<(Vec<Vec<f64>>,Vec<f64>,Batch)>{
    let r=linear_softmax_batch(w,b,features,labels)?;bound(eta,f64::from_bits(1),r.safe_rate)?;
    let new_w=w.iter().zip(&r.weight_gradient).map(|(row,g)|row.iter().zip(g).map(|(v,z)|bound(v-eta*z,-1000.,1000.)).collect()).collect::<Res<Vec<Vec<_>>>>()?;
    let new_b=b.iter().zip(&r.bias_gradient).map(|(v,z)|bound(v-eta*z,-1000.,1000.)).collect::<Res<Vec<_>>>()?;
    Ok((new_w,new_b,r))
}
#[cfg(test)]
mod tests{
    use super::*;
    fn vals(s:&str)->Vec<f64>{s.split(',').map(|x|x.parse().unwrap()).collect()}
    fn optvals(s:&str)->Vec<Option<f64>>{s.split(',').map(|x|if x=="-"{None}else{Some(x.parse().unwrap())}).collect()}
    fn mat(s:&str)->Vec<Vec<f64>>{s.split(':').map(vals).collect()}
    fn flat(a:&[Vec<f64>])->Vec<f64>{a.iter().flatten().copied().collect()}
    fn close(a:f64,b:f64){assert!(a.is_finite()&&(a-b).abs()<=2e-10*b.abs().max(1.),"{} vs {}",a,b);}
    fn compare(a:&[f64],b:&[f64]){assert_eq!(a.len(),b.len());for(x,y)in a.iter().zip(b){close(*x,*y)}}
    #[test]fn fixtures(){
        for l in include_str!("../tests/inference-softmax.tsv").lines(){
            let ss:Vec<_>=l.split('\t').collect();let(k,a,w)=(ss[0],ss[1],ss[2]);let args:Vec<_>=a.split(';').collect();let e:Vec<_>=w.split(';').collect();
            match k{
                "gauss"|"gaussfit"=>{
                    let x=vals(args[0]);let v=vals(args[1]);let(r,ci)=if k=="gauss"{(gaussian_mean_likelihood(&x,v[0],v[1]).unwrap(),None)}
                    else{let(r,c)=gaussian_mean_fit(&x,v[0]).unwrap();(r,Some(c))};
                    let mut q=vec![r.count as f64,r.estimate,r.log_likelihood,r.score,r.fisher_information,r.standard_error];
                    if let Some(c)=ci{q.extend(c)}let z=vals(w);assert_eq!(q.len(),z.len());
                    for(i,(a,b))in q.iter().zip(z).enumerate(){if i==3&&k=="gaussfit"{
                        let lim=8.*f64::EPSILON*x.iter().map(|x|x.abs()).fold(1.,f64::max)*x.len()as f64/(v[0]*v[0]);assert!(a.abs()<=lim.max(2e-10));
                    }else{close(*a,b)}}
                },
                "poisson"|"poissonfit"=>{
                    let x:Vec<u32>=vals(args[0]).iter().map(|x|*x as u32).collect();
                    let r=if k=="poisson"{poisson_mean_likelihood(&x,vals(args[1])[0]).unwrap()}else{poisson_mean_fit(&x).unwrap()};
                    let q=[Some(r.count as f64),Some(r.total as f64),Some(r.estimate),r.log_likelihood,r.score,r.fisher_information,r.standard_error];
                    for(a,b)in q.iter().zip(optvals(e[0])){match(a,b){(Some(a),Some(b))=>close(*a,b),(None,None)=>{},_=>panic!("nullable mismatch")}}
                    assert_eq!(r.status,match e[1]{"interior"=>PoissonStatus::Interior,"zero-boundary"=>PoissonStatus::ZeroBoundary,_=>PoissonStatus::ImpossibleAtZero});
                },
                "soft"=>{
                    let r=softmax_cross_entropy(&vals(args[0]),args[1].parse().unwrap()).unwrap();
                    compare(&r.softmax.probabilities,&vals(e[0]));compare(&r.softmax.log_probabilities,&vals(e[1]));
                    compare(&[r.softmax.prediction as f64,r.loss,r.softmax.max_logit,r.softmax.log_normalizer_offset],&vals(e[2]));compare(&r.gradient,&vals(e[3]));
                },
                "dense"=>{
                    let r=dense_layer(&mat(args[0]),&vals(args[1]),&vals(args[2]),if args[3]=="relu"{Activation::Relu}else{Activation::Linear}).unwrap();
                    compare(&r.pre_activation,&vals(e[0]));compare(&r.activation,&vals(e[1]));
                },
                "batch"=>{
                    let(w,b,x,y)=(mat(args[0]),vals(args[1]),mat(args[2]),vals(args[3]).iter().map(|x|*x as usize).collect::<Vec<_>>());
                    let(ww,bb,r)=linear_softmax_step(&w,&b,&x,&y,args[4].parse().unwrap()).unwrap();
                    compare(&[r.mean_loss,r.accuracy,r.safe_rate],&vals(e[0]));compare(&flat(&r.weight_gradient),&flat(&mat(e[1])));compare(&r.bias_gradient,&vals(e[2]));
                    compare(&flat(&ww),&flat(&mat(e[3])));compare(&bb,&vals(e[4]));
                    assert!(linear_softmax_batch(&ww,&bb,&x,&y).unwrap().mean_loss<=r.mean_loss+1e-9);
                },
                _=>panic!("unknown fixture")
            }
        }
    }
    #[test]fn invalid(){
        assert!(gaussian_mean_likelihood(&[],0.,1.).is_err());assert!(gaussian_mean_fit(&[1.],0.).is_err());
        assert!(poisson_mean_fit(&[4097]).is_err());assert!(poisson_mean_likelihood(&[1],1e-7).is_err());
        assert!(stable_softmax(&[0.,f64::INFINITY]).is_err());assert!(softmax_cross_entropy(&[0.,1.],2).is_err());
        assert!(dense_layer(&[vec![1.,2.],vec![1.]],&[0.,0.],&[1.,2.],Activation::Linear).is_err());
        assert!(linear_softmax_batch(&[vec![0.],vec![0.]],&[0.,0.],&[],&[]).is_err());
        assert!(linear_softmax_step(&[vec![0.],vec![0.]],&[0.,0.],&[vec![1.]],&[0],1.).is_err());
        assert_eq!(poisson_mean_fit(&[0,0]).unwrap().standard_error,None);
        let r=softmax_cross_entropy(&[1e12,-1e12],1).unwrap();assert_eq!(r.loss,2e12);assert_eq!(r.softmax.probabilities[1],0.);
    }
    #[test]fn synthetic_digits(){
        let(mut x,mut y,mut h,mut hy)=(Vec::new(),Vec::new(),Vec::new(),Vec::new());
        for l in include_str!("../tests/synthetic-digits.tsv").lines(){
            let s:Vec<_>=l.split('\t').collect();let label=s[1].parse::<usize>().unwrap();let v=vals(s[2]);
            if s[0]=="train"{x.push(v);y.push(label)}else{h.push(v);hy.push(label)}
        }
        assert!(h.iter().all(|z|!x.contains(z)));
        let s:Vec<_>=include_str!("../tests/synthetic-digits-reference.txt").lines().collect();let meta=vals(s[0]);
        let mut w=vec![vec![0.;35];10];let mut b=vec![0.;10];let mut prev=f64::INFINITY;let mut actual=Vec::new();
        for i in 0..meta[0]as usize{
            let(ww,bb,r)=linear_softmax_step(&w,&b,&x,&y,meta[1]).unwrap();assert!(r.mean_loss<=prev+1e-12);prev=r.mean_loss;
            if [0,59,119,179].contains(&i){actual.push(prev)}
            w=ww;b=bb;
        }
        let r=linear_softmax_batch(&w,&b,&x,&y).unwrap();let hr=linear_softmax_batch(&w,&b,&h,&hy).unwrap();actual.push(r.mean_loss);
        compare(&actual,&vals(s[1]));compare(&flat(&w),&flat(&mat(s[2])));compare(&b,&vals(s[3]));
        compare(&[r.accuracy,hr.accuracy,r.mean_loss,hr.mean_loss],&meta[2..6]);
        let predict=|x:&Vec<f64>|stable_softmax(&dense_layer(&w,&b,x,Activation::Linear).unwrap().activation).unwrap().prediction as f64;
        assert_eq!(x.iter().map(predict).collect::<Vec<_>>(),vals(s[4]));assert_eq!(h.iter().map(predict).collect::<Vec<_>>(),vals(s[5]));
    }

    #[test]fn strict_cancellation(){
        fn rel(a:f64,b:f64){assert!(a!=0.&&(a/b-1.).abs()<3e-14,"{} vs {}",a,b)}
        for x in [[1e6,1e-12,-1e6],[1e6,-1e6,1e-12],[1e-12,1e6,-1e6],[1e-12,-1e6,1e6],[-1e6,1e6,1e-12],[-1e6,1e-12,1e6]]{
            let r=gaussian_mean_likelihood(&x,0.,1e-6).unwrap();rel(r.estimate,1e-12/3.);rel(r.score,1.);
        }
        rel(gaussian_mean_likelihood(&[1e6,-1e6],1e-12,1e-6).unwrap().score,-2.);
        rel(poisson_mean_likelihood(&[1,0,0],1./3.).unwrap().score.unwrap(),1.6653345369377348e-16);
        rel(dense_layer(&[vec![1000.,1.,-1000.]],&[0.],&[1e6,1e-8,1e6],Activation::Linear).unwrap().pre_activation[0],1e-8);
        let a=dense_layer(&[vec![1.+2f64.powi(-27),1.],vec![0.,0.]],&[0.,0.],&[1.-2f64.powi(-27),-1.],Activation::Linear).unwrap();
        assert_eq!(a.pre_activation[0],-2f64.powi(-54));assert_eq!(stable_softmax(&a.activation).unwrap().prediction,1);
        rel(dense_layer(&[vec![1.,1.]],&[1.],&[1e-12,-1.],Activation::Linear).unwrap().activation[0],1e-12);
        for x in [[1000.,1e-13,-1000.],[1e-13,-1000.,1000.],[-1000.,1000.,1e-13]]{
            let r=linear_softmax_batch(&[vec![0.],vec![0.]],&[0.,0.],&x.map(|v|vec![v]),&[0,0,0]).unwrap();
            rel(r.weight_gradient[0][0],-1.6666666666666667e-14);rel(r.weight_gradient[1][0],1.6666666666666667e-14);
        }
        for(gap,reference)in [(40.,4.248354255291589e-18),(100.,3.720075976020836e-44),(700.,9.85967654375977e-305)]{
            for label in 0..2{let z=if label==0{[0.,-gap]}else{[-gap,0.]};let r=softmax_cross_entropy(&z,label).unwrap();
                rel(r.loss,reference);rel(r.gradient[label],-reference);rel(r.gradient[1-label],reference);
            }
        }
    }
}
