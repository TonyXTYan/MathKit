//! Fixed typed constructive propositional natural deduction. No user code interpretation.
#[derive(Clone,Debug,PartialEq,Eq)]pub enum Formula{False,Atom(u8),And(Box<Formula>,Box<Formula>),Or(Box<Formula>,Box<Formula>),Imp(Box<Formula>,Box<Formula>)}
#[derive(Clone,Debug,PartialEq,Eq)]pub enum Proof{Assume(usize),ImpI(Formula,Box<Proof>),ImpE(Box<Proof>,Box<Proof>),AndI(Box<Proof>,Box<Proof>),AndL(Box<Proof>),AndR(Box<Proof>),OrL(Box<Proof>,Formula),OrR(Formula,Box<Proof>),OrE(Box<Proof>,Box<Proof>,Box<Proof>),FalseE(Formula,Box<Proof>)}
type R<T>=Result<T,&'static str>;
#[derive(Default)]struct Budget{formulas:usize,proofs:usize}
fn check_formula(f:&Formula,s:&mut Budget,depth:usize)->R<()>{
 s.formulas+=1;if depth>32||s.formulas>512{return Err("formula budget")}
 match f{Formula::Atom(i)if *i>7=>Err("atom index"),Formula::And(a,b)|Formula::Or(a,b)|Formula::Imp(a,b)=>{check_formula(a,s,depth+1)?;check_formula(b,s,depth+1)},_=>Ok(())}
}
fn check_proof(p:&Proof,s:&mut Budget,depth:usize)->R<()>{
 s.proofs+=1;if depth>32||s.proofs>128{return Err("proof budget")}
 match p{
 Proof::Assume(i)=>if *i<=47{Ok(())}else{Err("assumption index")},
 Proof::ImpI(f,p)|Proof::OrR(f,p)|Proof::FalseE(f,p)=>{check_formula(f,s,0)?;check_proof(p,s,depth+1)},
 Proof::ImpE(a,b)|Proof::AndI(a,b)=>{check_proof(a,s,depth+1)?;check_proof(b,s,depth+1)},
 Proof::AndL(p)|Proof::AndR(p)=>check_proof(p,s,depth+1),
 Proof::OrL(p,f)=>{check_proof(p,s,depth+1)?;check_formula(f,s,0)},
 Proof::OrE(a,b,c)=>{check_proof(a,s,depth+1)?;check_proof(b,s,depth+1)?;check_proof(c,s,depth+1)}
 }
}
fn formula_size(f:&Formula,depth:usize)->R<usize>{
 if depth>32{return Err("derived formula depth")}
 let n=match f{Formula::And(a,b)|Formula::Or(a,b)|Formula::Imp(a,b)=>1+formula_size(a,depth+1)?+formula_size(b,depth+1)?,_=>1};
 if n>256{Err("derived formula budget")}else{Ok(n)}
}
fn render(f:&Formula)->String{match f{Formula::False=>"False".into(),Formula::Atom(i)=>format!("P{}",i),Formula::And(a,b)=>format!("({} ∧ {})",render(a),render(b)),Formula::Or(a,b)=>format!("({} ∨ {})",render(a),render(b)),Formula::Imp(a,b)=>format!("({} → {})",render(a),render(b))}}
fn english(f:&Formula)->String{match f{Formula::False=>"False".into(),Formula::Atom(i)=>format!("P{}",i),Formula::And(a,b)=>format!("({} and {})",english(a),english(b)),Formula::Or(a,b)=>format!("({} or {})",english(a),english(b)),Formula::Imp(a,b)=>format!("(if {} then {})",english(a),english(b))}}
#[derive(Debug,Clone,PartialEq,Eq)]pub struct Witness{pub kind:&'static str,pub path:Vec<usize>,pub expected:Option<Formula>,pub actual:Option<Formula>}
#[derive(Debug,Clone,PartialEq,Eq)]pub struct Step{pub path:Vec<usize>,pub rule:&'static str,pub context_depth:usize,pub formula:Formula,pub notation:String}
#[derive(Debug,PartialEq,Eq)]pub struct Checked{pub valid:bool,pub witness:Option<Witness>,pub steps:Vec<Step>,pub lean:Option<String>,pub notation:String,pub english:String}
enum Fault{Rule(Witness),Resource(&'static str)}
fn reject<T>(kind:&'static str,path:&[usize],expected:Option<Formula>,actual:Option<Formula>)->Result<T,Fault>{Err(Fault::Rule(Witness{kind,path:path.to_vec(),expected,actual}))}
fn typed(t:String,f:&Formula)->String{format!("({} : {})",t,render(f))}
fn extend(path:&[usize],i:usize)->Vec<usize>{let mut p=path.to_vec();p.push(i);p}
fn child(p:&Proof,ctx:&[Formula],names:&[String],path:&[usize],i:usize,steps:&mut Vec<Step>)->Result<(Formula,String),Fault>{infer(p,ctx,names,&extend(path,i),steps)}
fn binder(ctx:&[Formula],h:&Formula)->String{format!("(h{} : {})",ctx.len(),render(h))}
fn branch(p:&Proof,h:&Formula,ctx:&[Formula],names:&[String],path:&[usize],i:usize,steps:&mut Vec<Step>)->Result<(Formula,String),Fault>{
 let mut c=vec![h.clone()];c.extend_from_slice(ctx);let mut n=vec![format!("h{}",ctx.len())];n.extend_from_slice(names);infer(p,&c,&n,&extend(path,i),steps)
}
fn infer(p:&Proof,ctx:&[Formula],names:&[String],path:&[usize],steps:&mut Vec<Step>)->Result<(Formula,String),Fault>{
 let (tag,f,t)=match p{
 Proof::Assume(i)=>{if *i>=ctx.len(){return reject("assumptionOutOfScope",path,None,None)}("assume",ctx[*i].clone(),names[*i].clone())},
 Proof::ImpI(h,p)=>{let(b,bt)=branch(p,h,ctx,names,path,2,steps)?;("impI",Formula::Imp(Box::new(h.clone()),Box::new(b)),format!("(fun {} => {})",binder(ctx,h),bt))},
 Proof::ImpE(p,q)=>{let(a,at)=child(p,ctx,names,path,1,steps)?;let(b,bt)=child(q,ctx,names,path,2,steps)?;
 match a{Formula::Imp(x,y)=>{if *x!=b{return reject("argumentMismatch",path,Some(*x),Some(b))}("impE",*y,format!("({} {})",at,bt))},_=>return reject("expectedImplication",path,None,Some(a))}},
 Proof::AndI(p,q)=>{let(l,lt)=child(p,ctx,names,path,1,steps)?;let(r,rt)=child(q,ctx,names,path,2,steps)?;("andI",Formula::And(Box::new(l),Box::new(r)),format!("(And.intro {} {})",lt,rt))},
 Proof::AndL(p)=>{let(a,at)=child(p,ctx,names,path,1,steps)?;match a{Formula::And(x,_)=>("andL",*x,format!("(And.left {})",at)),_=>return reject("expectedConjunction",path,None,Some(a))}},
 Proof::AndR(p)=>{let(a,at)=child(p,ctx,names,path,1,steps)?;match a{Formula::And(_,y)=>("andR",*y,format!("(And.right {})",at)),_=>return reject("expectedConjunction",path,None,Some(a))}},
 Proof::OrL(p,b)=>{let(a,at)=child(p,ctx,names,path,1,steps)?;("orL",Formula::Or(Box::new(a),Box::new(b.clone())),format!("(Or.inl {})",at))},
 Proof::OrR(a,p)=>{let(b,bt)=child(p,ctx,names,path,2,steps)?;("orR",Formula::Or(Box::new(a.clone()),Box::new(b)),format!("(Or.inr {})",bt))},
 Proof::OrE(p,l,r)=>{let(d,dt)=child(p,ctx,names,path,1,steps)?;
 match d{Formula::Or(a,b)=>{let(lf,lt)=branch(l,&a,ctx,names,path,2,steps)?;let(rf,rt)=branch(r,&b,ctx,names,path,3,steps)?;if lf!=rf{return reject("branchMismatch",path,Some(lf),Some(rf))}
 ("orE",lf,format!("(Or.elim {} (fun {} => {}) (fun {} => {}))",dt,binder(ctx,&a),lt,binder(ctx,&b),rt))},_=>return reject("expectedDisjunction",path,None,Some(d))}},
 Proof::FalseE(f,p)=>{let(a,at)=child(p,ctx,names,path,2,steps)?;if a!=Formula::False{return reject("expectedFalse",path,Some(Formula::False),Some(a))}("falseE",f.clone(),format!("(False.elim {})",at))}
 };
 formula_size(&f,0).map_err(Fault::Resource)?;let t=typed(t,&f);if t.chars().count()>65536{return Err(Fault::Resource("generated term budget"))}
 steps.push(Step{path:path.to_vec(),rule:tag,context_depth:ctx.len(),formula:f.clone(),notation:render(&f)});Ok((f,t))
}
fn inputs(ctx:&[Formula],goal:&Formula,s:&mut Budget)->R<()>{if ctx.len()>16{return Err("context shape")}for f in ctx.iter().chain(std::iter::once(goal)){check_formula(f,s,0)?;formula_size(f,0)?;}Ok(())}
pub fn check_propositional_proof(ctx:&[Formula],goal:&Formula,p:&Proof)->R<Checked>{
 let mut s=Budget::default();inputs(ctx,goal,&mut s)?;check_proof(p,&mut s,0)?;let mut steps=Vec::new();let names:Vec<_>=(0..ctx.len()).map(|i|format!("h{}",i)).collect();
 let notation=render(goal);let eng=english(goal);let invalid=|w|Checked{valid:false,witness:Some(w),steps:vec![],lean:None,notation:notation.clone(),english:eng.clone()};
 match infer(p,ctx,&names,&[],&mut steps){
 Err(Fault::Resource(e))=>Err(e),Err(Fault::Rule(w))=>Ok(invalid(w)),
 Ok((f,t))=>{if f!=*goal{return Ok(invalid(Witness{kind:"goalMismatch",path:vec![],expected:Some(goal.clone()),actual:Some(f)}))}
 let hyps=ctx.iter().zip(names.iter()).map(|(f,n)|format!(" ({} : {})",n,render(f))).collect::<Vec<_>>().join("");
 let lean=format!("theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop){} : {} := {}",hyps,notation,t);
 if lean.chars().count()>65536{return Err("generated theorem budget")}Ok(Checked{valid:true,witness:None,steps,lean:Some(lean),notation,english:eng})}
 }
}
fn evaluate(f:&Formula,bits:&[bool;8])->bool{match f{Formula::False=>false,Formula::Atom(i)=>bits[*i as usize],Formula::And(a,b)=>evaluate(a,bits)&&evaluate(b,bits),Formula::Or(a,b)=>evaluate(a,bits)||evaluate(b,bits),Formula::Imp(a,b)=>!evaluate(a,bits)||evaluate(b,bits)}}
#[derive(Debug,PartialEq,Eq)]pub struct Counterexample{pub classically_valid:bool,pub counterexample:Option<[bool;8]>,pub tested_assignments:usize}
pub fn propositional_counterexample(ctx:&[Formula],goal:&Formula)->R<Counterexample>{
 inputs(ctx,goal,&mut Budget::default())?;
 for mask in 0..256{let mut bits=[false;8];for i in 0..8{bits[i]=mask&(1<<i)!=0}if ctx.iter().all(|f|evaluate(f,&bits))&&!evaluate(goal,&bits){return Ok(Counterexample{classically_valid:false,counterexample:Some(bits),tested_assignments:mask+1})}}
 Ok(Counterexample{classically_valid:true,counterexample:None,tested_assignments:256})
}
#[cfg(test)]mod tests{
 use super::*;
 fn f(it:&mut std::str::Split<'_,char>)->Formula{let t=it.next().unwrap();match t{"F"=>Formula::False,"C"=>Formula::And(Box::new(f(it)),Box::new(f(it))),"D"=>Formula::Or(Box::new(f(it)),Box::new(f(it))),"I"=>Formula::Imp(Box::new(f(it)),Box::new(f(it))),_=>Formula::Atom(t[1..].parse().unwrap())}}
 fn p(it:&mut std::str::Split<'_,char>)->Proof{let t=it.next().unwrap();match t{"II"=>Proof::ImpI(f(it),Box::new(p(it))),"IE"=>Proof::ImpE(Box::new(p(it)),Box::new(p(it))),"AI"=>Proof::AndI(Box::new(p(it)),Box::new(p(it))),"AL"=>Proof::AndL(Box::new(p(it))),"AR"=>Proof::AndR(Box::new(p(it))),"OL"=>Proof::OrL(Box::new(p(it)),f(it)),"OR"=>Proof::OrR(f(it),Box::new(p(it))),"OE"=>Proof::OrE(Box::new(p(it)),Box::new(p(it)),Box::new(p(it))),"FE"=>Proof::FalseE(f(it),Box::new(p(it))),_=>Proof::Assume(t[1..].parse().unwrap())}}
 fn pf(s:&str)->Formula{let mut it=s.split(',');let r=f(&mut it);assert!(it.next().is_none());r}
 fn pp(s:&str)->Proof{let mut it=s.split(',');let r=p(&mut it);assert!(it.next().is_none());r}
 fn ctx(s:&str)->Vec<Formula>{if s=="E"{vec![]}else{s.split(';').map(pf).collect()}}
 fn fc(f:&Formula)->String{match f{Formula::False=>"F".into(),Formula::Atom(i)=>format!("A{}",i),Formula::And(a,b)=>format!("C,{},{}",fc(a),fc(b)),Formula::Or(a,b)=>format!("D,{},{}",fc(a),fc(b)),Formula::Imp(a,b)=>format!("I,{},{}",fc(a),fc(b))}}
 fn path(p:&[usize])->String{if p.is_empty(){"E".into()}else{p.iter().map(|x|x.to_string()).collect::<Vec<_>>().join(".")}}
 fn sig(r:&Checked)->String{if r.valid{return "ok".into()}let w=r.witness.as_ref().unwrap();format!("bad:{}:{}:{}:{}",w.kind,path(&w.path),w.expected.as_ref().map_or("-".into(),fc),w.actual.as_ref().map_or("-".into(),fc))}
 fn stepstr(r:&Checked)->String{if r.steps.is_empty(){"E".into()}else{r.steps.iter().map(|s|format!("{}/{}/{}/{}",path(&s.path),s.rule,s.context_depth,fc(&s.formula))).collect::<Vec<_>>().join(";")}}
 #[test]fn refs(){for line in include_str!("../tests/fixtures/propositional-proof.txt").lines(){let a:Vec<_>=line.split('|').collect();let h=ctx(a[1]);let g=pf(a[2]);
 if a[0]=="P"{let r=check_propositional_proof(&h,&g,&pp(a[3])).unwrap();assert_eq!(sig(&r),a[4]);assert_eq!(stepstr(&r),a[5]);assert_eq!(r.lean.as_ref().map_or("-",|s|s.as_str()),a[6]);}
 else{let r=propositional_counterexample(&h,&g).unwrap();let mask=r.counterexample.map_or("-".into(),|bits|bits.iter().enumerate().map(|(i,&b)|if b{1usize<<i}else{0}).sum::<usize>().to_string());assert_eq!(mask,a[3]);assert_eq!(r.tested_assignments,a[4].parse().unwrap());assert_eq!(r.classically_valid,mask=="-");}}}
 #[test]fn guards(){
 let p=Formula::Atom(0);assert!(check_propositional_proof(&[],&Formula::Atom(8),&Proof::Assume(0)).is_err());assert!(check_propositional_proof(&[],&p,&Proof::Assume(48)).is_err());assert!(check_propositional_proof(&vec![p.clone();17],&p,&Proof::Assume(0)).is_err());
 let mut f=p.clone();for _ in 0..34{f=Formula::Imp(Box::new(p.clone()),Box::new(f));}assert!(propositional_counterexample(&[],&f).is_err());
 let excluded=Formula::Or(Box::new(p.clone()),Box::new(Formula::Imp(Box::new(p.clone()),Box::new(Formula::False))));assert!(propositional_counterexample(&[],&excluded).unwrap().classically_valid);assert!(!check_propositional_proof(&[],&excluded,&Proof::Assume(0)).unwrap().valid);
 }
}
