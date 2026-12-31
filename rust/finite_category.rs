//! Bounded finite category tables: composition[g][f] is g∘f.
type R<T>=Result<T,&'static str>;
#[derive(Debug,Clone,PartialEq,Eq)] pub struct Category{pub object_count:usize,pub arrows:Vec<(usize,usize)>,pub identities:Vec<Option<usize>>,pub composition:Vec<Vec<Option<usize>>>}
#[derive(Debug,Clone,PartialEq,Eq)] pub struct Functor{pub objects:Vec<usize>,pub arrows:Vec<usize>}
#[derive(Debug,Clone,PartialEq,Eq)] pub struct Witness{pub kind:String,pub indices:Vec<usize>}
#[derive(Debug,Clone,PartialEq,Eq)] pub struct Check{pub valid:bool,pub witness:Option<Witness>,pub is_natural_isomorphism:Option<bool>,pub component_inverses:Option<Vec<usize>>,pub composite:Option<usize>,pub mediators:Option<Vec<[usize;4]>>}
fn success()->Check{Check{valid:true,witness:None,is_natural_isomorphism:None,component_inverses:None,composite:None,mediators:None}}
fn fail(kind:&str,indices:&[usize])->Check{let mut r=success();r.valid=false;r.witness=Some(Witness{kind:kind.into(),indices:indices.to_vec()});r}
fn prefix(mut r:Check,name:&str)->Check{if let Some(w)=r.witness.as_mut(){w.kind=format!("{}.{}",name,w.kind)}r}
fn shape(c:&Category)->R<()>{
 let n=c.object_count;let m=c.arrows.len();
 if n>8||m>32||c.identities.len()!=n||c.composition.len()!=m||c.composition.iter().any(|r|r.len()!=m)||c.arrows.iter().any(|&(a,b)|a>=n||b>=n){return Err("category shape")}
 if c.identities.iter().chain(c.composition.iter().flat_map(|r|r.iter())).any(|x|x.map_or(false,|i|i>=m)){return Err("arrow index")}
 Ok(())
}
fn src(c:&Category,f:usize)->usize{c.arrows[f].0}
fn tgt(c:&Category,f:usize)->usize{c.arrows[f].1}
fn comp(c:&Category,g:usize,f:usize)->usize{c.composition[g][f].unwrap()}
fn composable(c:&Category,g:usize,f:usize)->bool{tgt(c,f)==src(c,g)}
fn id(c:&Category,o:usize)->usize{c.identities[o].unwrap()}
fn valid_category(c:&Category)->Check{
 let m=c.arrows.len();
 for (o,f) in c.identities.iter().enumerate(){match *f{None=>return fail("identityMissing",&[o]),Some(f) if src(c,f)!=o||tgt(c,f)!=o=>return fail("identityEndpoint",&[o,f]),_=>()}}
 for g in 0..m{for f in 0..m{let h=c.composition[g][f];let can=composable(c,g,f);
 match (can,h){(true,None)=>return fail("compositionMissing",&[g,f]),(false,Some(h))=>return fail("compositionUnexpected",&[g,f,h]),(true,Some(h)) if src(c,h)!=src(c,f)||tgt(c,h)!=tgt(c,g)=>return fail("compositionEndpoint",&[g,f,h]),_=>()}
 }}
 for f in 0..m{let left=comp(c,id(c,tgt(c,f)),f);let right=comp(c,f,id(c,src(c,f)));if left!=f{return fail("leftIdentity",&[f,left])}if right!=f{return fail("rightIdentity",&[f,right])}}
 for h in 0..m{for g in 0..m{if !composable(c,h,g){continue}for f in 0..m{if !composable(c,g,f){continue}
 let left=comp(c,h,comp(c,g,f));let right=comp(c,comp(c,h,g),f);if left!=right{return fail("associativity",&[h,g,f,left,right])}
 }}}
 success()
}
pub fn check_finite_category(c:&Category)->R<Check>{shape(c)?;Ok(valid_category(c))}
fn map_shape(c:&Category,d:&Category,f:&Functor)->R<()>{
 if f.objects.len()!=c.object_count||f.arrows.len()!=c.arrows.len()||f.objects.iter().any(|&o|o>=d.object_count)||f.arrows.iter().any(|&a|a>=d.arrows.len()){Err("functor shape")}else{Ok(())}
}
fn valid_functor(c:&Category,d:&Category,f:&Functor)->Check{
 let o=&f.objects;let a=&f.arrows;let m=c.arrows.len();
 for i in 0..m{if src(d,a[i])!=o[src(c,i)]||tgt(d,a[i])!=o[tgt(c,i)]{return fail("functorEndpoint",&[i,a[i]])}}
 for x in 0..c.object_count{let actual=a[id(c,x)];let expected=id(d,o[x]);if actual!=expected{return fail("functorIdentity",&[x,actual,expected])}}
 for g in 0..m{for f in 0..m{if composable(c,g,f){let actual=a[comp(c,g,f)];let expected=comp(d,a[g],a[f]);if actual!=expected{return fail("functorComposition",&[g,f,actual,expected])}}}}
 success()
}
fn pair(c:&Category,d:&Category)->R<Check>{
 shape(c)?;shape(d)?;let s=valid_category(c);if !s.valid{return Ok(prefix(s,"source"))}let t=valid_category(d);if !t.valid{return Ok(prefix(t,"target"))}Ok(success())
}
pub fn check_finite_functor(c:&Category,d:&Category,f:&Functor)->R<Check>{
 let r=pair(c,d)?;if !r.valid{return Ok(r)}map_shape(c,d,f)?;Ok(valid_functor(c,d,f))
}
pub fn check_finite_naturality(c:&Category,d:&Category,f:&Functor,g:&Functor,alpha:&[usize])->R<Check>{
 let r=pair(c,d)?;if !r.valid{return Ok(r)}map_shape(c,d,f)?;map_shape(c,d,g)?;
 let fr=valid_functor(c,d,f);let gr=valid_functor(c,d,g);if !fr.valid{return Ok(prefix(fr,"leftFunctor"))}if !gr.valid{return Ok(prefix(gr,"rightFunctor"))}
 if alpha.len()!=c.object_count||alpha.iter().any(|&a|a>=d.arrows.len()){return Err("component shape")}
 for (o,&a) in alpha.iter().enumerate(){if src(d,a)!=f.objects[o]||tgt(d,a)!=g.objects[o]{return Ok(fail("componentEndpoint",&[o,a]))}}
 for i in 0..c.arrows.len(){let left=comp(d,g.arrows[i],alpha[src(c,i)]);let right=comp(d,alpha[tgt(c,i)],f.arrows[i]);if left!=right{return Ok(fail("naturality",&[i,left,right]))}}
 let inv:Option<Vec<_>>=alpha.iter().map(|&a|(0..d.arrows.len()).find(|&b|src(d,b)==tgt(d,a)&&tgt(d,b)==src(d,a)&&comp(d,b,a)==id(d,src(d,a))&&comp(d,a,b)==id(d,tgt(d,a)))).collect();
 let mut r=success();r.is_natural_isomorphism=Some(inv.is_some());r.component_inverses=inv;Ok(r)
}
pub fn check_parallel_paths(c:&Category,start:usize,left:&[usize],right:&[usize])->R<Check>{
 shape(c)?;let r=valid_category(c);if !r.valid{return Ok(prefix(r,"category"))}
 if start>=c.object_count||left.len()>64||right.len()>64||left.iter().chain(right.iter()).any(|&i|i>=c.arrows.len()){return Err("path shape")}
 let mut composites=Vec::new();
 for (i,p) in [left,right].iter().enumerate(){let(mut at,mut h)=(start,id(c,start));for (k,&f) in p.iter().enumerate(){if src(c,f)!=at{return Ok(fail("pathNotComposable",&[i,k,f,at]))}h=comp(c,f,h);at=tgt(c,f);}composites.push(h);}
 let(l,q)=(composites[0],composites[1]);if tgt(c,l)!=tgt(c,q){return Ok(fail("pathsNotParallel",&[l,q,tgt(c,l),tgt(c,q)]))}if l!=q{return Ok(fail("pathsNotEqual",&[l,q]))}let mut r=success();r.composite=Some(l);Ok(r)
}
pub fn check_finite_product_cone(c:&Category,a:usize,b:usize,p:usize,pa:usize,pb:usize)->R<Check>{
 shape(c)?;let r=valid_category(c);if !r.valid{return Ok(prefix(r,"category"))}
 let m=c.arrows.len();if a>=c.object_count||b>=c.object_count||p>=c.object_count||pa>=m||pb>=m{return Err("cone shape")}
 if src(c,pa)!=p||tgt(c,pa)!=a{return Ok(fail("projectionEndpoint",&[0,pa]))}if src(c,pb)!=p||tgt(c,pb)!=b{return Ok(fail("projectionEndpoint",&[1,pb]))}
 let mut mediators=Vec::new();
 for f in 0..m{if tgt(c,f)!=a{continue}for g in 0..m{if tgt(c,g)!=b||src(c,f)!=src(c,g){continue}
 let x=src(c,f);let candidates:Vec<_>=(0..m).filter(|&h|src(c,h)==x&&tgt(c,h)==p&&comp(c,pa,h)==f&&comp(c,pb,h)==g).collect();
 if candidates.len()!=1{let mut w=vec![x,f,g,candidates.len()];w.extend(candidates);return Ok(fail("productUniqueMediator",&w))}
 mediators.push([x,f,g,candidates[0]]);
 }}
 let mut r=success();r.mediators=Some(mediators);Ok(r)
}
#[cfg(test)]mod tests{
use super::*;
fn list(s:&str)->Vec<Option<usize>>{if s=="E"{vec![]}else{s.split(',').map(|x|if x=="-"{None}else{Some(x.parse().unwrap())}).collect()}}
fn ints(s:&str)->Vec<usize>{list(s).into_iter().map(|x|x.unwrap()).collect()}
fn rows(s:&str)->Vec<Vec<Option<usize>>>{if s=="E"{vec![]}else{s.split(';').map(list).collect()}}
fn cat(s:&str)->Category{let a:Vec<_>=s.split('~').collect();Category{object_count:a[0].parse().unwrap(),arrows:rows(a[1]).into_iter().map(|p|(p[0].unwrap(),p[1].unwrap())).collect(),identities:list(a[2]),composition:rows(a[3])}}
fn fm(s:&str)->Functor{let a:Vec<_>=s.split('~').collect();Functor{objects:ints(a[0]),arrows:ints(a[1])}}
fn csv(a:&[usize])->String{if a.is_empty(){"E".into()}else{a.iter().map(|x|x.to_string()).collect::<Vec<_>>().join(",")}}
fn sig(r:&Check)->String{if !r.valid{let w=r.witness.as_ref().unwrap();return format!("bad:{}:{}",w.kind,csv(&w.indices))}
 assert!(r.witness.is_none());
 if let Some(iso)=r.is_natural_isomorphism{return format!("ok:{}:{}",if iso{1}else{0},r.component_inverses.as_ref().map_or("-".into(),|a|csv(a)))}
 if let Some(c)=r.composite{return format!("ok:{}",c)}
 if let Some(ref m)=r.mediators{return format!("ok:{}",if m.is_empty(){"E".into()}else{m.iter().map(|x|csv(x)).collect::<Vec<_>>().join(";")})}
 "ok".into()
}
#[test]fn fixtures(){for line in include_str!("../tests/fixtures/finite-category.txt").lines(){let a:Vec<_>=line.split('|').collect();let c=cat(a[1]);let r=match a[0]{
 "C"=>check_finite_category(&c),
 "F"=>check_finite_functor(&c,&cat(a[2]),&fm(a[3])),
 "N"=>check_finite_naturality(&c,&cat(a[2]),&fm(a[3]),&fm(a[4]),&ints(a[5])),
 "P"=>check_parallel_paths(&c,a[2].parse().unwrap(),&ints(a[3]),&ints(a[4])),
 "U"=>{let x=ints(a[2]);check_finite_product_cone(&c,x[0],x[1],x[2],x[3],x[4])},
 _=>panic!("fixture")
 }.unwrap();assert_eq!(sig(&r),*a.last().unwrap());}}
#[test]fn guards(){
 let c=cat("2~0,0;1,1;0,1~0,1~0,-,-;-,1,2;2,-,-");let e=cat("0~E~E~E");let f=fm("E~E");
 assert_eq!(sig(&check_finite_category(&e).unwrap()),"ok");assert_eq!(sig(&check_finite_naturality(&e,&e,&f,&f,&[]).unwrap()),"ok:1:E");
 assert_eq!(sig(&check_parallel_paths(&c,0,&[],&[0]).unwrap()),"ok:0");
 let maximum=Category{object_count:1,arrows:vec![(0,0);32],identities:vec![Some(0)],composition:(0..32).map(|g|(0..32).map(|f|Some((g+f)%32)).collect()).collect()};
 assert!(check_finite_category(&maximum).unwrap().valid);
 let mut bad=c.clone();bad.object_count=9;assert!(check_finite_category(&bad).is_err());bad=c.clone();bad.identities[1]=Some(3);assert!(check_finite_category(&bad).is_err());bad=c.clone();bad.composition[0].pop();assert!(check_finite_category(&bad).is_err());
 assert!(check_finite_functor(&c,&c,&fm("0,2~0,1,2")).is_err());assert!(check_parallel_paths(&c,0,&vec![0;65],&[]).is_err());assert!(check_finite_product_cone(&c,0,1,0,0,3).is_err());
}
}
