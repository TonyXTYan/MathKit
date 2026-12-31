//! Bounded exact finite integer model checker. Source is parsed, never executed.
#[derive(Clone,Debug,PartialEq,Eq)]
pub enum Term { Int(i32), Var(String) }
#[derive(Clone,Debug,PartialEq,Eq)]
pub enum Cmp { Eq, Lt, Le }
#[derive(Clone,Debug,PartialEq,Eq)]
pub enum Op { And, Or, Implies }
#[derive(Clone,Debug,PartialEq,Eq)]
pub enum Formula {
    Atom(Cmp,Term,Term), Not(Box<Formula>), Binary(Op,Box<Formula>,Box<Formula>),
    Quantifier(bool,String,Vec<i32>,Box<Formula>),
}
#[derive(Clone,Debug,PartialEq,Eq)]
pub enum Certificate {
    Atom(bool,i32,i32), Connective(bool,Vec<Certificate>),
    Quantifier(bool,String,Vec<(i32,Certificate)>),
}
impl Certificate {
    pub fn truth(&self)->bool { match self { Self::Atom(t,..)|Self::Connective(t,..)|Self::Quantifier(t,..)=>*t } }
}
type Res<T> = Result<T,&'static str>;
fn is_var(s:&str)->bool { matches!(s,"x"|"y"|"z"|"w") }
fn integer(s:&str)->Res<i32>{
    let d=s.strip_prefix('-').unwrap_or(s);
    if d.is_empty()||d.len()>6||!d.bytes().all(|b|b.is_ascii_digit())||
        (d.starts_with('0')&&(d.len()>1||s.starts_with('-'))) {return Err("canonical bounded integer")}
    s.parse().map_err(|_|"invalid integer")
}
struct Parser { ts:Vec<String>, i:usize }
impl Parser {
    fn peek(&self)->&str { self.ts.get(self.i).map(String::as_str).unwrap_or("") }
    fn take(&mut self)->Res<String>{let t=self.ts.get(self.i).cloned().ok_or("unexpected end")?;self.i+=1;Ok(t)}
    fn expect(&mut self,t:&str)->Res<()> {if self.take()?==t {Ok(())}else{Err("unexpected token")}}
    fn term(&mut self,scope:&[String])->Res<Term>{
        let t=self.take()?;if is_var(&t){
            if !scope.contains(&t){return Err("unbound variable")}
            Ok(Term::Var(t))
        }else{Ok(Term::Int(integer(&t)?))}
    }
    fn formula(&mut self,scope:&[String],depth:usize)->Res<Formula>{
        if depth>12{return Err("nesting bound")}
        match self.peek(){
            "for"|"there"=>{
                let all=self.take()?=="for";self.expect(if all{"every"}else{"exists"})?;
                let v=self.take()?;if !is_var(&v)||scope.contains(&v){return Err("fresh variable required")}
                self.expect("in")?;self.expect("{")?;let mut d=Vec::new();
                if self.peek()!="}"{loop{
                    let n=integer(&self.take()?)?;if d.len()>=8||d.contains(&n){return Err("domain bound or duplicate")}
                    d.push(n);if self.peek()!=","{break}self.take()?;
                }}
                self.expect("}")?;self.expect(":")?;let mut inner=scope.to_vec();inner.push(v.clone());
                Ok(Formula::Quantifier(all,v,d,Box::new(self.formula(&inner,depth+1)?)))
            },
            "not"=>{self.take()?;self.expect("(")?;let a=self.formula(scope,depth+1)?;self.expect(")")?;Ok(Formula::Not(Box::new(a)))},
            "("=>{self.take()?;let a=self.formula(scope,depth+1)?;
                let op=match self.take()?.as_str(){"and"=>Op::And,"or"=>Op::Or,"implies"=>Op::Implies,_=>return Err("expected connective")};
                let b=self.formula(scope,depth+1)?;self.expect(")")?;Ok(Formula::Binary(op,Box::new(a),Box::new(b)))},
            _=>{let a=self.term(scope)?;let op=if self.peek()=="equals"{self.take()?;Cmp::Eq}
                else{self.expect("is")?;if self.peek()=="less"{self.take()?;self.expect("than")?;Cmp::Lt}
                else{self.expect("at")?;self.expect("most")?;Cmp::Le}};
                Ok(Formula::Atom(op,a,self.term(scope)?))}
        }
    }
}
fn cost(a:&Formula)->usize{
    match a {Formula::Atom(..)=>1,Formula::Not(a)=>1+cost(a),Formula::Binary(_,a,b)=>1+cost(a)+cost(b),Formula::Quantifier(_,_,d,a)=>1+d.len()*cost(a)}
}
pub fn parse(source:&str)->Res<Formula>{
    if source.len()>2048||source.bytes().any(|b|!matches!(b,9|10|13|32..=126)){return Err("bounded ASCII")}
    let mut s=String::new();for c in source.chars(){if "(){}:, ".contains(c)&&c!=' '{s.push(' ');s.push(c);s.push(' ')}else{s.push(c)}}
    let ts:Vec<String>=s.split_ascii_whitespace().map(str::to_owned).collect();if ts.len()>256{return Err("token bound")}
    let mut p=Parser{ts,i:0};let a=p.formula(&[],0)?;
    if p.i!=p.ts.len(){return Err("trailing text")}
    if cost(&a)>8192{return Err("node bound")}Ok(a)
}
#[derive(Clone,Copy)]
enum Mode { English, Notation, Lean }
fn render_term(t:&Term,m:Mode)->String{
    match t {Term::Int(n)=>if matches!(m,Mode::Lean){format!("({n} : Int)")}else{n.to_string()},
    Term::Var(v)=>if matches!(m,Mode::Lean){format!("v_{v}")}else{v.clone()}}
}
fn render(a:&Formula,m:Mode)->String{
    match a {
        Formula::Atom(c,x,y)=>{
            let s=if matches!(m,Mode::English){match c{Cmp::Eq=>"equals",Cmp::Lt=>"is less than",Cmp::Le=>"is at most"}}
                else{match c{Cmp::Eq=>"=",Cmp::Lt=>"<",Cmp::Le=>"≤"}};
            let r=format!("{} {s} {}",render_term(x,m),render_term(y,m));
            if matches!(m,Mode::Lean){format!("(decide ({r}))")}else{r}
        },
        Formula::Not(a)=>format!("{}{})",match m{Mode::English=>"not (",Mode::Notation=>"¬(",Mode::Lean=>"(!"},render(a,m)),
        Formula::Binary(op,a,b)=>{
            let (x,y)=(render(a,m),render(b,m));
            if matches!(m,Mode::Lean)&&matches!(op,Op::Implies){return format!("((!{x}) || {y})")}
            let s=match (m,op){
                (Mode::English,Op::And)=>"and",(Mode::English,Op::Or)=>"or",(Mode::English,Op::Implies)=>"implies",
                (Mode::Notation,Op::And)=>"∧",(Mode::Notation,Op::Or)=>"∨",(Mode::Notation,Op::Implies)=>"→",
                (Mode::Lean,Op::And)=>"&&",(Mode::Lean,_)=>"||"};
            let scoped=|p:&Formula,t:String|if matches!(m,Mode::Notation)&&matches!(p,Formula::Quantifier(..)){format!("({t})")}else{t};
            format!("({} {s} {})",scoped(a,x),scoped(b,y))
        },
        Formula::Quantifier(all,v,d,b)=>{
            let vals=d.iter().map(i32::to_string).collect::<Vec<_>>().join(", ");
            let body=render(b,m);
            match m{
                Mode::English=>format!("{} {v} in {{{vals}}}: {body}",if *all{"for every"}else{"there exists"}),
                Mode::Notation=>format!("{} {v} ∈ {{{vals}}}, ({body})",if *all{"∀"}else{"∃"}),
                Mode::Lean=>format!("(([{}] : List Int).{} (fun v_{v} => {body}))",d.iter().map(|n|format!("({n} : Int)")).collect::<Vec<_>>().join(", "),if *all{"all"}else{"any"})
            }
        },
    }
}
fn evaluate(a:&Formula,env:&mut Vec<(String,i32)>)->Certificate{
    match a{
        Formula::Atom(c,x,y)=>{
            let val=|t:&Term|match t{Term::Int(n)=>*n,Term::Var(v)=>env.iter().rev().find(|(w,_)|w==v).unwrap().1};
            let (x,y)=(val(x),val(y));Certificate::Atom(match c{Cmp::Eq=>x==y,Cmp::Lt=>x<y,Cmp::Le=>x<=y},x,y)
        },
        Formula::Not(a)=>{let q=evaluate(a,env);Certificate::Connective(!q.truth(),vec![q])},
        Formula::Binary(op,a,b)=>{
            let (x,y)=(evaluate(a,env),evaluate(b,env));let t=match op{Op::And=>x.truth()&&y.truth(),Op::Or=>x.truth()||y.truth(),Op::Implies=>!x.truth()||y.truth()};
            Certificate::Connective(t,vec![x,y])
        },
        Formula::Quantifier(all,v,d,b)=>{
            let cs:Vec<_>=d.iter().map(|n|{env.push((v.clone(),*n));let p=evaluate(b,env);env.pop();(*n,p)}).collect();
            let t=if *all{cs.iter().all(|(_,p)|p.truth())}else{cs.iter().any(|(_,p)|p.truth())};
            Certificate::Quantifier(t,v.clone(),cs)
        },
    }
}
#[derive(Clone,Debug,PartialEq,Eq)]
pub struct Analysis {
    pub ast:Formula, pub english:String, pub notation:String, pub lean:String,
    pub certificate:Certificate, pub evidence:&'static str,
}
pub fn analyse_finite_statement(source:&str)->Res<Analysis>{
    let ast=parse(source)?;let certificate=evaluate(&ast,&mut Vec::new());
    Ok(Analysis{english:render(&ast,Mode::English),notation:render(&ast,Mode::Notation),
        lean:render(&ast,Mode::Lean),ast,certificate,evidence:"exact finite model only"})
}
pub fn check_finite_certificate(source:&str,c:&Certificate)->Res<bool>{Ok(analyse_finite_statement(source)?.certificate==*c)}

#[cfg(test)]
mod tests {
    use super::*;
    #[test] fn golden(){
        for line in include_str!("../tests/logic-fixtures.tsv").lines(){
            let p:Vec<_>=line.split('\t').collect();
            if p[0]=="invalid"{assert!(parse(p[1]).is_err(),"{}",p[1]);continue}
            let a=analyse_finite_statement(p[1]).unwrap();let c=a.certificate.clone();
            assert_eq!(c.truth(),p[0]=="true","{}",p[1]);
            assert_eq!(parse(&a.english).unwrap(),a.ast);
            assert_eq!(a.notation,p[2]);assert_eq!(a.lean,p[3]);
            assert!(check_finite_certificate(p[1],&c).unwrap());
        }
    }
    fn signature(c:&Certificate)->String{
        let t=u8::from(c.truth());
        match c{
            Certificate::Atom(_,x,y)=>format!("A{t}:{x},{y}"),
            Certificate::Connective(_,cs)=>format!("C{t}[{}]",cs.iter().map(signature).collect::<Vec<_>>().join(",")),
            Certificate::Quantifier(_,v,cs)=>format!("Q{t}:{v}[{}]",cs.iter().map(|(n,c)|format!("{n}:{}",signature(c))).collect::<Vec<_>>().join(",")),
        }
    }
    #[test] fn oracle_trace(){
        for l in include_str!("../tests/logic-oracle.tsv").lines(){
            let s:Vec<_>=l.split('\t').collect();
            let c=analyse_finite_statement(s[1]).unwrap().certificate;
            assert_eq!(c.truth(),s[0]=="true");assert_eq!(signature(&c),s[2]);
        }
    }
    #[test] fn forged_witness(){
        let s="there exists x in {1,2}: x equals 2";
        let mut c=analyse_finite_statement(s).unwrap().certificate;
        if let Certificate::Quantifier(_,_,cases)=&mut c{cases[1].0=3}
        assert!(!check_finite_certificate(s,&c).unwrap());
    }
}
