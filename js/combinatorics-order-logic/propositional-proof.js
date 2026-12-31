// Fixed JSON-valued constructive natural-deduction syntax. No user code interpretation.
function array(x,lo,hi){
 if(!Array.isArray(x)||Object.getPrototypeOf(x)!==Array.prototype||x.length<lo||x.length>hi)throw new RangeError('AST array shape');
 const a=[];for(let i=0;i<x.length;i++){const d=Object.getOwnPropertyDescriptor(x,String(i));if(!d||!Object.hasOwn(d,'value'))throw new RangeError('dense plain AST required');a.push(d.value);}return a;
}
function count(n,lo,hi){if(!Number.isSafeInteger(n)||n<lo||n>hi)throw new RangeError('bounded integer');return n===0?0:n;}
function formula(raw,s,depth=0){
 if(depth>32||++s.formulas>512)throw new RangeError('formula budget');
 const a=array(raw,1,3),tag=a[0];
 if(tag==='false'&&a.length===1)return [tag];
 if(tag==='atom'&&a.length===2)return [tag,count(a[1],0,7)];
 if(['and','or','imp'].includes(tag)&&a.length===3)return [tag,formula(a[1],s,depth+1),formula(a[2],s,depth+1)];
 throw new RangeError('formula syntax');
}
function proof(raw,s,depth=0){
 if(depth>32||++s.proofs>128)throw new RangeError('proof budget');
 const a=array(raw,2,4),tag=a[0],p=i=>proof(a[i],s,depth+1),f=i=>formula(a[i],s);
 if(tag==='assume'&&a.length===2)return [tag,count(a[1],0,47)];
 if((tag==='impI'||tag==='orR'||tag==='falseE')&&a.length===3)return [tag,f(1),p(2)];
 if((tag==='impE'||tag==='andI')&&a.length===3)return [tag,p(1),p(2)];
 if((tag==='andL'||tag==='andR')&&a.length===2)return [tag,p(1)];
 if(tag==='orL'&&a.length===3)return [tag,p(1),f(2)];
 if(tag==='orE'&&a.length===4)return [tag,p(1),p(2),p(3)];
 throw new RangeError('proof syntax');
}
function formulaSize(f,depth=0){
 if(depth>32)throw new RangeError('derived formula depth');
 const n=f.length===3?1+formulaSize(f[1],depth+1)+formulaSize(f[2],depth+1):1;
 if(n>256)throw new RangeError('derived formula budget');return n;
}
const equal=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
function render(f){
 if(f[0]==='false')return 'False';if(f[0]==='atom')return 'P'+f[1];
 const op=f[0]==='and'?'∧':f[0]==='or'?'∨':'→';
 return '('+render(f[1])+' '+op+' '+render(f[2])+')';
}
function english(f){
 if(f[0]==='false')return 'False';if(f[0]==='atom')return 'P'+f[1];
 if(f[0]==='imp')return '(if '+english(f[1])+' then '+english(f[2])+')';
 return '('+english(f[1])+' '+f[0]+' '+english(f[2])+')';
}
class RuleFailure extends Error{
 constructor(kind,path,expected=null,actual=null){super(kind);this.witness={kind,path,expected,actual};}
}
function reject(kind,path,expected=null,actual=null){throw new RuleFailure(kind,path,expected,actual);}
const typed=(t,f)=>'('+t+' : '+render(f)+')';
function infer(p,ctx,names,path,steps){
 const tag=p[0],child=i=>infer(p[i],ctx,names,[...path,i],steps);
 const branch=(i,hyp)=>infer(p[i],[hyp,...ctx],['h'+ctx.length,...names],[...path,i],steps);
 const binder=hyp=>'(h'+ctx.length+' : '+render(hyp)+')';
 let f,t;
 if(tag==='assume'){
  if(p[1]>=ctx.length)reject('assumptionOutOfScope',path);
  f=ctx[p[1]];t=names[p[1]];
 }else if(tag==='impI'){
  const h=p[1],b=branch(2,h);f=['imp',h,b.formula];t='(fun '+binder(h)+' => '+b.term+')';
 }else if(tag==='impE'){
  const a=child(1),b=child(2);if(a.formula[0]!=='imp')reject('expectedImplication',path,null,a.formula);
  if(!equal(a.formula[1],b.formula))reject('argumentMismatch',path,a.formula[1],b.formula);
  f=a.formula[2];t='('+a.term+' '+b.term+')';
 }else if(tag==='andI'){
  const l=child(1),r=child(2);f=['and',l.formula,r.formula];t='(And.intro '+l.term+' '+r.term+')';
 }else if(tag==='andL'||tag==='andR'){
  const a=child(1);if(a.formula[0]!=='and')reject('expectedConjunction',path,null,a.formula);
  f=a.formula[tag==='andL'?1:2];t='(And.'+(tag==='andL'?'left':'right')+' '+a.term+')';
 }else if(tag==='orL'||tag==='orR'){
  const a=child(tag==='orL'?1:2);f=tag==='orL'?['or',a.formula,p[2]]:['or',p[1],a.formula];
  t='(Or.'+(tag==='orL'?'inl':'inr')+' '+a.term+')';
 }else if(tag==='orE'){
  const d=child(1);if(d.formula[0]!=='or')reject('expectedDisjunction',path,null,d.formula);
  const l=branch(2,d.formula[1]),r=branch(3,d.formula[2]);
  if(!equal(l.formula,r.formula))reject('branchMismatch',path,l.formula,r.formula);
  f=l.formula;t='(Or.elim '+d.term+' (fun '+binder(d.formula[1])+' => '+l.term+') (fun '+binder(d.formula[2])+' => '+r.term+'))';
 }else{
  const a=child(2);if(a.formula[0]!=='false')reject('expectedFalse',path,['false'],a.formula);
  f=p[1];t='(False.elim '+a.term+')';
 }
 formulaSize(f);t=typed(t,f);if(t.length>65536)throw new RangeError('generated term budget');
 steps.push({path,rule:tag,contextDepth:ctx.length,formula:f,notation:render(f)});
 return {formula:f,term:t};
}
function inputs(hyps,goal,s){
 const context=array(hyps,0,16).map(h=>formula(h,s)),target=formula(goal,s);context.forEach(f=>formulaSize(f));formulaSize(target);return [context,target];
}
/** Check a constructive derivation; generate a closed, fixed-name Lean theorem only on acceptance. */
export function checkPropositionalProof(hypotheses,goal,derivation){
 const s={formulas:0,proofs:0},[ctx,target]=inputs(hypotheses,goal,s),p=proof(derivation,s),steps=[],names=ctx.map((_,i)=>'h'+i);
 try{
  const r=infer(p,ctx,names,[],steps);if(!equal(r.formula,target))reject('goalMismatch',[],target,r.formula);
  const vars='(P0 P1 P2 P3 P4 P5 P6 P7 : Prop)';
  const hyps=ctx.map((f,i)=>'('+names[i]+' : '+render(f)+')').join(' ');
  const lean='theorem checkedProof '+vars+(hyps?' '+hyps:'')+' : '+render(target)+' := '+r.term;
  if(lean.length>65536)throw new RangeError('generated theorem budget');
  return {valid:true,witness:null,steps,lean,notation:render(target),english:english(target)};
 }catch(e){if(!(e instanceof RuleFailure))throw e;return {valid:false,witness:e.witness,steps:[],lean:null,notation:render(target),english:english(target)};}
}
function evaluate(f,bits){
 switch(f[0]){
 case 'false':return false;case 'atom':return bits[f[1]];case 'and':return evaluate(f[1],bits)&&evaluate(f[2],bits);
 case 'or':return evaluate(f[1],bits)||evaluate(f[2],bits);default:return !evaluate(f[1],bits)||evaluate(f[2],bits);
 }
}
/** Exactly all 256 Boolean valuations, separate from the constructive proof checker. */
export function propositionalCounterexample(hypotheses,goal){
 const [ctx,target]=inputs(hypotheses,goal,{formulas:0,proofs:0});
 for(let mask=0;mask<256;mask++){
  const assignment=Array.from({length:8},(_,i)=>!!(mask&(1<<i)));
  if(ctx.every(f=>evaluate(f,assignment))&&!evaluate(target,assignment))return {classicallyValid:false,counterexample:assignment,testedAssignments:mask+1};
 }
 return {classicallyValid:true,counterexample:null,testedAssignments:256};
}
