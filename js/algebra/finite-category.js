// Complete finite category tables. Composition[g][f] means g∘f.
function count(x,lo,hi){if(!Number.isSafeInteger(x)||x<lo||x>hi)throw new RangeError('bounded integer');return x===0?0:x;}
function array(x,lo,hi){if(!Array.isArray(x)||x.length<lo||x.length>hi)throw new RangeError('array shape');return Array.from(x);}
const success=()=>({valid:true,witness:null});
const fail=(kind,...indices)=>({valid:false,witness:{kind,indices}});
function prefix(r,name){return r.valid?r:fail(name+'.'+r.witness.kind,...r.witness.indices);}
function category(c){
 const n=count(c?.objectCount,0,8),arrows=array(c?.arrows,0,32).map(a=>array(a,2,2).map(x=>count(x,0,n-1))),m=arrows.length;
 const optional=x=>x===null?null:count(x,0,m-1);
 const identities=array(c?.identities,n,n).map(optional),composition=array(c?.composition,m,m).map(row=>array(row,m,m).map(optional));
 return {n,m,arrows,identities,composition};
}
const src=(c,f)=>c.arrows[f][0],tgt=(c,f)=>c.arrows[f][1],comp=(c,g,f)=>c.composition[g][f];
const composable=(c,g,f)=>tgt(c,f)===src(c,g);
function validCategory(c){
 const {n,m,identities:id}=c;
 for(let o=0;o<n;o++){
  const f=id[o];if(f===null)return fail('identityMissing',o);
  if(src(c,f)!==o||tgt(c,f)!==o)return fail('identityEndpoint',o,f);
 }
 for(let g=0;g<m;g++)for(let f=0;f<m;f++){
  const h=comp(c,g,f),can=composable(c,g,f);
  if(can&&h===null)return fail('compositionMissing',g,f);
  if(!can&&h!==null)return fail('compositionUnexpected',g,f,h);
  if(can&&(src(c,h)!==src(c,f)||tgt(c,h)!==tgt(c,g)))return fail('compositionEndpoint',g,f,h);
 }
 for(let f=0;f<m;f++){
  const left=comp(c,id[tgt(c,f)],f),right=comp(c,f,id[src(c,f)]);
  if(left!==f)return fail('leftIdentity',f,left);
  if(right!==f)return fail('rightIdentity',f,right);
 }
 for(let h=0;h<m;h++)for(let g=0;g<m;g++)if(composable(c,h,g))for(let f=0;f<m;f++)if(composable(c,g,f)){
  const left=comp(c,h,comp(c,g,f)),right=comp(c,comp(c,h,g),f);
  if(left!==right)return fail('associativity',h,g,f,left,right);
 }
 return success();
}
/** Malformed structure throws; well-shaped category law violations return first exact witness. */
export function checkFiniteCategory(c){return validCategory(category(c));}
function maps(c,d,F){return {objects:array(F?.objects,c.n,c.n).map(x=>count(x,0,d.n-1)),arrows:array(F?.arrows,c.m,c.m).map(x=>count(x,0,d.m-1))};}
function validFunctor(c,d,F){
 const {objects:o,arrows:a}=F;
 for(let f=0;f<c.m;f++)if(src(d,a[f])!==o[src(c,f)]||tgt(d,a[f])!==o[tgt(c,f)])return fail('functorEndpoint',f,a[f]);
 for(let x=0;x<c.n;x++){const actual=a[c.identities[x]],expected=d.identities[o[x]];if(actual!==expected)return fail('functorIdentity',x,actual,expected);}
 for(let g=0;g<c.m;g++)for(let f=0;f<c.m;f++)if(composable(c,g,f)){
  const actual=a[comp(c,g,f)],expected=comp(d,a[g],a[f]);if(actual!==expected)return fail('functorComposition',g,f,actual,expected);
 }
 return success();
}
function categoryPair(c0,d0){
 const c=category(c0),d=category(d0);
 const s=validCategory(c);if(!s.valid)return {result:prefix(s,'source')};
 const t=validCategory(d);if(!t.valid)return {result:prefix(t,'target')};
 return {c,d,result:success()};
}
export function checkFiniteFunctor(source,target,F){
 const {c,d,result}=categoryPair(source,target);if(!result.valid)return result;
 return validFunctor(c,d,maps(c,d,F));
}
/** α_x:F(x)→G(x), naturality G(f)∘α_x = α_y∘F(f). */
export function checkFiniteNaturality(source,target,F0,G0,components){
 const {c,d,result}=categoryPair(source,target);if(!result.valid)return result;
 const F=maps(c,d,F0),G=maps(c,d,G0),f=validFunctor(c,d,F),g=validFunctor(c,d,G);
 if(!f.valid)return prefix(f,'leftFunctor');if(!g.valid)return prefix(g,'rightFunctor');
 const alpha=array(components,c.n,c.n).map(x=>count(x,0,d.m-1));
 for(let o=0;o<c.n;o++)if(src(d,alpha[o])!==F.objects[o]||tgt(d,alpha[o])!==G.objects[o])return fail('componentEndpoint',o,alpha[o]);
 for(let i=0;i<c.m;i++){
  const left=comp(d,G.arrows[i],alpha[src(c,i)]),right=comp(d,alpha[tgt(c,i)],F.arrows[i]);
  if(left!==right)return fail('naturality',i,left,right);
 }
 const inverses=alpha.map(a=>{
  for(let b=0;b<d.m;b++)if(src(d,b)===tgt(d,a)&&tgt(d,b)===src(d,a)&&comp(d,b,a)===d.identities[src(d,a)]&&comp(d,a,b)===d.identities[tgt(d,a)])return b;
  return null;
 });
 const isNaturalIsomorphism=inverses.every(x=>x!==null);
 return {...success(),isNaturalIsomorphism,componentInverses:isNaturalIsomorphism?inverses:null};
}
/** Chronological paths from common start, empty path is designated identity. */
export function checkParallelPaths(c0,start,left,right){
 const c=category(c0),r=validCategory(c);if(!r.valid)return prefix(r,'category');
 start=count(start,0,c.n-1);
 const paths=[left,right].map(p=>array(p,0,64).map(x=>count(x,0,c.m-1)));
 const composites=[];
 for(let i=0;i<2;i++){
  let at=start,h=c.identities[start];
  for(let k=0;k<paths[i].length;k++){
   const f=paths[i][k];if(src(c,f)!==at)return fail('pathNotComposable',i,k,f,at);
   h=comp(c,f,h);at=tgt(c,f);
  }
  composites.push(h);
 }
 const [l,q]=composites;
 if(tgt(c,l)!==tgt(c,q))return fail('pathsNotParallel',l,q,tgt(c,l),tgt(c,q));
 if(l!==q)return fail('pathsNotEqual',l,q);
 return {...success(),composite:l};
}
/** Finite universal product cone: P→A, P→B and unique mediator for every x,f:x→A,g:x→B. */
export function checkFiniteProductCone(c0,a,b,p,pA,pB){
 const c=category(c0),r=validCategory(c);if(!r.valid)return prefix(r,'category');
 [a,b,p]=[a,b,p].map(x=>count(x,0,c.n-1));[pA,pB]=[pA,pB].map(x=>count(x,0,c.m-1));
 if(src(c,pA)!==p||tgt(c,pA)!==a)return fail('projectionEndpoint',0,pA);
 if(src(c,pB)!==p||tgt(c,pB)!==b)return fail('projectionEndpoint',1,pB);
 const mediators=[];
 for(let f=0;f<c.m;f++)if(tgt(c,f)===a)for(let g=0;g<c.m;g++)if(tgt(c,g)===b&&src(c,f)===src(c,g)){
  const x=src(c,f),candidates=[];
  for(let h=0;h<c.m;h++)if(src(c,h)===x&&tgt(c,h)===p&&comp(c,pA,h)===f&&comp(c,pB,h)===g)candidates.push(h);
  if(candidates.length!==1)return fail('productUniqueMediator',x,f,g,candidates.length,...candidates);
  mediators.push([x,f,g,candidates[0]]);
 }
 return {...success(),mediators};
}
