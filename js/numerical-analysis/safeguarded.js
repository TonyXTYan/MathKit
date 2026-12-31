// Bounded native numerical methods. No expression-string evaluation.
// See docs/safeguarded-numerical-methods.md.
const MAX=1e100, NORMAL=2**-1022;
function real(x,l=-MAX,h=MAX){if(!Number.isFinite(x)||x<l||x>h)throw new RangeError('Bounded finite real required');return x===0?0:x;}
function integer(x,l,h){if(!Number.isSafeInteger(x)||x<l||x>h)throw new RangeError('Bounded integer required');return x;}
function sum(xs){let s=0,c=0;for(const x of xs){const t=s+x;c+=Math.abs(s)>=Math.abs(x)?(s-t)+x:(x-t)+s;s=t;}return s+c;}
const midpoint=(a,b)=>a+(b-a)/2;
const opposite=(a,b)=>(a<0&&b>0)||(a>0&&b<0);
const valid=x=>Number.isFinite(x)&&Math.abs(x)<=MAX;
export function rootBracket(f,lo,hi,method='bisection',derivative=null,xTolerance=1e-10,relativeTolerance=0,maxIterations=128){
 if(typeof f!=='function'||!['bisection','newton','secant'].includes(method)||(method==='newton'&&typeof derivative!=='function'))throw new RangeError('Invalid root callback/method');
 let a=real(lo),b=real(hi);if(!(a<b))throw new RangeError('Expected ordered distinct endpoints');
 const at=real(xTolerance,0,MAX),rt=real(relativeTolerance,0,1);integer(maxIterations,1,256);
 let evaluations=0,derivativeEvaluations=0,fa=null,fb=null;const trace=[];
 const evalF=x=>{evaluations++;const y=f(x);return valid(y)?y:null;};
 const finish=status=>{
   const i=fa!==null&&(fb===null||Math.abs(fa)<=Math.abs(fb)),est=i?a:fb===null?null:b,value=i?fa:fb,m=midpoint(a,b);
   return {status,lo:a,hi:b,fLo:fa,fHi:fb,estimate:est,residual:value===null?null:Math.abs(value),midpoint:m,radius:Math.max(m-a,b-m),
     signBracket:fa!==null&&fb!==null&&(fa===0||fb===0||opposite(fa,fb)),evaluations,derivativeEvaluations,trace};
 };
 fa=evalF(a);fb=evalF(b);
 if(fa===null||fb===null)return finish('invalidEvaluation');
 if(fa===0){b=a;fb=fa;return finish('sampledZero');}
 if(fb===0){a=b;fa=fb;return finish('sampledZero');}
 if(!opposite(fa,fb))return finish('noSignChange');
 for(let i=0;i<maxIterations;i++){
   const width=b-a;if(width<=at+rt*Math.max(Math.abs(a),Math.abs(b)))return finish('widthReached');
   const m=midpoint(a,b);if(!(m>a&&m<b))return finish('stagnated');
   let x=m,used='bisection',candidate=NaN;
   if(method==='newton'){
     const left=Math.abs(fa)<=Math.abs(fb),p=left?a:b,y=left?fa:fb;derivativeEvaluations++;
     const d=derivative(p);if(valid(d)&&d!==0)candidate=p-y/d;
   }else if(method==='secant'){
     const aa=Math.abs(fa),bb=Math.abs(fb);candidate=a+width*(aa/(aa+bb));
   }
   // Accept only a strict central-half proposal; otherwise bisect.
   if(candidate>a&&candidate<b&&candidate-a>=width/4&&b-candidate>=width/4){x=candidate;used=method;}
   const y=evalF(x);trace.push({lo:a,hi:b,fLo:fa,fHi:fb,x,fx:y,used});
   if(y===null)return finish('invalidEvaluation');
   if(y===0){a=b=x;fa=fb=y;return finish('sampledZero');}
   if(opposite(fa,y)){b=x;fb=y;}else{a=x;fa=y;}
 }
 return finish(b-a<=at+rt*Math.max(Math.abs(a),Math.abs(b))?'widthReached':'iterationLimit');
}
function samples(x,y,min,max){
 if(!Array.isArray(x)||!Array.isArray(y)||x.length!==y.length||x.length<min||x.length>max)throw new RangeError('Invalid interpolation samples');
 const rows=Array.from(x,(v,i)=>[real(v),real(y[i])]).sort((a,b)=>a[0]-b[0]);
 for(let i=1;i<rows.length;i++)if(!(rows[i][0]>rows[i-1][0]))throw new RangeError('Duplicate interpolation node');
 return rows;
}
function point(rows,t){t=real(t);if(t<rows[0][0]||t>rows.at(-1)[0])throw new RangeError('Extrapolation unsupported');return t;}
function product(a,b){const v=a*b;if(a!==0&&b!==0&&(!Number.isFinite(v)||Math.abs(v)<NORMAL))throw new RangeError('Underresolved interpolation/quadrature product');return v;}
function ratio(a,b){const v=a/b;if(a!==0&&Math.abs(v)<NORMAL)throw new RangeError('Underresolved ratio');return v;}
export function barycentricInterpolate(x,y,t){
 const rows=samples(x,y,1,32);t=point(rows,t);
 const exact=rows.findIndex(r=>r[0]===t);if(exact>=0)return {value:rows[exact][1],condition:1,numeratorCondition:1,nodeIndex:exact};
 if(rows.length===2){const r=linearPair(rows[0],rows[1],t);return {value:r.value,condition:1,numeratorCondition:r.numeratorCondition,nodeIndex:null};}
 const span=rows.at(-1)[0]-rows[0][0];
 const weights=rows.map(([u],i)=>{
   const factors=[];let sign=1;
   for(let j=0;j<rows.length;j++)if(i!==j){const d=(u-rows[j][0])/span;if(Math.abs(d)<1e-8)throw new RangeError('Unresolved relative node separation');sign*=Math.sign(d);factors.push(Math.abs(d));}
   factors.sort((a,b)=>a-b);return sign/factors.reduce((p,z)=>p*z,1);
 });
 const scale=Math.max(...weights.map(Math.abs)),delta=rows.map(r=>t-r[0]),nearest=Math.min(...delta.map(Math.abs));
 const terms=weights.map((w,i)=>product(ratio(w,scale),ratio(nearest,delta[i])));
 const denominator=sum(terms),condition=sum(terms.map(Math.abs))/Math.abs(denominator);
 if(!Number.isFinite(condition)||condition>1e8)throw new RangeError('Unresolved barycentric conditioning');
 const weighted=terms.map((w,i)=>product(w,rows[i][1])),numerator=sum(weighted),mass=sum(weighted.map(Math.abs));
 const numeratorCondition=mass===0?1:mass/Math.abs(numerator);
 if(!Number.isFinite(numeratorCondition)||numeratorCondition>1e8)throw new RangeError('Unresolved barycentric numerator cancellation');
 const value=numerator/denominator;
 if(!Number.isFinite(value)||(numerator!==0&&Math.abs(value)<NORMAL))throw new RangeError('Unresolved interpolated value');
 return {value,condition,numeratorCondition,nodeIndex:null};
}
// Error-free transforms in the normal-product range. Recover severe
// two-point cancellation from the stored x differences and y products.
function twoSum(a,b){const s=a+b,z=s-a;return [s,(a-(s-z))+(b-z)];}
function twoProduct(a,b){
 if(a===0||b===0)return [0,0];const p=a*b;
 if(!Number.isFinite(p)||Math.abs(p)<2**-900)throw new RangeError('Unresolved exact product expansion');
 const split=x=>{const t=134217729*x,h=t-(t-x);return [h,x-h];};
 const [ah,al]=split(a),[bh,bl]=split(b);
 return [p,al*bl-(((p-ah*bh)-al*bh)-ah*bl)];
}
function exactLinear(a,b,fa,fb,t){
 const span=b-a,scale=2**Math.floor(Math.log2(span));let expansion=[];
 function grow(v){let q=v,next=[];for(const e of expansion){const [s,r]=twoSum(q,e);if(r!==0)next.push(r);q=s;}if(q!==0)next.push(q);expansion=next;}
 for(const [u,v,y] of [[b,t,fa],[t,a,fb]])for(const d of twoSum(u,-v)){
   const normalized=ratio(d,scale);for(const z of twoProduct(normalized,y))grow(z);
 }
 const numerator=sum(expansion),value=numerator/(span/scale);
 if(!Number.isFinite(value)||(numerator!==0&&Math.abs(value)<NORMAL))throw new RangeError('Unresolved interpolated value');
 return value;
}
function linearPair([a,fa],[b,fb],t){
 const w=ratio(b-t,b-a),v=ratio(t-a,b-a),p=product(w,fa),q=product(v,fb),num=sum([p,q]),mass=Math.abs(p)+Math.abs(q);
 const c=mass===0?1:mass/Math.abs(num);
 const value=c>1e4?exactLinear(a,b,fa,fb,t):num;
 const recovered=mass===0?1:mass/Math.abs(value);
 return {value,weights:[w,v],numeratorCondition:Number.isFinite(recovered)?recovered:null};
}
export function piecewiseLinear(x,y,t){
 const rows=samples(x,y,2,512);t=point(rows,t);
 const exact=rows.findIndex(r=>r[0]===t);if(exact>=0)return {value:rows[exact][1],nodeIndex:exact,segment:null,weights:null,numeratorCondition:1};
 const j=rows.findIndex(r=>r[0]>t),r=linearPair(rows[j-1],rows[j],t);
 return {...r,nodeIndex:null,segment:[j-1,j]};
}
function grid(a,b){const m=midpoint(a,b),w=b-a;if(!(m>a&&m<b)||Math.abs((m-a)/w-.5)>5e-9||Math.abs((b-m)/w-.5)>5e-9)return null;return m;}
function panel(a,b,fa,fm,fb){
 const s=sum([fa,4*fm,fb]),avg=s/6;
 if(s!==0&&Math.abs(avg)<NORMAL)return null;
 const v=(b-a)*avg;if(avg!==0&&(!Number.isFinite(v)||Math.abs(v)<NORMAL))return null;return v;
}
export function adaptiveSimpson(f,lo,hi,absoluteTolerance=1e-8,maxEvaluations=8193,maxDepth=20,minDepth=0){
 if(typeof f!=='function')throw new RangeError('Expected native callable');
 let a=real(lo),b=real(hi);const tol=real(absoluteTolerance,1e-250,1e200);integer(maxEvaluations,3,8193);integer(maxDepth,0,24);integer(minDepth,0,maxDepth);
 let sign=1;if(a>b){[a,b]=[b,a];sign=-1;}let evaluations=0,deepest=0;const accepted=[],errors=[],trace=[],stack=[];
 const evalF=x=>{evaluations++;const y=f(x);return valid(y)?y:null;};
 const finish=(status,known=true,extra=[])=>({status,value:known?sign*sum([...accepted,...extra,...stack.map(z=>z.s)]):null,
 estimatedError:status==='estimatedConverged'?sum(errors):null,evaluations,acceptedPanels:accepted.length,unresolvedPanels:extra.length+stack.length,maxDepthReached:deepest,trace});
 if(a===b)return finish('estimatedConverged');
 const m=grid(a,b);if(m===null)return finish('stagnated',false);
 const fa=evalF(a),fm=evalF(m),fb=evalF(b);if([fa,fm,fb].includes(null))return finish('invalidEvaluation',false);
 const s=panel(a,b,fa,fm,fb);if(s===null)return finish('numericFailure',false);
 stack.push({a,b,m,fa,fm,fb,s,depth:0,tol});
 while(stack.length){
   const z=stack.pop();deepest=Math.max(deepest,z.depth);const l=grid(z.a,z.m),r=grid(z.m,z.b);
   if(l===null||r===null)return finish('stagnated',true,[z.s]);
   if(evaluations+2>maxEvaluations)return finish('evaluationLimit',true,[z.s]);
   const fl=evalF(l),fr=evalF(r);if(fl===null||fr===null)return finish('invalidEvaluation',false,[z.s]);
   const sl=panel(z.a,z.m,z.fa,fl,z.fm),sr=panel(z.m,z.b,z.fm,fr,z.fb);
   if(sl===null||sr===null)return finish('numericFailure',false,[z.s]);
   const refined=sum([sl,sr]),delta=sum([sl,sr,-z.s]),err=Math.abs(delta/15),corrected=sum([refined,delta/15]);
   if(z.depth>=minDepth&&err<=z.tol){accepted.push(corrected);errors.push(err);trace.push({lo:z.a,hi:z.b,depth:z.depth,estimatedError:err,value:corrected});continue;}
   if(z.depth>=maxDepth)return finish('depthLimit',true,[refined]);
   const next=z.tol/2;if(next===0)return finish('numericFailure',true,[refined]);
   stack.push({a:z.m,b:z.b,m:r,fa:z.fm,fm:fr,fb:z.fb,s:sr,depth:z.depth+1,tol:next},
              {a:z.a,b:z.m,m:l,fa:z.fa,fm:fl,fb:z.fm,s:sl,depth:z.depth+1,tol:next});
 }
 return finish('estimatedConverged');
}
