import {test} from 'node:test';import assert from 'node:assert/strict';import {readFileSync} from 'node:fs';
import {rootBracket,barycentricInterpolate,piecewiseLinear,adaptiveSimpson} from '@tonyxtyan/mathkit/numerical-analysis';
const root=[ [x=>x*x-2,x=>2*x],[x=>Math.cos(x)-x,x=>-Math.sin(x)-1],[x=>x*x*x-7,x=>3*x*x],[x=>Math.exp(x)-3,Math.exp],[x=>x-.125,x=>1] ];
const quad=[x=>x**4,x=>x**5,Math.sin,Math.exp,x=>1/(1+x*x),x=>Math.sin(4*Math.PI*x)**2];
const vec=s=>s.split(',').map(Number);
test('independent roots, exact stored interpolation and quadrature fixtures',()=>{
 for(const row of readFileSync(new URL('../fixtures-safeguarded.txt',import.meta.url),'utf8').trim().split('\n')){
  const [k,a,b,c,d]=row.split('|');
  if(k==='R'){const [lo,hi,j]=vec(b),[f,df]=root[+a],r=rootBracket(f,lo,hi,['bisection','newton','secant'][j],df,1e-12,0,128);assert.ok(['sampledZero','widthReached'].includes(r.status));assert.ok(r.lo-2e-15<=+c&&+c<=r.hi+2e-15);assert.ok(Math.abs(r.estimate-c)<=2e-12);assert.equal(r.evaluations,r.trace.length+2);}
  else if(k==='Q'){const[lo,hi]=vec(b),r=adaptiveSimpson(quad[+a],lo,hi,1e-9,8193,20,1);assert.equal(r.status,'estimatedConverged');assert.ok(Math.abs(r.value-c)<2e-9);assert.ok(r.estimatedError<=1e-9);assert.equal(r.evaluations,4*r.acceptedPanels+1);}
  else{const f=k==='B'?barycentricInterpolate:piecewiseLinear,r=f(vec(a),vec(b),+c),expect=+d;assert.ok(Math.abs(r.value-expect)<=2e-9*Math.max(1e-290,Math.abs(expect)),row);}
 }
});
test('failure statuses, alias and cancellation edge cases',()=>{
 let r=rootBracket(x=>(x-.5)**2,0,1);assert.equal(r.status,'noSignChange');assert.equal(r.signBracket,false);
 r=rootBracket(x=>x<.3?-1:1,0,1,'secant',null,1e-12);assert.equal(r.status,'widthReached');assert.equal(r.residual,1);
 r=rootBracket(x=>x===1?-1:1,1,1+2**-52,'bisection',null,0);assert.equal(r.status,'stagnated');assert.equal(r.evaluations,2);
 r=rootBracket(x=>x===.5?NaN:x-.7,0,1);assert.equal(r.status,'invalidEvaluation');assert.equal(r.trace.at(-1).fx,null);assert.ok(r.signBracket);
 r=rootBracket(x=>x*x-2,0,2,'newton',()=>0,0,0,1);assert.equal(r.status,'iterationLimit');assert.equal(r.trace[0].used,'bisection');assert.equal(r.derivativeEvaluations,1);
 let q=adaptiveSimpson(x=>Math.sin(4*Math.PI*x)**2,0,1,1e-9,8193,20,0);assert.equal(q.status,'estimatedConverged');assert.ok(Math.abs(q.value)<1e-20);
 q=adaptiveSimpson(x=>Math.sin(4*Math.PI*x)**2,0,1,1e-9,8193,20,1);assert.ok(Math.abs(q.value-.5)<2e-9);
 q=adaptiveSimpson(Math.exp,0,1,1e-15,3);assert.equal(q.status,'evaluationLimit');assert.equal(q.estimatedError,null);assert.equal(q.unresolvedPanels,1);
 q=adaptiveSimpson(Math.exp,0,1,1e-15,8193,0);assert.equal(q.status,'depthLimit');assert.equal(q.estimatedError,null);
 q=adaptiveSimpson(x=>x,1e16,1e16+6);assert.equal(q.status,'stagnated');assert.equal(q.value,null);
 q=adaptiveSimpson(x=>x===.25?NaN:1,0,1);assert.equal(q.status,'invalidEvaluation');assert.equal(q.value,null);
 q=adaptiveSimpson(x=>1,1,1);assert.equal(q.value,0);assert.equal(q.evaluations,0);
 for(const f of [barycentricInterpolate,piecewiseLinear]){
  assert.equal(f([0,4],[1e100,-3.333333333333333e99],3).value,1.2141680576410807e83);
  assert.equal(f([0,1],[-1,1],.5).value,0);
  assert.throws(()=>f([0,1e100],[0,1e100],Number.MIN_VALUE));
  assert.throws(()=>f([0,0],[1,2],0));
 }
 assert.throws(()=>barycentricInterpolate([0,1e-10,1],[1,2,3],.5));
 assert.throws(()=>barycentricInterpolate([0,1,2],[-1,1,3],.5)); // true zero but ill-conditioned weighted numerator.
 assert.throws(()=>adaptiveSimpson(x=>x,0,1,1e-8,2));
});
