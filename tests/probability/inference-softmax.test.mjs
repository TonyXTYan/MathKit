import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {gaussianMeanLikelihood,gaussianMeanFit,poissonMeanLikelihood,poissonMeanFit,stableSoftmax,softmaxCrossEntropy,
 denseLayer,linearSoftmaxBatch,linearSoftmaxStep} from '../../js/probability/index.js';
const lines=name=>readFileSync(new URL('../'+name,import.meta.url),'utf8').trimEnd().split('\n');
const vals=s=>s.split(',').map(x=>x==='-'?null:Number(x)),mat=s=>s.split(':').map(vals);
function close(a,b,scale=Math.max(1,Math.abs(b)),label=''){
  if(b===null){assert.equal(a,null,label);return;}
  assert.ok(Number.isFinite(a)&&Math.abs(a-b)<=2e-10*scale,`${label}: ${a} vs ${b}`);
}
function compare(a,b,label=''){assert.equal(a.length,b.length,label);a.forEach((x,i)=>close(x,b[i],undefined,label));}
test('independent high precision likelihood and stable softmax/gradient fixtures',()=>{
  for(const line of lines('inference-softmax.tsv')){
    const [k,a,w]=line.split('\t'),args=a.split(';'),expected=w.split(';');let r;
    if(k==='gauss'||k==='gaussfit'){
      const x=vals(args[0]),v=vals(args[1]);r=k==='gauss'?gaussianMeanLikelihood(x,...v):gaussianMeanFit(x,...v);
      const z=vals(w),actual=[r.count,r.estimate,r.logLikelihood,r.score,r.fisherInformation,r.standardError,...(r.confidence95||[])];
      actual.forEach((q,i)=>{
        if(i===3&&k==='gaussfit'){
          // Exact real mean has zero score; binary64 estimate can round by one ulp.
          const bound=8*Number.EPSILON*Math.max(1,...x.map(Math.abs))*x.length/(v[0]*v[0]);
          assert.ok(Math.abs(q)<=Math.max(bound,2e-10));
        }else close(q,z[i],undefined,k);
      });
    }else if(k==='poisson'||k==='poissonfit'){
      r=k==='poisson'?poissonMeanLikelihood(vals(args[0]),...vals(args[1])):poissonMeanFit(vals(args[0]));
      compare([r.count,r.total,r.estimate,r.logLikelihood,r.score,r.fisherInformation,r.standardError],vals(expected[0]),k);assert.equal(r.status,expected[1]);
    }else if(k==='soft'){
      r=softmaxCrossEntropy(vals(args[0]),Number(args[1]));
      compare(r.probabilities,vals(expected[0]));compare(r.logProbabilities,vals(expected[1]));
      compare([r.prediction,r.loss,r.maxLogit,r.logNormalizerOffset],vals(expected[2]));compare(r.gradient,vals(expected[3]));
      close(r.probabilities.reduce((s,x)=>s+x,0),1);close(r.gradient.reduce((s,x)=>s+x,0),0);
      assert.deepEqual(stableSoftmax(vals(args[0])).probabilities,r.probabilities);
    }else if(k==='dense'){
      r=denseLayer(mat(args[0]),vals(args[1]),vals(args[2]),args[3]);compare(r.preActivation,vals(expected[0]));compare(r.activation,vals(expected[1]));
    }else if(k==='batch'){
      const W=mat(args[0]),B=vals(args[1]),X=mat(args[2]),Y=vals(args[3]),eta=Number(args[4]);
      r=linearSoftmaxStep(W,B,X,Y,eta);compare([r.before.meanLoss,r.before.accuracy,r.before.safeRate],vals(expected[0]));
      compare(r.before.weightGradient.flat(),mat(expected[1]).flat());compare(r.before.biasGradient,vals(expected[2]));
      compare(r.weights.flat(),mat(expected[3]).flat());compare(r.bias,vals(expected[4]));
      assert.ok(linearSoftmaxBatch(r.weights,r.bias,X,Y).meanLoss<=r.before.meanLoss+1e-9);
    }else throw Error(k);
  }
});
test('bounded invalid/empty/ragged and saturation cases',()=>{
  for(const f of [
    ()=>gaussianMeanLikelihood([],0,1),()=>gaussianMeanFit([,1],1),()=>gaussianMeanFit([1],0),
    ()=>poissonMeanFit([-1]),()=>poissonMeanFit([1.5]),()=>poissonMeanLikelihood([1],1e-7),
    ()=>stableSoftmax([0,Infinity]),()=>stableSoftmax([0]),()=>softmaxCrossEntropy([0,1],2),
    ()=>denseLayer([[1,2],[3]],[0,0],[1,2]),()=>denseLayer([[1]],[0],[,]),
    ()=>denseLayer([[1]],[0],[1],'tanh'),()=>linearSoftmaxBatch([[0],[0]],[0,0],[],[]),
    ()=>linearSoftmaxStep([[0],[0]],[0,0],[[1]],[0],1),()=>linearSoftmaxStep([[0],[0]],[0,0],[[1]],[0],0)
  ])assert.throws(f,RangeError);
  const r=softmaxCrossEntropy([1e12,-1e12],1);
  assert.equal(r.probabilities[1],0);assert.equal(r.loss,2e12);assert.deepEqual(r.gradient,[1,-1]);
  assert.equal(poissonMeanFit([0,0]).standardError,null);assert.equal(poissonMeanLikelihood([1],0).logLikelihood,null);
  assert.equal(stableSoftmax([0,0,0]).prediction,0);
});
test('deterministic synthetic digit training, disjoint held-out and exact layer snapshots',()=>{
  const rows=lines('synthetic-digits.tsv').map(l=>{const [split,y,x]=l.split('\t');return {split,y:Number(y),x:vals(x)};});
  const tr=rows.filter(r=>r.split==='train'),te=rows.filter(r=>r.split==='heldout');
  assert.equal(tr.length,40);assert.equal(te.length,40);const seen=new Set(tr.map(r=>r.x.join(',')));
  assert.ok(te.every(r=>!seen.has(r.x.join(','))));
  const X=tr.map(r=>r.x),Y=tr.map(r=>r.y),H=te.map(r=>r.x),HY=te.map(r=>r.y);
  const [meta,losses,refW,refB,trainPred,heldPred]=lines('synthetic-digits-reference.txt');
  const [steps,eta,acc,ha,loss,hl]=vals(meta),ls=vals(losses);
  let W=Array.from({length:10},()=>Array(35).fill(0)),B=Array(10).fill(0),prev=Infinity,actual=[];
  for(let i=0;i<steps;i++){
    const r=linearSoftmaxStep(W,B,X,Y,eta);
    assert.ok(r.before.meanLoss<=prev+1e-12);prev=r.before.meanLoss;
    if([0,59,119,179].includes(i))actual.push(prev);
    W=r.weights;B=r.bias;
  }
  const r=linearSoftmaxBatch(W,B,X,Y),h=linearSoftmaxBatch(W,B,H,HY);actual.push(r.meanLoss);
  compare(actual,ls);compare(W.flat(),mat(refW).flat());compare(B,vals(refB));compare([r.accuracy,h.accuracy,r.meanLoss,h.meanLoss],[acc,ha,loss,hl]);
  const predict=x=>stableSoftmax(denseLayer(W,B,x,'linear').activation).prediction;
  assert.deepEqual(X.map(predict),vals(trainPred));assert.deepEqual(H.map(predict),vals(heldPred));
  // Actual output snapshot changes when a weight or intermediate activation is modified.
  const snapshot=denseLayer(W,B,H[0]);const altered=W.map(r=>r.slice());altered[0][0]+=1;
  const changed=denseLayer(altered,B,H[0].map((x,i)=>i===0?1:x));
  assert.notDeepEqual(changed.activation,snapshot.activation);
  assert.deepEqual(denseLayer(W,B,H[0]),snapshot); // original arrays unmodified
});

test('finite-difference gradient and actual two-layer propagation',()=>{
  const W=[[.1,-.2],[.3,.4]],B=[-.1,.2],X=[[1,2],[-1,0],[0,1]],Y=[0,1,0],eps=1e-6;
  const r=linearSoftmaxBatch(W,B,X,Y);
  for(let i=0;i<W.length;i++)for(let j=0;j<W[i].length;j++){
    const a=W.map(r=>r.slice()),b=W.map(r=>r.slice());a[i][j]+=eps;b[i][j]-=eps;
    const num=(linearSoftmaxBatch(a,B,X,Y).meanLoss-linearSoftmaxBatch(b,B,X,Y).meanLoss)/(2*eps);
    assert.ok(Math.abs(num-r.weightGradient[i][j])<1e-8);
  }
  for(let i=0;i<B.length;i++){const a=B.slice(),b=B.slice();a[i]+=eps;b[i]-=eps;
    const num=(linearSoftmaxBatch(W,a,X,Y).meanLoss-linearSoftmaxBatch(W,b,X,Y).meanLoss)/(2*eps);
    assert.ok(Math.abs(num-r.biasGradient[i])<1e-8);}
  const h=denseLayer([[1,2],[-1,0]],[0,1],[2,3],'relu');
  assert.deepEqual(h.preActivation,[8,-1]);assert.deepEqual(h.activation,[8,0]);
  const out=denseLayer([[.5,2],[-.5,1]],[0,1],h.activation);
  assert.deepEqual(out.activation,[4,-3]);assert.equal(stableSoftmax(out.activation).prediction,0);
});

test('strict stored-input cancellation and saturated gradient',()=>{
 const rel=(a,b)=>assert.ok(a!==0 && Math.abs(a/b-1)<3e-14,`${a} vs ${b}`);
 for(const xs of [[1e6,1e-12,-1e6],[1e6,-1e6,1e-12],[1e-12,1e6,-1e6],[1e-12,-1e6,1e6],[-1e6,1e6,1e-12],[-1e6,1e-12,1e6]]){
   const r=gaussianMeanLikelihood(xs,0,1e-6);rel(r.estimate,1e-12/3);rel(r.score,1);
 }
 rel(gaussianMeanLikelihood([1e6,-1e6],1e-12,1e-6).score,-2);
 rel(poissonMeanLikelihood([1,0,0],1/3).score,1.6653345369377348e-16);
 rel(denseLayer([[1000,1,-1000]],[0],[1e6,1e-8,1e6]).preActivation[0],1e-8);
 const a=denseLayer([[1+2**-27,1],[0,0]],[0,0],[1-2**-27,-1]);
 assert.equal(a.preActivation[0],-(2**-54));assert.equal(stableSoftmax(a.activation).prediction,1);
 rel(denseLayer([[1,1]],[1],[1e-12,-1]).activation[0],1e-12);
 for(const X of [[[1000],[1e-13],[-1000]],[[1e-13],[-1000],[1000]],[[-1000],[1000],[1e-13]]]){
   const r=linearSoftmaxBatch([[0],[0]],[0,0],X,[0,0,0]);
   rel(r.weightGradient[0][0],-1.6666666666666667e-14);rel(r.weightGradient[1][0],1.6666666666666667e-14);
 }
 for(const [gap,ref] of [[40,4.248354255291589e-18],[100,3.720075976020836e-44],[700,9.85967654375977e-305]]){
   for(const label of [0,1]){const z=label===0?[0,-gap]:[-gap,0];const r=softmaxCrossEntropy(z,label);
   rel(r.loss,ref);rel(r.gradient[label],-ref);rel(r.gradient[1-label],ref);}
 }
});
