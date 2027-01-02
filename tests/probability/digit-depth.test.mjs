import {test} from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import * as D from '../../js/probability/index.js';
const rows=[1,2,3,4].flatMap(i=>readFileSync(new URL('../digit-depth-fixtures-'+i+'.tsv',import.meta.url),'utf8').trim().split('\n').filter(x=>!x.startsWith('#')).map(x=>x.split('\t')));
const ns=s=>s.split(',').map(Number);
const models=Object.fromEntries(['mlp','linear'].map(k=>[k,D.parseDigitModel(readFileSync(new URL('../../data/digits/'+k+'.tsv',import.meta.url),'utf8'))]));
function unpack(dims,v){const m=[];let j=0;for(let i=0;i<dims.length-1;i++){const weights=[],bias=[];for(let r=0;r<dims[i+1];r++){bias.push(v[j++]);weights.push(v.slice(j,j+dims[i]));j+=dims[i];}m.push({weights,bias});}assert.equal(j,v.length);return m;}
const flatten=m=>m.flatMap(l=>l.weights.flatMap((r,i)=>[l.bias[i],...r]));
const near=(a,b,tiny=false)=>assert.ok(Math.abs(a-b)<=Math.max(tiny?5e-323:2e-12,1e-10*Math.abs(b)),`${a} != ${b}`);
const compare=(a,b,tiny=false)=>{assert.equal(a.length,b.length);a.forEach((x,i)=>near(x,b[i],tiny));};
test('44 independent exact stored and high-precision digit references',()=>{for(const [t,...a] of rows){
 if(t==='F'){const f=D.digitForward(models[a[0]],ns(a[1]),a[2]==='-'?null:ns(a[2]));['preActivation','activation','usedActivation'].forEach((s,i)=>compare(f.layers.flatMap(l=>l[s]),ns(a[3+i])));compare(f.logits,ns(a[6]));compare(f.probabilities,ns(a[7]),true);compare(f.logProbabilities,ns(a[8]));assert.equal(f.prediction,+a[9]);}
 else{const dims=ns(a[0]),m=unpack(dims,ns(a[1])),x=a[2].split(';').map(ns),y=ns(a[3]),g=D.digitBatchGradient(m,x,y),tiny=+a[5]<1e-15&&+a[5]>0;compare(flatten(g.gradients),ns(a[4]),tiny);near(g.meanLoss,+a[5],tiny);assert.equal(g.correct,+a[6]);assert.equal(g.kinks,+a[7]);assert.equal(g.count,x.length);}
}});
test('conditional gradient finite difference, selected contributions and safe copied update',()=>{const m=[{weights:[[.5,.25],[-.1,.4]],bias:[.25,-.7]},{weights:[[.3,-.4],[-.5,.1]],bias:[.2,.1]}],x=[[.5,.75],[.125,1]],labels=[0,1],g=D.digitBatchGradient(m,x,labels);const loss=q=>D.digitBatchGradient(q,x,labels).meanLoss;assert.equal(g.kinks,0);
 for(let l=0;l<m.length;l++)for(let i=0;i<m[l].weights.length;i++)for(let j=-1;j<m[l].weights[i].length;j++){const p=D.digitModel(m),q=D.digitModel(m),eps=1e-5;if(j===-1){p[l].bias[i]+=eps;q[l].bias[i]-=eps;}else{p[l].weights[i][j]+=eps;q[l].weights[i][j]-=eps;}const a=(loss(p)-loss(q))/(2*eps),b=j===-1?g.gradients[l].bias[i]:g.gradients[l].weights[i][j];assert.ok(Math.abs(a-b)<2e-9);}
 const was=structuredClone([m,x,labels]),update=D.digitGradientStep(m,x,labels,.02);assert.ok(loss(update.model)<g.meanLoss);assert.deepEqual([m,x,labels],was);
 const real=models.mlp,input=Array.from({length:64},(_,i)=>i%17/16),orig=D.digitForward(real,input),over=D.digitForward(real,input,[19,2.25]);assert.equal(over.layers[0].usedActivation[19],2.25);assert.deepEqual(over.layers[0].activation,orig.layers[0].activation);assert.notDeepEqual(over.logits,orig.logits);const c=D.digitContributions(real,input,1,0,[19,2.25]);assert.equal(c.preActivation,over.logits[0]);near(c.products.reduce((a,b)=>a+b,c.bias),c.preActivation);assert.equal(D.digitForward(real,input).logits[0],orig.logits[0]);
 const cancellation=[{weights:[[1,2**-54,-1],[0,0,0]],bias:[0,0]}];assert.equal(D.digitForward(cancellation,[1,1,1]).logits[0],2**-54);
});
test('editor immutable baseline, bounded undo/redo and validation',()=>{const m=models.mlp,e=new D.DigitEditor(m),x=e.model;x[0].weights[0][0]=20;assert.deepEqual(e.model,m);const orig=e.baseline;assert.equal(e.edit(0,19,63,2),true);assert.equal(e.edit(1,9,null,-2),true);const edited=e.model;assert.equal(e.resetLayer(0),true);assert.deepEqual(e.model[0],m[0]);assert.notDeepEqual(e.model[1],m[1]);assert.ok(e.undo());assert.deepEqual(e.model,edited);assert.ok(e.redo());assert.ok(e.resetAll());assert.deepEqual(e.model,orig);assert.ok(e.undo());assert.ok(e.edit(0,0,0,5));assert.equal(e.canRedo,false);assert.equal(e.edit(0,0,0,5),false);assert.throws(()=>e.edit(0,0,0,21));const cap=new D.DigitEditor(m);for(let i=0;i<40;i++)cap.edit(0,0,0,i%2?1:2);let n=0;while(cap.undo())n++;assert.equal(n,32);assert.deepEqual(D.normalizeDigitPixels(Array(64).fill(16)),Array(64).fill(1));
 for(const bad of [Array(1),[{weights:Array(2),bias:[0,0]}],[{weights:[[0],[0,1]],bias:[0,0]}],[{weights:[[NaN],[0]],bias:[0,0]}]])assert.throws(()=>D.digitModel(bad),RangeError);
 assert.throws(()=>new D.DigitEditor(Array(1)),RangeError);assert.throws(()=>D.digitBatchGradient(m,Array(1),[0]),RangeError);assert.throws(()=>D.digitForward(m,Array(64)),RangeError);assert.throws(()=>D.digitForward(m,Array(64).fill(1),[20,0]));assert.throws(()=>D.digitForward(models.linear,Array(64).fill(1),[0,1]));assert.throws(()=>D.normalizeDigitPixels(Array(64).fill(1.5)));assert.throws(()=>D.parseDigitModel('2\t2\n0.000000000000\tbad'));
});
