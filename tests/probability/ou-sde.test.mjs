import {test} from 'node:test';import assert from 'node:assert/strict';import {readFileSync} from 'node:fs';import * as P from '../../js/probability/index.js';
const rows=[1,2,3,4,5].flatMap(i=>readFileSync(new URL('../ou-reference-fixtures-'+i+'.tsv',import.meta.url),'utf8').trim().split('\n').filter(x=>!x.startsWith('#')).map(x=>x.split('\t')));
const ns=s=>s.split(',').map(x=>x==='null'?null:Number(x));
const near=(a,b,rel=false)=>{if(b===null){assert.equal(a,null);return;}assert.ok(a!==null&&Math.abs(a-b)<=2e-11*(rel?Math.max(1e-300,Math.abs(b)):Math.max(1,Math.abs(b))),a+' != '+b);};
const cmp=(a,b,rel=false)=>{assert.equal(a.length,b.length);a.forEach((x,i)=>near(x,b[i],rel));};
const co=a=>['h','decay','relaxation','c','v','s','integralVariance','covariance','conditionalVariance'].map(k=>a[k]);
const flatB=r=>[r.fine.increments,r.fine.path,[r.fine.quadraticVariation],r.coarse.increments,r.coarse.path,[r.coarse.quadraticVariation]];
const flatP=r=>[...flatB(r.brownian),r.fine.integrals,r.fine.exact,r.fine.euler,r.coarse.integrals,r.coarse.exact,r.coarse.euler];
function all(a,b){assert.equal(a.length,b.length);a.forEach((v,i)=>cmp(v,ns(b[i])));}
test('160 independent high precision seeded Brownian and OU references',()=>{for(const[t,...a] of rows){const b=a.map(Number);if(t==='C')cmp(co(P.ouCoefficients(b[0],b[1])),ns(a[2]),true);
 else if(t==='M'){let r=P.ouMoments(...b.slice(0,5));near(r.mean,b[5]);near(r.variance,b[6],true);}
 else if(t==='S'){let r=P.ouCoupledStep(...b.slice(0,7));const e=ns(a[7]);near(r.dw,e[0],true);near(r.integral,e[1],true);near(r.exact,e[2],e[2]!==0&&Math.abs(e[2])<1e-6);near(r.euler,e[3]);}
 else if(t==='B')all(flatB(P.brownianTrace(ns(a[0]),b[1],b[2])),a.slice(3));
 else if(t==='R'){let r=P.seededBrownian(...b.slice(0,4));assert.equal(r.seed,b[4]);cmp(r.normals,ns(a[5]));all(flatB(r),a.slice(6));}
 else if(t==='P'){let r=P.coupledOuPath(...b.slice(0,5),ns(a[6]),ns(a[7]),b[5]);all(flatP(r),a.slice(8));}
 else if(t==='T'){let r=P.seededOuPath(...b.slice(0,8));assert.equal(r.seed,b[8]);cmp(r.normals,ns(a[9]));cmp(r.bridges,ns(a[10]));all(flatP(r),a.slice(11));}
 else if(t==='E'){let r=P.ouEnsemble(...b.slice(0,7),ns(a[7]),b[8]);assert.equal(r.seed,b[9]);cmp([r.exactMean,r.exactVariance,r.sampleMean,r.sampleVariance,r.sampleMeanSe],ns(a[10]));let expected=ns(a[11]);r.levels.forEach((l,j)=>{let e=expected.slice(6*j,6*j+6);for(const [i,k] of ['block','dt','strongRmse','meanError','weakSe','rmseSe'].entries()){if(k==='rmseSe'&&e[i]===null&&l.strongRmse<2e-13&&l[k]!==null)assert.ok(l[k]<2e-13);else near(l[k],e[i]);}});}
 else if(t==='G'){let r=P.gbmDriftConversion(b[0],b[1],a[2]);cmp([r.itoDrift,r.stratonovichDrift,r.correction],ns(a[3]),true);}
}});
test('coupling, near-constant sample and squared error moments, replay and guards',()=>{
 const small=P.ouCoefficients(2**-40,2**-20);assert.ok(small.s>0&&small.conditionalVariance>0);const step=P.ouCoupledStep(0,2**-40,0,1,2**-20,0,1);assert.equal(step.dw,0);assert.ok(step.integral>0);near(step.exact,step.integral,true);
 const b=P.seededBrownian(42,16,1/16,4);assert.equal(b.fine.path.at(-1),b.coarse.path.at(-1));const b1=P.seededBrownian(42,8,1/16,2),b2=P.seededBrownian(b1.seed,8,1/16,2);assert.deepEqual([...b1.normals,...b2.normals],b.normals);assert.equal(b2.seed,b.seed);
 const r=P.seededOuPath(1,2,3,.5,1/16,42,16,4),p=P.seededOuPath(1,2,3,.5,1/16,42,8,2),q=P.seededOuPath(p.exactFinal,2,3,.5,1/16,p.seed,8,2);assert.deepEqual([...p.normals,...q.normals],r.normals);assert.deepEqual([...p.bridges,...q.bridges],r.bridges);assert.equal(q.seed,r.seed);assert.equal(q.exactFinal,r.exactFinal);near(r.coarseExactFinal,r.exactFinal);
 const large=P.seededOuPath(1e6,0,0,1000,1,1000,1,1);assert.ok(large.exactFinal>1e6);const next=P.seededOuPath(large.exactFinal,0,0,1000,1,large.seed,1,1),whole=P.seededOuPath(1e6,0,0,1000,1,1000,2,1);assert.equal(next.exactFinal,whole.exactFinal);assert.equal(next.seed,whole.seed);
 const v=P.ouEnsemble(1e6,0,0,1e-10,1,42,1,[1],32);near(v.sampleVariance,1.1790152152910665e-20,true);
 for(let [s,e] of [[1e-10,2.9822551779098574e-11],[1e-11,2.3464258260496857e-11]])near(P.ouEnsemble(1e6,1,0,s,1,153,2,[2],16).levels[0].rmseSe,e,true);
 for(const [x,n] of [[0.1,3],[1000000.0000000001,5],[1e99,3]])assert.equal(P.ouEnsemble(x,0,0,0,0,42,1,[1],n).sampleMean,x);
 const zero=P.ouEnsemble(2,0,3,0,0,42,4,[1,4],2);assert.equal(zero.sampleVariance,0);assert.equal(zero.levels[0].strongRmse,0);assert.equal(zero.levels[0].rmseSe,null);
 for(const [fn,args] of [[P.ouCoefficients,[-1,1]],[P.ouCoefficients,[1,2**-21]],[P.ouCoefficients,[2**-41,1]],[P.ouCoefficients,[64,2]],[P.ouCoupledStep,[0,1,0,1,.1,NaN,1]],[P.brownianTrace,[[1,2,3],1,2]],[P.brownianTrace,[Array(2),1,1]],[P.coupledOuPath,[0,1,0,1,.1,[1],[1,2],1]],[P.ouEnsemble,[0,1,0,1,.01,42,64,[1],512]],[P.ouEnsemble,[0,1,0,1,.01,42,4,[1,1],1]],[P.ouEnsemble,[0,1,0,1,.01,42,4,Array(1),1]],[P.ouMoments,[1e-200,1,0,1,1]],[P.gbmDriftConversion,[1,1,'bad']]])assert.throws(()=>fn(...args),RangeError);
});
