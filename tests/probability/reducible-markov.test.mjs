import {test} from 'node:test';import assert from 'node:assert/strict';import {readFileSync} from 'node:fs';
import {reducibleMarkov,absorbingWalk,exactMarkovPrefix} from '../../js/probability/reducible-markov.js';
const v=s=>s?s.split(','):[],ints=s=>v(s).map(Number),rows=s=>s?s.split(';').map(v):[];
test('65 independent exact Markov and prefix fixtures',()=>{
 for(const line of readFileSync(new URL('./reducible-markov-fixtures.txt',import.meta.url),'utf8').trim().split('\n')){
 const [w,m,k,c,t,b,h,e,a,p,g,d,ca,pa,l]=line.split('|'),W=rows(w).map(r=>r.map(Number)),M=ints(m),x=reducibleMarkov(W,M),y=exactMarkovPrefix(W,M,+k);
 assert.equal(x.classes.map(z=>z.states.join(',')+':'+(z.period??0)).join(';'),c);
 for(const [q,r] of [[x.transientStates,ints(t)],[x.stationaryBasis,rows(b)],[x.absorption,rows(h)],[x.expectedStepsToClosed,v(e)],[x.classWeights,v(a)],[x.stationaryMixture,v(p)],[y.distributions,rows(d)],[y.cesaroAverage,v(ca)],[y.postStepAverage,v(pa)]])assert.deepEqual(q,r);
 assert.equal(x.pointwiseConvergenceGuaranteed,g==='1');assert.equal(y.commonRowDenominator,l);assert.ok(x.certificateValid&&y.certificateValid);
 for(let i=0;i<W.length;i++)for(let j=0;j<W.length;j++){const path=x.paths[i][j];assert.equal(path!==null,x.reachability[i][j]);if(path!==null){assert.equal(path[0],i);assert.equal(path.at(-1),j);for(let z=1;z<path.length;z++)assert.ok(W[path[z-1]][path[z]]>0);}}
 }
});
test('walk, phase and domain',()=>{
 assert.deepEqual(absorbingWalk(6,2,1,1).classWeights,['30/31','1/31']);
 assert.deepEqual(absorbingWalk(6,2,1,1).expectedStepsToClosed,['0','78/31','141/31','174/31','147/31','0']);
 for(const w of [[],[[0]],[[17]],[[1.5]],[[true]],[[1,0]]])assert.throws(()=>reducibleMarkov(w));
 assert.throws(()=>exactMarkovPrefix([[1]],[1],9));
 assert.throws(()=>reducibleMarkov([[1]],[0]));
});
test('finite phase distinction and exact capacity',()=>{
 const lazy=[[0,1,0,3],[0,1,3,0],[0,3,1,0],[0,0,0,1]],m=[1,0,0,0];
 const z=reducibleMarkov(lazy,m);assert.ok(z.pointwiseConvergenceGuaranteed);
 const d=exactMarkovPrefix(lazy,m,8).distributions;
 for(let n=1;n<=8;n++){const q=d[n][1].split('/').map(BigInt),a=q[0],b=q[1]??1n;assert.equal((8n*a-b<0n?b-8n*a:8n*a-b)*2n**BigInt(n-1),b);}
 const w=[89,83,79,73,71,67].map(s=>Array.from({length:6},(_,i)=>Math.min(16,Math.max(0,s-16*i))));
 assert.throws(()=>exactMarkovPrefix(w,[1,1,1,1,1,1],8),/capacity/);
 assert.throws(()=>reducibleMarkov(Array(1)));assert.throws(()=>reducibleMarkov([[1]],Array(1)));
});
