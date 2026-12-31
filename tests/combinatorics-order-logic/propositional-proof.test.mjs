import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {checkPropositionalProof as C,propositionalCounterexample as B} from '../../js/combinatorics-order-logic/index.js';
const ft={F:'false',C:'and',D:'or',I:'imp'},pt={II:'impI',IE:'impE',AI:'andI',AL:'andL',AR:'andR',OL:'orL',OR:'orR',OE:'orE',FE:'falseE'};
function parse(s,mode){const a=s.split(',');let i=0;
 function f(){const t=a[i++];if(t[0]==='A')return ['atom',Number(t.slice(1))];if(t==='F')return ['false'];return [ft[t],f(),f()];}
 function p(){const t=a[i++];if(t[0]==='H')return ['assume',Number(t.slice(1))];if(['II','OR','FE'].includes(t))return [pt[t],f(),p()];if(t==='OL')return [pt[t],p(),f()];if(['AL','AR'].includes(t))return [pt[t],p()];if(t==='OE')return [pt[t],p(),p(),p()];return [pt[t],p(),p()];}
 const r=mode==='f'?f():p();assert.equal(i,a.length);return r;}
const ctx=s=>s==='E'?[]:s.split(';').map(x=>parse(x,'f'));
const fc=f=>f===null?'-':f[0]==='atom'?'A'+f[1]:f[0]==='false'?'F':({and:'C',or:'D',imp:'I'})[f[0]]+','+fc(f[1])+','+fc(f[2]);
const path=p=>p.join('.')||'E';
const sig=r=>r.valid?'ok':'bad:'+r.witness.kind+':'+path(r.witness.path)+':'+fc(r.witness.expected)+':'+fc(r.witness.actual);
const steps=r=>r.steps.map(s=>path(s.path)+'/'+s.rule+'/'+s.contextDepth+'/'+fc(s.formula)).join(';')||'E';
test('independent inference and full fixed Boolean valuation references',()=>{
 for(const line of readFileSync(new URL('../fixtures/propositional-proof.txt',import.meta.url),'utf8').trim().split('\n')){
  const a=line.split('|'),h=ctx(a[1]),g=parse(a[2],'f');
  if(a[0]==='P'){const r=C(h,g,parse(a[3],'p'));assert.equal(sig(r),a[4]);assert.equal(steps(r),a[5]);assert.equal(r.lean===null?'-':r.lean,a[6]);}
  else{const r=B(h,g),mask=r.counterexample===null?'-':String(r.counterexample.reduce((s,b,i)=>s+(b?1<<i:0),0));assert.equal(mask,a[3]);assert.equal(r.testedAssignments,Number(a[4]));assert.equal(r.classicallyValid,mask==='-');}
 }
});
test('malformed, resource and code-injection guards',()=>{
 const p=['atom',0],q=['atom',1];let invoked=false;const getter=['atom',0];Object.defineProperty(getter,1,{get(){invoked=true;return 0;}});
 for(const bad of [()=>C([],p,['eval','danger']),()=>C([],['atom',8],['assume',0]),()=>C([],['atom','0; sorry'],['assume',0]),()=>C([],p,['assume',48]),()=>C(Array(17).fill(p),p,['assume',0]),()=>C([],getter,['assume',0]),()=>C([],p,Array(2)),()=>C([],p,['impI',p,['assume',0],q])])assert.throws(bad);
 assert.equal(invoked,false);
 let f=p;for(let i=0;i<34;i++)f=['imp',p,f];assert.throws(()=>B([],f));
 const excluded=['or',p,['imp',p,['false']]];assert.equal(B([],excluded).classicallyValid,true);assert.equal(C([],excluded,['orL',['assume',0],excluded[2]]).valid,false);
 assert.equal(C([p,q],p,['assume',0]).valid,true);
});
