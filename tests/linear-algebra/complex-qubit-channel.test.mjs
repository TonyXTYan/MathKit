import {test} from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {qubitChannelExact as channel} from '../../js/linear-algebra/complex-qubit-channel.js';
const parse=x=>x.split(';').map(r=>r.split(',').map(z=>z.split(':').map(Number))),row=r=>r.map(z=>z.join(':')).join(','),mat=a=>a.map(row).join(';'),mats=a=>a.map(mat).join('!'),par=x=>x===null?'-':x?'1':'0';
const state=q=>q===null?['-']:[mat(q.inputNumerator),q.inputDenominator,mats(q.krausFactors),mat(q.outputNumerator),q.outputDenominator,mat(q.choiActionNumerator),par(q.realParentParity)];
const fid=q=>[q.overlap,q.determinantProduct,par(q.exactZero),par(q.exactOne)];
const encode=q=>[mat(q.completeness),mat(q.choiColumns),mat(q.choiNumerator),q.choiDenominator,mat(q.choiTraceOutNumerator),...state(q.first),...state(q.second),...(q.fidelity===null?['-']:[...fid(q.fidelity.input),...fid(q.fidelity.output)])].join('|');
function value(x){const [n,d=1]=x.split('/').map(Number);return n/d;}
test('98 independent exact complex channel/Choi and fidelity radical fixtures',()=>{
 const lines=readFileSync(new URL('../fixtures/complex-qubit-channel.tsv',import.meta.url),'utf8').trim().split('\n');assert.equal(lines.length,98);
 for(let l of lines){const [s,a,k,b,e]=l.split('\t'),q=channel(parse(a),k.split('!').map(parse),+s,b==='-'?null:parse(b));assert.equal(encode(q),e);
  if(q.fidelity)for(let v of Object.values(q.fidelity)){assert.ok(Math.abs(v.squaredFidelity-(value(v.overlap)+2*Math.sqrt(value(v.determinantProduct))))<1e-14);assert.ok(v.squaredFidelity>=0&&v.squaredFidelity<=1+2*Number.EPSILON);}
 }
});
test('phase, exact fidelity endpoints, non-TP/zero/shape guards',()=>{
 const p=parse('1:0;0:0'),q=parse('0:0;1:0'),i=parse('1:0,0:0;0:0,1:0'),ph=parse('1:0,0:0;0:0,0:1'),reset=['1:0,0:0;0:0,0:0','0:0,1:0;0:0,0:0'].map(parse);
 const f=channel(p,reset,1,q).fidelity;assert.equal(f.input.exactZero,true);assert.equal(f.output.exactOne,true);
 assert.equal(channel(parse('1:0;1:0'),[ph],1).first.outputNumerator[0][1][1],-1);
 for(const args of [[[],[i],1],[parse('0:0;0:0'),[i],1],[p,[],1],[p,[i],2],[p,[i],0],[p,[i],401],[p,[i],1,[]],[p,[i],1,parse('0:0;0:0')],[[[[true,0]],[[0,0]]],[i],1],[[[[6,0]],[[0,0]]],[i],1],[p,Array(1),1],[Array(2),[i],1],[p,[i,i,i,i,i],5]])assert.throws(()=>channel(...args),RangeError);
});
