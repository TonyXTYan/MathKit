import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {scalarLqrExact} from '../../js/analysis/index.js';
const enc=x=>Array.isArray(x)?x.map(v=>Array.isArray(v)?v.join('/'):String(v)+'/1').join(','):String(x)+'/1';
function fields(z){return [enc(z.horizon),enc(z.H.flat()),enc(z.g),...['P','D','K','optimalControls','optimalStates','candidateStates','lambda','gradient'].map(k=>enc(z[k])),...['optimalCost','candidateCost','gap'].map(k=>z[k].join('/')),enc(z.bellman),z.quadraticGap.join('/')];}
test('exact symbolic finite-horizon LQR and adjoint',()=>{for(const line of readFileSync(new URL('../fixtures/scalar-lqr.tsv',import.meta.url),'utf8').trim().split('\n')){const [a,u,...expected]=line.split('\t');assert.deepEqual(fields(scalarLqrExact(...a.split(',').map(Number),u.split(',').map(Number))),expected,line);}});
test('typed and capacity guards',()=>{for(const a of [[3,1,1,1,1,0,[0]],[1,1,-1,1,1,0,[0]],[1,1,1,0,1,0,[0]],[1,1,1,1,0,0,[0]],[1,1,1,1,1,9,[0]],[1,1,1,1,1,0,[]],[1,1,1,1,1,0,Array(1)],[1,1,1,1,1,0,[false]],[1,1,1,1,1,0,[9]],[-2,2,4,4,1,-8,[8,8,8,8]]])assert.throws(()=>scalarLqrExact(...a),RangeError);});
