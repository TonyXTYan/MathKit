import { test } from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {affineChartGeometry as G,affineChartTransition as T,affineExteriorForms as F} from '../../js/geometry/index.js';
const rows=obj=>Object.values(obj).map(a=>(Array.isArray(a)?a:[a]).join(','));
const funcs={G,T,F};
test('independent exact fixtures',()=>{
 const lines=readFileSync(new URL('../fixtures/affine-forms.txt',import.meta.url),'utf8').trim().split('\n');
 assert.equal(lines.length,150);
 for(const line of lines){const fields=line.split('|'),n=fields[0]==='G'?5:4;
  const inputs=fields.slice(1,n+1).map(a=>a.split(',').map(Number));assert.deepEqual(rows(funcs[fields[0]](...inputs)),fields.slice(n+1),line);}
});
test('singular, malformed and out of bounds chart inputs',()=>{
 const I=[1,0,0,1],z=[0,0],f=[0,0,0,0,1,0];
 for(const j of [[1,2,2,4],[0,0,0,0],[1,0,0,17],[1,0,0,NaN],[1,0,0,true],[1,0,0],Array(4)])assert.throws(()=>G(j,z,z,z,z),RangeError);
 assert.throws(()=>T(I,z,[1,2,2,4],z),RangeError);assert.throws(()=>F(I,z,f,[0]),RangeError);
 assert.deepEqual(rows(F([0,1,1,0],z,f,f)).slice(-2),['-1','-1']);
 assert.deepEqual(G([16,15,15,14],z,z,z,z).inverse,['-14','15','15','-16']);
});
