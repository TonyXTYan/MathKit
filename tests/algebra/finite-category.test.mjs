import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {checkFiniteCategory as C,checkFiniteFunctor as F,checkFiniteNaturality as N,checkParallelPaths as P,checkFiniteProductCone as U} from '../../js/algebra/index.js';
const list=s=>s==='E'?[]:s.split(',').map(x=>x==='-'?null:Number(x));
const rows=s=>s==='E'?[]:s.split(';').map(list);
const csv=a=>a.map(x=>x===null?'-':String(x)).join(',')||'E';
const encodedRows=a=>a.map(csv).join(';')||'E';
const cat=s=>{const [n,a,i,c]=s.split('~');return {objectCount:Number(n),arrows:rows(a),identities:list(i),composition:rows(c)}};
const fm=s=>{const [o,a]=s.split('~');return {objects:list(o),arrows:list(a)}};
function sig(r){if(!r.valid)return 'bad:'+r.witness.kind+':'+csv(r.witness.indices);assert.equal(r.witness,null);if('isNaturalIsomorphism'in r)return 'ok:'+Number(r.isNaturalIsomorphism)+':'+(r.componentInverses===null?'-':csv(r.componentInverses));if('composite'in r)return 'ok:'+r.composite;if('mediators'in r)return 'ok:'+encodedRows(r.mediators);return 'ok';}
test('exact categorical and universal-property reference fixtures',()=>{
 for(const line of readFileSync(new URL('../fixtures/finite-category.txt',import.meta.url),'utf8').trim().split('\n')){
  const a=line.split('|'),c=cat(a[1]);let r;
  if(a[0]==='C')r=C(c);
  else if(a[0]==='F')r=F(c,cat(a[2]),fm(a[3]));
  else if(a[0]==='N')r=N(c,cat(a[2]),fm(a[3]),fm(a[4]),list(a[5]));
  else if(a[0]==='P')r=P(c,Number(a[2]),list(a[3]),list(a[4]));
  else if(a[0]==='U')r=U(c,...list(a[2]));
  else assert.fail(a[0]);
  assert.equal(sig(r),a.at(-1),line.slice(0,100));
 }
});
test('malformed input guards, bounds, exact zero cases',()=>{
 const c=cat('2~0,0;1,1;0,1~0,1~0,-,-;-,1,2;2,-,-'),e=cat('0~E~E~E'),f={objects:[0,1],arrows:[0,1,2]};
 assert.equal(sig(C(e)),'ok');assert.equal(sig(N(e,e,{objects:[],arrows:[]},{objects:[],arrows:[]},[])),'ok:1:E');
 assert.equal(sig(P(c,0,[],[0])),'ok:0');assert.equal(sig(U(c,0,1,0,0,2)),'ok:0,0,2,0');
 const max={objectCount:1,arrows:Array.from({length:32},()=>[0,0]),identities:[0],composition:Array.from({length:32},(_,g)=>Array.from({length:32},(_,f)=>(g+f)%32))};
 assert.equal(sig(C(max)),'ok');
 for(const bad of [()=>C(null),()=>C({...c,objectCount:9}),()=>C({...c,arrows:Array(3)}),()=>C({...c,composition:Array(3)}),()=>C({...c,identities:[0,3]}),()=>F(c,c,{objects:[0,2],arrows:[0,1,2]}),()=>N(c,c,f,f,Array(2)),()=>P(c,0,Array(65).fill(0),[]),()=>U(c,0,1,0,0,3)])assert.throws(bad);
});
