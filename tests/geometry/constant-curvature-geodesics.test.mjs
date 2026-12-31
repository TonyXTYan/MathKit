import test from 'node:test';import assert from 'node:assert/strict';import {readFileSync} from 'node:fs';
import {sphereGeodesic,hyperbolicGeodesic} from '../../js/geometry/constant-curvature-geodesics.js';
const rows=readFileSync(new URL('../fixtures/constant-curvature-geodesics.tsv',import.meta.url),'utf8').trim().split('\n');
test('independent 100-digit embeddings',()=>{
 for(const row of rows){const [mode,a,ref]=row.split('|'),args=a.split(',').map(Number),expected=ref.split(',').map(Number),v=(mode==='s'?sphereGeodesic:hyperbolicGeodesic)(...args),actual=[v.startPosition,v.startTangent,v.startTransport,v.position,v.tangent,v.transverse,v.transport].flat();
 assert.equal(actual.length,expected.length);for(let i=0;i<actual.length;i++){assert.ok(Math.abs(actual[i]-expected[i])<=1e-12*Math.max(1,Math.abs(expected[i])),row);assert.ok(Math.abs(actual[i]-expected[i])<=v.errorIndicator,row);}
 assert.ok(v.maxResidual<=1e-8);assert.equal(v.curvature,(mode==='s'?1:-1)/(args[0]*args[0]));assert.equal(v.signedDistance,args[0]*args[4]);
 for(const [x,flags] of [[v.position,v.positionRelativeResolved],[v.tangent,v.tangentRelativeResolved],[v.transport,v.transportRelativeResolved]])assert.deepEqual(flags,x.map(q=>Math.abs(q)>1024*v.errorIndicator));
 }
});
test('cardinal, signed distance and finite guards',()=>{
 assert.deepEqual(sphereGeodesic(1,0,0,0,Math.PI/2,0).position,[0,0,1]);
 assert.deepEqual(hyperbolicGeodesic(1,2,0,0,-2,0).position,[1,0,0]);
 assert.deepEqual(hyperbolicGeodesic(1,1,0,.4,0,0).position,hyperbolicGeodesic(1,1,0,.4,0,0).startPosition);
 for(const f of [()=>sphereGeodesic(0,0,0,0,0,0),()=>sphereGeodesic(1,Math.PI,0,0,0,0),()=>sphereGeodesic(1,0,0,0,7,0),()=>sphereGeodesic(NaN,0,0,0,0,0),()=>sphereGeodesic(1e-50,0,0,0,3e-274,0),()=>sphereGeodesic(1e-50,0,0,0,-3e-274,0),()=>hyperbolicGeodesic(1,4,0,0,2,0),()=>hyperbolicGeodesic(1,-1,0,0,0,0)])assert.throws(f);
 const n=2**-1022;assert.equal(sphereGeodesic(1,0,0,0,n,0).signedDistance,n);assert.throws(()=>sphereGeodesic(1,0,0,0,n-Number.MIN_VALUE,0));
});
