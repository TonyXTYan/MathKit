import {test} from 'node:test';import assert from 'node:assert/strict';import {readFileSync} from 'node:fs';
import {complexSchmidt} from '../../js/linear-algebra/complex-schmidt.js';
const v=s=>s.split(',').map(Number),pair=a=>Array.from({length:a.length/2},(_,i)=>a.slice(2*i,2*i+2)),matrix=(s,n)=>{const a=pair(v(s));return Array.from({length:a.length/n},(_,i)=>a.slice(i*n,(i+1)*n));};
function close(a,b,t=5e-12){assert.equal(a.length,b.length);a.forEach((x,i)=>assert.ok(Math.abs(x-b[i])<=t*Math.max(1,Math.abs(b[i])),`${x} ≠ ${b[i]}`));}
test('independent exact Gram and high-precision Schmidt projector fixtures',()=>{
 for(let k=1;k<=3;k++)for(const line of readFileSync(new URL(`./complex-schmidt-fixtures-${k}.txt`,import.meta.url),'utf8').trim().split('\n')){
 const [n,w,ga,gb,t,d,disc,r,repeat,purity,prob,e,u,v0,v1,tr]=line.split('|'),A=matrix(w,+n),x=complexSchmidt(A);
 assert.deepEqual(x.gramA.flat(2).map(y=>y===0?0:y),v(ga));assert.deepEqual(x.gramB.flat(2).map(y=>y===0?0:y),v(gb));
 assert.equal(x.normSquared,+t);assert.equal(x.determinantNumerator,+d);assert.equal(x.minorSquareSum,+d);assert.equal(x.discriminant,+disc);assert.equal(x.rank,+r);assert.equal(x.repeatedSpectrum,repeat==='1');assert.equal(x.purity,purity);
 close(x.probabilities,v(prob));close([x.entropyNats],[+e]);close(x.left.flat(2),v(u));close(x.right[0].flat(),v(v0));if(v1==='-')assert.equal(x.right[1],null);else close(x.right[1].flat(),v(v1));close(x.rankOne.flat(2),v(tr));
 assert.ok(x.certificateValid&&x.fullResidualSquared<=1e-24&&Math.abs(x.rankOneResidualSquared-x.tailNormSquared)<=1e-12);
 // Full reconstruction is measured in original normalized amplitudes.
 close(x.reconstructed.flat(2),A.flat(2).map(z=>z/Math.sqrt(+t)));
 }
});
test('exact gauge ties and guarded domain',()=>{
 const bell=complexSchmidt([[[1,0],[0,0]],[[0,0],[0,1]]]);assert.deepEqual(bell.left.map(r=>r.map(z=>z.map(x=>x===0?0:x))),[[[1,0],[0,0]],[[0,0],[1,0]]]);assert.equal(bell.purity,'1/2');
 const product=complexSchmidt([[[1,2]],[[2,1]]]);assert.equal(product.rank,1);assert.equal(product.right[1],null);assert.ok(product.left[0][0][0]>0&&product.left[0][0][1]===0&&product.left[1][0][0]>0&&product.left[1][0][1]===0);
 for(const a of [[],[[]],[[[0,0]],[[0,0]]],[[[17,0]],[[1,1]]],[[[1.5,0]],[[1,1]]],[[1],[2]],[[[true,0]],[[1,0]]],Array(2),[[Array(2)],[[1,0]]]])assert.throws(()=>complexSchmidt(a));
});
