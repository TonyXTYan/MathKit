import {test} from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {multivariablePolynomialJet,polynomialDirectional,fieldJet,polynomialBoxIntegral,rectangleTheorems,boxTheorem,stokesRectangle} from '@tonyxtyan/mathkit/analysis';
import {gradient,hessian} from '@tonyxtyan/mathkit/numerical-analysis';
function evaluate(k,a){
  let j=0;
  const take=n=>{const r=a.slice(j,j+n);j+=n;return r;};
  const scalar=()=>a[j++];
  const poly=n=>Array.from({length:scalar()},()=>take(n+1));
  const field=n=>Array.from({length:n},()=>poly(n));
  const stokes=r=>[r.circulation,r.curlIntegral,...r.circulationEdges];
  if(k==='jet'){const n=scalar(),x=take(n),r=multivariablePolynomialJet(poly(n),x);return [r.value,...r.gradient,...r.hessian.flat()];}
  if(k==='direction'){const n=scalar(),x=take(n),d=take(n),r=polynomialDirectional(poly(n),x,d);return [r.derivative,r.tangent];}
  if(k==='field'){const n=scalar(),x=take(n),r=fieldJet(field(n),x);return [...r.value,...r.jacobian.flat(),r.divergence,...r.curl,r.determinant];}
  if(k==='integral'){const n=scalar(),lo=take(n),hi=take(n);return [polynomialBoxIntegral(poly(n),lo,hi)];}
  if(k==='rect'){const lo=take(2),hi=take(2),o=scalar(),r=rectangleTheorems(field(2),lo,hi,o);return [...stokes(r),r.flux,r.divergenceIntegral,...r.fluxEdges];}
  if(k==='box'){const lo=take(3),hi=take(3),o=scalar(),r=boxTheorem(field(3),lo,hi,o);return [r.flux,r.divergenceIntegral,...r.faceFlux];}
  if(k==='stokes'){const axis=scalar(),z=scalar(),lo=take(2),hi=take(2),o=scalar();return stokes(stokesRectangle(field(3),axis,z,lo,hi,o));}
  throw Error(k);
}
test('independent exact polynomial, vector field and oriented integral fixtures',()=>{
  for(const line of readFileSync(new URL('./fields-fixtures.txt',import.meta.url),'utf8').trim().split('\n')){
    const [k,raw,expected]=line.split('|');
    assert.deepEqual(evaluate(k,raw.split(',').map(Number)),expected.split(','),line);
  }
});
test('existing finite difference API agrees with exact polynomial jets',()=>{
  const p=[[2,2,1],[-3,0,2],[4,1,0],[1,0,0]],point=[2,-1];
  const f=([x,y])=>2*x*x*y-3*y*y+4*x+1;
  const exact=multivariablePolynomialJet(p,point),g=gradient(f,point),H=hessian(f,point);
  g.forEach((v,i)=>assert.ok(Math.abs(v-Number(exact.gradient[i]))<1e-6));
  H.forEach((r,i)=>r.forEach((v,j)=>assert.ok(Math.abs(v-Number(exact.hessian[i][j]))<1e-5)));
  assert.deepEqual(multivariablePolynomialJet([[1,2,0],[-1,0,2]],[0,0]),{value:'0',gradient:['0','0'],hessian:[['2','0'],['0','-2']]});
  assert.equal(polynomialBoxIntegral([[1,4,0]],[0,0],[1,1]),'1/5');
});
test('orientation, coordinate plane and invalid domains',()=>{
  const rot=[[[-1,0,1]],[[1,1,0]]],r=rectangleTheorems(rot,[0,0],[2,3]);
  assert.equal(r.circulation,'12');assert.equal(r.curlIntegral,'12');assert.equal(r.flux,'0');
  const reverse=rectangleTheorems(rot,[0,0],[2,3],-1);assert.equal(reverse.circulation,'-12');
  // F=(0,-z,y) has curl +2 x-hat; cyclic tangent axes are y,z.
  const f=[[],[[-1,0,0,1]],[[1,0,1,0]]];
  assert.equal(stokesRectangle(f,0,2,[0,0],[2,3]).circulation,'12');
  assert.equal(stokesRectangle(f,0,2,[0,0],[2,3],-1).curlIntegral,'-12');
  for(const bad of [()=>multivariablePolynomialJet([[1,1,4]],[0,0]),()=>multivariablePolynomialJet([[1,-1,0]],[0,0]),
    ()=>multivariablePolynomialJet([[1001,0,0]],[0,0]),()=>multivariablePolynomialJet([[1,0,0]],[101,0]),
    ()=>multivariablePolynomialJet(Array(65).fill([1,0,0]),[0,0]),()=>multivariablePolynomialJet([Array(3)],[0,0]),
    ()=>fieldJet([[]],[0,0]),()=>polynomialDirectional([], [0,0],[1,2,3]),
    ()=>rectangleTheorems(rot,[0,0],[0,2]),()=>rectangleTheorems(rot,[0,0],[1,1],0),
    ()=>stokesRectangle(f,3,0,[0,0],[1,1]),()=>stokesRectangle(f,0,101,[0,0],[1,1])])assert.throws(bad,RangeError);
});

test('multivariable jet can coexist with the reserved univariate export',async()=>{
  // A synthetic named univariate binding exercises star-export composition
  // without importing another unmerged draft or duplicating its algorithm.
  const url=s=>'data:text/javascript;base64,'+Buffer.from(s).toString('base64');
  const univariate=url('export const polynomialJet = () => "univariate";');
  const fields=new URL('../../js/analysis/fields.js',import.meta.url).href;
  const union=url(`export * from '${univariate}'; export * from '${fields}';`);
  const named=url(`export {polynomialJet,multivariablePolynomialJet} from '${union}';`);
  const both=await import(named);
  assert.equal(both.polynomialJet(),'univariate');
  assert.deepEqual(both.multivariablePolynomialJet([[1,2,0],[-1,0,2]],[0,0]),
    {value:'0',gradient:['0','0'],hessian:[['2','0'],['0','-2']]});
});
