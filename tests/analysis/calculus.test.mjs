import test from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { polynomialValue, polynomialJet, derivativeCoefficients, antiderivativeCoefficients,
  polynomialIntegral } from '../../js/analysis/index.js';
import { newtonCoefficients, evaluateNewton, trapezoid, simpson } from '../../js/numerical-analysis/index.js';

const rows = readFileSync(new URL('../calculus-fixtures.tsv', import.meta.url),'utf8').trim().split('\n')
  .filter(line => line && !line.startsWith('#')).map(line=>line.split('\t'));
const list = s => s.split(',').map(Number);
function near(a,b) { assert.ok(Math.abs(a-b) <= 1e-12*Math.max(1,Math.abs(b)), `${a} != ${b}`); }
function vectorNear(a,b) { assert.equal(a.length,b.length); a.forEach((v,i)=>near(v,b[i])); }

test('shared exact-reference polynomial, interpolation and quadrature fixtures',()=>{
  for (const [kind,...r] of rows) {
    if (kind === 'poly') {
      const [cs,t,a,b,v,d,e,q] = r;
      const c=list(cs), x=Number(t), jet=polynomialJet(c,x);
      vectorNear([jet.value,jet.first,jet.second],[v,d,e].map(Number));
      near(polynomialValue(c,x),Number(v));
      near(polynomialValue(derivativeCoefficients(c),x),Number(d));
      near(polynomialValue(derivativeCoefficients(derivativeCoefficients(c)),x),Number(e));
      vectorNear(derivativeCoefficients(antiderivativeCoefficients(c)),c);
      near(polynomialIntegral(c,Number(a),Number(b)),Number(q));
      near(polynomialIntegral(c,Number(b),Number(a)),-Number(q));
    } else if (kind === 'interp') {
      const [ns,ys,t,cs,p]=r, x=list(ns),y=list(ys),c=newtonCoefficients(x,y);
      vectorNear(c,list(cs)); near(evaluateNewton(x,c,Number(t)),Number(p));
      x.forEach((z,i)=>near(evaluateNewton(x,c,z),y[i]));
    } else if (kind === 'quad') {
      const [cs,a,b,n,tr,si]=r,c=list(cs), f=x=>polynomialValue(c,x);
      near(trapezoid(f,Number(a),Number(b),Number(n)),Number(tr));
      near(simpson(f,Number(a),Number(b),Number(n)),Number(si));
    } else assert.fail(kind);
  }
});

test('quadratic and quartic refinement characteristics; orientations and endpoints',()=>{
  const e1=trapezoid(x=>x*x,0,1,8)-1/3, e2=trapezoid(x=>x*x,0,1,16)-1/3;
  near(e1/e2,4);
  const s1=simpson(x=>x**4,0,1,8)-1/5, s2=simpson(x=>x**4,0,1,16)-1/5;
  near(s1/s2,16);
  near(polynomialIntegral([1],1e16,1e16+2),2); // primitive endpoint subtraction cancels.
  assert.deepEqual(derivativeCoefficients([2]),[0]);
  assert.equal(trapezoid(()=>assert.fail('zero width sampled'),3,3,1),0);
  assert.equal(simpson(()=>assert.fail('zero width sampled'),3,3,2),0);
  const seen=[]; simpson(x=>{seen.push(x);return 2;},-1,1,4);
  assert.deepEqual(seen,[-1,-0.5,0,0.5,1]);
  near(trapezoid(()=>1e308,0,0.1,100),1e307); // weighted average avoids unscaled sum overflow.
});

test('reject sparse, malformed, nonfinite, collapsed-grid and overflowing operations',()=>{
  for (const a of [[],[NaN],[,1],[Infinity],['1']]) {
    assert.throws(()=>polynomialJet(a,1),RangeError);
    assert.throws(()=>polynomialIntegral(a,0,1),RangeError);
  }
  assert.throws(()=>polynomialValue([1e308,1e308],2),RangeError);
  assert.throws(()=>polynomialIntegral([1],-1e308,1e308),RangeError);
  assert.throws(()=>polynomialJet([1],NaN),RangeError);
  assert.throws(()=>newtonCoefficients([0,-0],[1,2]),RangeError);
  assert.throws(()=>newtonCoefficients([0],[1,2]),RangeError);
  assert.throws(()=>newtonCoefficients([-1e308,1e308],[1,2]),RangeError);
  assert.throws(()=>evaluateNewton([0,1],[1],0),RangeError);
  for (const n of [0,1,1.5,1000001]) assert.throws(()=>simpson(x=>x,0,1,n),RangeError);
  assert.throws(()=>trapezoid(x=>x,1e16,1e16+2,2),RangeError);
  assert.throws(()=>trapezoid(()=>Infinity,0,1,1),RangeError);
  assert.throws(()=>simpson(()=>1e308,0,2,2),RangeError);
});

test('reject materially unequal rounded grids and under-resolved scale conversions',()=>{
  const a=1e16, b=a+6; // ideal middle offset 3; binary64 rounds it to 4.
  for (const rule of [trapezoid,simpson]) {
    assert.throws(()=>rule(x=>x-a,a,b,2),/materially unequal/);
    assert.throws(()=>rule(x=>x-a,b,a,2),/materially unequal/);
    assert.throws(()=>rule(()=>Number.MIN_VALUE,0,1e308,8),/Weighted quadrature term/);
    assert.throws(()=>rule(()=>2**-1022,1e308,0,8),/Weighted quadrature term/);
    near(rule(x=>1+x,0,1,10000),1.5); // ordinary decimal spacing still usable.
    near(rule(x=>1+x,1,0,10000),-1.5);
    assert.equal(rule(()=>0,0,1e308,8),0);
  }
  for (const v of [Number.MIN_VALUE,3*Number.MIN_VALUE,-Number.MIN_VALUE,-3*Number.MIN_VALUE]) {
    assert.throws(()=>antiderivativeCoefficients([0,v]),/Primitive coefficient/);
    assert.throws(()=>polynomialIntegral([0,v],0,1e162),/Primitive coefficient/);
    assert.throws(()=>polynomialIntegral([0,v],1e162,0),/Primitive coefficient/);
  }
  // Divisor one, the exact zero coefficient, and zero width need no lossy normalisation.
  assert.deepEqual(antiderivativeCoefficients([Number.MIN_VALUE,0]),[0,Number.MIN_VALUE,0]);
  assert.equal(polynomialIntegral([0,Number.MIN_VALUE],1,1),0);
});
