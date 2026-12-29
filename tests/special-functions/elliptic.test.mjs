import assert from 'node:assert/strict';
import test from 'node:test';
import { ellipticE, ellipticK, ellipticKFromComplement } from '@tonyxtyan/mathkit/special-functions';

function near(actual, expected, relativeTolerance) {
  assert.ok(Math.abs(actual - expected) <= relativeTolerance * Math.abs(expected),
    `expected ${expected}, got ${actual}`);
}

test('the integrands are constant at zero modulus and reduce to sec θ and cos θ at unit modulus', () => {
  assert.equal(ellipticK(0), Math.PI / 2);
  assert.equal(ellipticE(0), Math.PI / 2);
  assert.equal(ellipticKFromComplement(1), Math.PI / 2);
  assert.equal(ellipticKFromComplement(0), Infinity);
  for (const k of [-1, 1]) {
    assert.equal(ellipticK(k), Infinity);
    assert.equal(ellipticE(k), 1);
  }
});

test('both signs of the modulus agree with midpoint quadrature of the defining integrals', () => {
  const count = 1024;
  const h = Math.PI / (2 * count);
  for (const k of [0.125, 0.5, 0.9, 0.99, 0.999]) {
    let first = 0;
    let second = 0;
    for (let i = 0; i < count; i++) {
      const root = Math.sqrt(1 - (k * Math.sin((i + 0.5) * h)) ** 2);
      first += 1 / root;
      second += root;
    }
    for (const modulus of [k, -k]) {
      near(ellipticK(modulus), h * first, 1e-14);
      near(ellipticE(modulus), h * second, 1e-14);
    }
    near(ellipticKFromComplement(Math.sqrt(1 - k * k)), h * first, 1e-14);
  }
});

test('the last digits of k matter near the logarithmic singularity', () => {
  // DLMF §19.12 expansions in r = k′² through first order. Here r² log(4/k′) < 5e−17.
  for (const delta of [2 ** -30, 2 ** -40, 2 ** -53]) {
    const k = 1 - delta;
    const r = 2 * delta - delta ** 2;
    const log = Math.log(4 / Math.sqrt(r));
    near(ellipticK(k), log + r * (log - 1) / 4, 3e-15);
    near(ellipticE(k), 1 + r * (log - 0.5) / 2, 3e-15);
  }
});

test('a positive complement gives a finite result even when k rounds to one', () => {
  for (const kPrime of [1e-12, 1e-120, 1e-300, Number.MIN_VALUE]) {
    // The first correction to log(4/k′) is below 1e−23 for these inputs.
    near(ellipticKFromComplement(kPrime), Math.log(4) - Math.log(kPrime), 2e-15);
  }
});

test('invalid moduli are refused without coercion', () => {
  for (const f of [ellipticK, ellipticE, ellipticKFromComplement]) {
    for (const x of [1 + Number.EPSILON, -1 - Number.EPSILON, Infinity, -Infinity, NaN, '0', null, undefined]) {
      assert.throws(() => f(x), RangeError);
    }
  }
  assert.throws(() => ellipticKFromComplement(-Number.MIN_VALUE), RangeError);
});
