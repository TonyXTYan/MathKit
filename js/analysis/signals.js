// Bounded real sampled signals. Reuse the existing complex DFT convention.
import { fourierCoefficients } from './fourier.js';

const MAX_SAMPLES = 2048;
const MAX_VALUE = 1e100;
const TAU = 2 * Math.PI;

function bounded(x, min, max, label) {
  if (!Number.isFinite(x) || x < min || x > max) throw new RangeError(label);
  return x;
}
function data(values) {
  if (!(Array.isArray(values) || values instanceof Float64Array) ||
      values.length < 1 || values.length > MAX_SAMPLES) {
    throw new RangeError('Expected 1–2048 real samples');
  }
  return Array.from(values, x => bounded(x, -MAX_VALUE, MAX_VALUE, 'Expected bounded finite samples'));
}
function rate(fs) { return bounded(fs, 1e-100, 1e100, 'Expected sample rate in [1e-100, 1e100]'); }
function cycle(f) { return bounded(f, -0.5, 0.5, 'Expected cycles/sample in [-0.5, 0.5]'); }
function smoothing(alpha) { return bounded(alpha, 1e-12, 1, 'Expected alpha in [1e-12,1]'); }
function size(n) {
  if (!Number.isInteger(n) || n < 1 || n > MAX_SAMPLES) throw new RangeError('Expected integer length 1–2048');
  return n;
}
function sum(a) { return a.reduce((s,v) => s+v, 0); }

/** Periodic Hann (not symmetric endpoint-included Hann) or rectangular window. */
export function windowWeights(n, kind = 'rectangular') {
  size(n);
  if (kind !== 'rectangular' && kind !== 'hann') throw new RangeError('Unknown window');
  return Array.from({length:n}, (_,j) => kind==='rectangular'||n===1 ? 1 : Math.sin(Math.PI*j/n)**2);
}

/** One-sided real spectrum; power sums to the original-length mean-square of the windowed data.
 * Complex coefficients retain the existing DFT's 1/FFT-length scaling. */
export function realSpectrum(samples, sampleRate, kind = 'rectangular', fftLength = samples?.length) {
  const values = data(samples), fs = rate(sampleRate), n = values.length, length = size(fftLength);
  if (length < n) throw new RangeError('FFT length must not truncate samples');
  const weights = windowWeights(n,kind), totalWeight = sum(weights);
  const padded = Array.from({length}, (_,j) => ({x:j<n ? values[j]*weights[j] : 0,y:0}));
  const terms = fourierCoefficients(padded);
  const bins = terms.slice(0, Math.floor(length/2)+1).map(({k,x,y}) => {
    const factor = k===0 || (length%2===0 && k===length/2) ? 1 : 2;
    return {frequency:k/length*fs, x, y,
      amplitude:factor*Math.hypot(x,y)*length/totalWeight,
      power:factor*(x*x+y*y)*length/n};
  });
  return {coherentGain:totalWeight/n, meanSquare:sum(padded.map(p=>p.x*p.x))/n,bins};
}

/** Fold into (-fs/2,fs/2], preserving the sign away from Nyquist. */
export function aliasFrequency(frequency, sampleRate) {
  const fs = rate(sampleRate);
  if (!Number.isFinite(frequency) || Math.abs(frequency/fs)>2**30) throw new RangeError('Frequency/rate ratio out of bounds');
  let f = frequency % fs;
  if (f <= -fs/2) f += fs;
  else if (f > fs/2) f -= fs;
  return f===0 ? 0 : f;
}

/** Causal single-pole smoother. The supplied initial value is the state before sample zero. */
export function lowPass(samples, alpha, initial = 0) {
  const values=data(samples), a=smoothing(alpha);
  let y=bounded(initial,-MAX_VALUE,MAX_VALUE,'Expected bounded finite initial state');
  return values.map(x => { y=(1-a)*y+a*x; return y; });
}

/** Exact discrete complement of the same smoother at zero initial state. */
export function highPass(samples, alpha) {
  const values=data(samples), smoothed=lowPass(values,alpha);
  return values.map((v,i)=>v-smoothed[i]);
}

/** Complex steady-state response H(z)=alpha/[1-(1-alpha) z^-1] and high-pass complement.
 * frequency is in cycles per sample. noiseGain is variance gain for white zero-mean independent noise. */
export function filterResponse(alpha, frequency) {
  const a=smoothing(alpha), f=cycle(frequency), angle=TAU*f, p=1-a;
  const re=a+2*p*Math.sin(angle/2)**2, im=p*Math.sin(angle), norm=re*re+im*im;
  const x=a*re/norm,y=-a*im/norm;
  return {low:{x,y},high:{x:1-x,y:-y},noiseGain:a/(2-a)};
}

function quadrature(x,y) {
  return {x,y,amplitude:Math.hypot(x,y),phase:(x===0&&y===0)?0:Math.atan2(y,x)};
}

/** For x=A cos(2π f j+referencePhase+φ), X=2x cos θ and Y=-2x sin θ.
 * Coherent integer-period means give (A cos φ,A sin φ), except DC/Nyquist. */
export function lockIn(samples, frequency, referencePhase, alpha) {
  const values=data(samples), f=cycle(frequency), phase=bounded(referencePhase,-Math.PI,Math.PI,'Expected reference phase in [-pi,pi]');
  const a=smoothing(alpha);
  const mx=values.map((x,j)=>2*x*Math.cos(TAU*f*j+phase));
  const my=values.map((x,j)=>-2*x*Math.sin(TAU*f*j+phase));
  // Mixer may exceed the input bound, so use the same convex recurrence internally.
  const smooth=xs=>{let y=0;return xs.map(x=>{y=(1-a)*y+a*x;return y;});};
  const xs=smooth(mx), ys=smooth(my);
  return {mixedX:mx,mixedY:my,filtered:xs.map((x,i)=>quadrature(x,ys[i])),
    coherent:quadrature(sum(mx)/values.length,sum(my)/values.length)};
}
