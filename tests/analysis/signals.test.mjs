import { test } from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {windowWeights,realSpectrum,aliasFrequency,lowPass,highPass,filterResponse,lockIn} from '@tonyxtyan/mathkit/analysis';
const near=(a,b)=>assert.ok(Math.abs(a-b)<=3e-12*Math.max(1,Math.abs(b)),`${a} != ${b}`);
const q=v=>[v.x,v.y,v.amplitude];
function evaluate(kind,args){
  if(kind==='spectrum'){
    const [window,fs,l,...x]=args, s=realSpectrum(x.map(Number),+fs,window,+l);
    near(s.bins.reduce((p,b)=>p+b.power,0),s.meanSquare);
    return [s.coherentGain,s.meanSquare,...s.bins.flatMap(b=>[b.frequency,b.x,b.y,b.amplitude,b.power])];
  }
  const a=args.map(Number);
  if(kind==='filter')return [...lowPass(a.slice(2),a[0],a[1]),...highPass(a.slice(2),a[0])];
  if(kind==='alias')return [aliasFrequency(...a)];
  if(kind==='response'){const r=filterResponse(...a);return [r.low.x,r.low.y,r.high.x,r.high.y,r.noiseGain];}
  if(kind==='lockin'){const r=lockIn(a.slice(3),...a.slice(0,3));return [...r.mixedX,...r.mixedY,...r.filtered.flatMap(q),...q(r.coherent)];}
  throw Error(kind);
}
test('independent symbolic spectra, filters and lock-in fixtures',()=>{
  for(const line of readFileSync(new URL('./signal-fixtures.txt',import.meta.url),'utf8').trim().split('\n')){
    const [kind,raw,expected]=line.split('|'), got=evaluate(kind,raw.split(',')), want=expected.split(',').map(Number);
    assert.equal(got.length,want.length);
    got.forEach((x,i)=>near(x,want[i]));
  }
});
test('coherent phase, amplitude, detuning and Hann calibration',()=>{
  const f=3/32, phase=.42, ref=-.30, samples=Array.from({length:32},(_,j)=>2.5*Math.cos(2*Math.PI*f*j+phase+ref));
  const result=lockIn(samples,f,ref,.2);
  near(result.coherent.amplitude,2.5);near(result.coherent.phase,phase);
  near(lockIn(samples,4/32,ref,.2).coherent.amplitude,0);
  const s=realSpectrum(samples,32,'hann');
  near(s.bins[3].amplitude,2.5);near(s.coherentGain,.5);
  const z=realSpectrum(samples,32,'hann',64);
  near(z.bins[6].amplitude,2.5);near(z.meanSquare,s.meanSquare);
  near(z.bins.reduce((p,b)=>p+b.power,0),z.meanSquare);
});
test('transfer response, impulse noise gain, settling and domain',()=>{
  const a=.2,f=.125, r=filterResponse(a,f);
  const x=Array.from({length:512},(_,j)=>Math.cos(2*Math.PI*f*j));
  const y=lowPass(x,a), j=x.length-1, t=2*Math.PI*f*j;
  near(y[j],r.low.x*Math.cos(t)-r.low.y*Math.sin(t));
  const impulse=lowPass([1,...Array(511).fill(0)],a);
  near(impulse.reduce((s,v)=>s+v*v,0),r.noiseGain);
  near(lowPass([2,2,2],.25,0)[2],2*(1-.75**3));
  assert.throws(()=>windowWeights(0),RangeError);
  assert.throws(()=>windowWeights(2,'other'),RangeError);
  assert.throws(()=>realSpectrum([1,2],8,'hann',1),RangeError);
  assert.throws(()=>realSpectrum([1],0),RangeError);
  assert.throws(()=>realSpectrum(Array(1),8),RangeError);
  assert.throws(()=>lowPass([1],0),RangeError);
  assert.throws(()=>lockIn([1],.6,0,.2),RangeError);
  assert.throws(()=>lockIn([1],.2,4,.2),RangeError);
  assert.throws(()=>aliasFrequency(Infinity,1),RangeError);
  assert.equal(aliasFrequency(-1e-100,1),-1e-100);
  assert.equal(aliasFrequency(-4,8),4);
  assert.throws(()=>aliasFrequency(2**31,1),RangeError);
  assert.throws(()=>filterResponse(1e-13,0),RangeError);
  assert.deepEqual(lowPass(new Float64Array([1,2]),1),[1,2]);
  assert.ok(realSpectrum([1e100,-1e100],8).bins.every(b=>Number.isFinite(b.power)));
});
test('finite independent white-noise ensemble matches variance gain',()=>{
  const n=10,a=.25;
  let mean=0,second=0;
  for(let mask=0;mask<2**n;mask++){
    const x=Array.from({length:n},(_,j)=>(mask>>j)&1 ? 1 : -1);
    const y=lowPass(x,a)[n-1];mean+=y;second+=y*y;
  }
  near(mean/2**n,0);
  near(second/2**n,filterResponse(a,0).noiseGain*(1-(1-a)**(2*n)));
});
