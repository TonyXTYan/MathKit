import {test} from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync,readdirSync} from 'node:fs';
import {stft,inverseStft,frameWindow,linearConvolution,circularConvolution} from '../../js/analysis/time-frequency.js';
const arr=s=>s.split(',').map(Number), sc=v=>Math.max(...v.map(Math.abs))||1;
const close=(a,b,s,tol=3e-10)=>{assert.equal(a.length,b.length);a.forEach((v,i)=>assert.ok(Math.abs(v-b[i])<=tol*s+Number.MIN_VALUE,`${v} vs ${b[i]} scale ${s}`));};
test('independent time-frequency and convolution fixtures',()=>{
 for(const f of readdirSync('tests/fixtures').filter(v=>v.startsWith('time-frequency-')))for(const line of readFileSync('tests/fixtures/'+f,'utf8').trimEnd().split('\n')){
  const x=line.split('|');
  if(x[0]==='C'){const a=arr(x[2]),b=arr(x[3]),r=x[1]==='1'?circularConvolution(a,b):linearConvolution(a,b);close(r.samples,arr(x[4]),sc(a)*sc(b));continue;}
  const a=arr(x[1]),L=+x[2],hop=+x[3],F=+x[4],fs=+x[5],kind=x[6],boundary=x[7],center=x[8]==='1',ok=x[9]==='1';
  const g=stft(a,L,hop,F,fs,kind,boundary,center);assert.deepEqual(g.starts,arr(x[10]));close(g.frames.flat(2),arr(x[11]),sc(a));
  const power=arr(x[12]),density=arr(x[13]);close(g.power.flat(),power,sc(power));close(g.density.flat(),density,sc(density));
  for(const frame of g.frames)for(let k=0;k<F;k++){const r=frame[(F-k)%F];assert.ok(frame[k][0]===r[0]&&frame[k][1]===-r[1]);}
  if(ok){const inv=inverseStft(g.frames,a.length,L,hop,F,fs,kind,boundary,center);close(inv.samples,a,sc(a));close(inv.coverage,arr(x[14]),sc(arr(x[14])));}else assert.throws(()=>inverseStft(g.frames,a.length,L,hop,F,fs,kind,boundary,center),/coverage/);
 }
});
test('STFT units, cardinal bins, coverage, aliases and convolution cancellation',()=>{
 const tm=stft([1,2,3,4,5],4,2,8,10);assert.deepEqual(tm.starts,[-2,0,2]);close(tm.times,[-.05,.15,.35],1);close(tm.frequencyHz,[0,1.25,2.5,3.75,5],5);
 const s=stft([1,-1,1,-1],4,4,4,16,'rectangular','valid',false);
 assert.deepEqual(s.frames[0],[[0,0],[0,0],[1,0],[0,-0]]);close(s.power[0],[0,0,1],1);close(s.density[0],[0,0,.25],1);assert.deepEqual(s.frequencyHz,[0,4,8]);
 const one=stft([1e-150],1,1,4096,1e-12,'rectangular');close([one.density[0][0]],[1e-288],1e-288);close(inverseStft(one.frames,1,1,1,4096,1e-12,'rectangular').samples,[1e-150],1e-150);
 const x=Array.from({length:8},(_,j)=>Math.cos(2*Math.PI*2*j/8+.3));
 const a=stft(x,8,8,8,8,'rectangular','valid',false),b=stft(x,8,8,16,8,'rectangular','valid',false);
 close(a.frames[0].flat().map(v=>v*8),b.frames[0].filter((_,i)=>i%2===0).flat().map(v=>v*16),8);
 close([a.power[0].reduce((s,v)=>s+v,0),b.power[0].reduce((s,v)=>s+v,0)],[.5,.5],1);
 const dc=stft([1e100,1,-1e100],3,3,3,1,'rectangular','valid',false);assert.equal(dc.frames[0][0][0],1/3);
 const aa=Array.from({length:16},(_,j)=>Math.cos(2*Math.PI*3*j/16+.2)),bb=Array.from({length:16},(_,j)=>Math.cos(2*Math.PI*19*j/16+.2));
 close(stft(aa,8,4,8,16).power.flat(),stft(bb,8,4,8,16).power.flat(),1);
 const cancel=linearConvolution([1e100,1,-1e100],[1,1,1]);assert.equal(cancel.samples[2],1);assert.ok(cancel.directReference&&cancel.corrections>0);
 const big=linearConvolution(Array(300).fill(1),Array(300).fill(1));assert.equal(big.directReference,false);assert.equal(big.referenceResidual,null);close([big.samples[299]],[300],300);
 assert.deepEqual(frameWindow(1),[1]);
 for(const f of [()=>stft([],1,1),()=>stft([NaN],1,1),()=>stft([1e-151],1,1),()=>stft([1],0,1),()=>stft([1],1,0),()=>stft([1],2,1,1),()=>stft([1],1,1,257),()=>stft([1],1,1,1,Infinity),()=>stft([1],1,1,1,1,'bad'),()=>stft([1],1,1,1,1,'hann','valid',true),()=>stft(Array(1000).fill(1),2048,1,4096),()=>circularConvolution([1],[1,2]),()=>circularConvolution(Array(257).fill(1),Array(257).fill(1)),()=>inverseStft([],2,2,1),()=>inverseStft([[[1,1]]],1,1,1)])assert.throws(f);
 const g=stft([1,2,3],3,1,4,1,'rectangular');g.frames[0][1][0]+=1e-14;assert.throws(()=>inverseStft(g.frames,3,3,1,4,1,'rectangular'),/Hermitian/);
});
