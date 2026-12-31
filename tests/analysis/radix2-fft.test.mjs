import test from 'node:test';import assert from 'node:assert/strict';import {readFileSync} from 'node:fs';
import {radix2Fft,fourierCoefficients} from '../../js/analysis/index.js';
const pairs=s=>{const a=s.split(',').map(Number);return Array.from({length:a.length/2},(_,i)=>[a[2*i],a[2*i+1]]);};
function error(a,b,scale){let worst=0;assert.equal(a.length,b.length);for(let i=0;i<a.length;i++)for(let j=0;j<2;j++)worst=Math.max(worst,Math.abs(a[i][j]-b[i][j])/scale);return worst;}
test('100 digit oracle and original main DFT',()=>{
 let count=0;for(let f=1;f<=4;f++)for(const line of readFileSync(new URL('../fixtures/radix2-fft-'+f+'.txt',import.meta.url),'utf8').trim().split('\n')){
  const [d,a,b]=line.split('|'),inv=d==='1',x=pairs(a),expected=pairs(b),copy=x.map(p=>p.slice()),scale=Math.max(...x.flat().map(Math.abs))*(inv?x.length:1)||1;
  const y=radix2Fft(x,inv);assert.ok(error(y,expected,scale)<2e-12);assert.deepEqual(x,copy);
  if(!inv)assert.ok(error(y,fourierCoefficients(x.map(([x,y])=>({x,y}))).map(t=>[t.x,t.y]),scale)<2e-12);count++;
 }assert.equal(count,84);
});
test('cardinals, guards and large round trips',()=>{
 const a=[[1,0],[0,1],[-1,0],[0,-1]],f=radix2Fft(a);assert.deepEqual(f.map(p=>p.map(x=>x||0)),[[0,0],[1,0],[0,0],[0,0]]);assert.deepEqual(radix2Fft(f,true).map(p=>p.map(x=>x||0)),a);
 const t=Number.MIN_VALUE;assert.equal(radix2Fft([[t,0],[t,0]])[0][0],t);
 for(const a of [[],[[1,0],[2,0],[3,0]],[[NaN,0]],[[Infinity,0]],[[1e101,0]],[[1]],[[true,0]],[[1,0],null],Array(65537).fill([0,0])])assert.throws(()=>radix2Fft(a),RangeError);
 assert.throws(()=>radix2Fft([[1,0]],1),RangeError);assert.throws(()=>radix2Fft([[3e100,0]],true),RangeError);assert.deepEqual(radix2Fft([[2e100,0]],true),[[2e100,0]]);
 for(const n of [1024,8192,65536]){const x=Array.from({length:n},(_,i)=>[Math.sin(i*.317),Math.cos(i*.193)]);assert.ok(error(radix2Fft(radix2Fft(x),true),x,1)<2e-12);}
});
