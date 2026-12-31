import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {elementaryIntegral as I,affineWasherVolume as V,powerImproperIntegral as P,elementaryTaylor as T,alternatingHarmonic as H,flatTaylorCounterexample as F,geometricSeries as G} from '../../js/analysis/index.js';
const close=(a,b,t=2e-12)=>{if(b===null){assert.equal(a,null);return;}assert.ok(a!==null&&Math.abs(a-b)<=t*Math.max(1e-300,Math.abs(b)),[a,b].join(' vs '));};
test('independent 380 digit references',()=>{
 for(const line of readFileSync(new URL('../fixtures/elementary-calculus.txt',import.meta.url),'utf8').trim().split('\n')){
 const [k,raw,out]=line.split('|'),a=raw.split(','),b=out.split(',').map(x=>x==='-'?null:Number(x));let r;
 if(k==='I'){r=I(a[0],Number(a[1]),Number(a[2]));close(r.value,b[0]);}
 else if(k==='V'){const [l,a0,a1,b0,b1]=a.map(Number);r=V(l,[a0,a1],[b0,b1]);close(r.quadraticMean,b[0]);close(r.volume,b[1]);}
 else if(k==='P'){r=P(...a.map(Number));close(r.partial,b[0]);close(r.total,b[1]);close(r.tail,b[2]);assert.equal(r.converges,b[1]!==null);}
 else if(k==='T'){r=T(a[0],Number(a[1]),Number(a[2]));assert.ok(Math.abs(r.value-b[0])<=r.roundoffIndicator+2e-14*Math.abs(b[0]));close(r.logRemainderBound,b[1]);close(r.reference,b[2]);if(b[1]!==null&&b[1]<Math.log(2**-1022))assert.equal(r.remainderBound,null);}
 else if(k==='H'){r=H(Number(a[0]));close(r.partial,b[0]);close(r.limit,b[1]);close(r.remainderBound,b[2]);assert.equal(r.remainderSign,b[3]);}
 else if(k==='F'){r=F(Number(a[0]));close(r.value,b[0]);close(r.logValue,b[1]);assert.equal(r.positive,!!b[2]);}
 else if(k==='G'){r=G(...a.map(Number));close(r.partial,b[0]);close(r.total,b[1]);close(r.tail,b[2]);close(r.logAbsTail,b[3]);}
 else assert.fail(k);
 }
});
test('resolution and input guards',()=>{
 for(const f of ['sin','cos'])assert.equal(I(f,-32.053442346937864,-13.20388642539883).relativeResolved,false);
 close(I('cos',-32.053442346937864,-13.20388642539883).value,2.206626163859953e-13);
 assert.equal(T('sin',Math.PI,23).relativeResolved,false);assert.equal(T('sin',Math.PI,13).relativeResolved,true);
 assert.equal(F(.001).value,null);assert.equal(G(1e-100,128).tail,null);
 for(const bad of [()=>I('bad',0,1),()=>I('cos',0,Number.MIN_VALUE),()=>I('exp',0,41),()=>V(1,[1,0],[0,1]),()=>V(1,Array(2),[0,0]),()=>P(17,1),()=>P(1,.5),()=>T('sin',1,65),()=>T('sin',1e-141,1),()=>H(0),()=>G(2.1,1),()=>G(1,0),()=>F(1e-141)])assert.throws(bad);
});
