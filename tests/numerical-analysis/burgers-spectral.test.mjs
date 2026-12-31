import {test} from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync,readdirSync} from 'node:fs';
import {spectralBurgersRhs as rhs,spectralBurgersSolve as solve} from '../../js/numerical-analysis/burgers-spectral.js';
const arr=s=>s.split(',').map(Number),pairs=s=>{let a=arr(s);return Array.from({length:a.length/2},(_,i)=>a.slice(2*i,2*i+2));},norm=a=>Math.max(0,...a.map(Math.abs));
function near(a,b,scale,tol=5e-10){assert.equal(a.length,b.length);assert.ok(norm(a.map((v,i)=>v-b[i]))<=tol*Math.max(scale,1e-300),`error ${norm(a.map((v,i)=>v-b[i]))}, scale ${scale}`);}
test('96 independent exact convolution and high precision RK4 references',()=>{
 let count=0;
 for(const f of readdirSync('tests/fixtures').filter(x=>x.startsWith('burgers-spectral-')).sort())for(const l of readFileSync('tests/fixtures/'+f,'utf8').trim().split('\n')){
  const q=l.split('|'),m=Number(q[1]),n=Number(q[2]),nu=Number(q[3]);count++;
  if(q[0]==='R'){const c=pairs(q[4]),conv=pairs(q[5]).flat(),r=pairs(q[6]).flat(),E=arr(q[7]),z=rhs(m,c,n,nu);near(z.convolution.flat(),conv,Math.max(norm(conv),norm(c.flat())**2));near(z.derivative.flat(),r,Math.max(norm(r),norm(c.flat())**2));near([z.fluctuationEnergy,z.dissipation],E.slice(0,2),norm(E.slice(0,2)));near([z.tailFraction],[E[2]],1);const mass=c.reduce((s,p,i)=>s+2*(Math.abs(p[0]*z.derivative[i][0])+Math.abs(p[1]*z.derivative[i][1])),0);assert.ok(Math.abs(z.energyBalanceResidual)<=5e-10*Math.max(mass,z.dissipation,1e-300));}
  else{const dt=Number(q[4]),steps=Number(q[5]),record=Number(q[6]),c=pairs(q[7]),expected=pairs(q[8]).flat(),E=arr(q[9]),z=solve(m,c,n,nu,dt,steps,record);assert.equal(z.resolved,true,z.reason);assert.equal(z.acceptedSteps,steps);assert.equal(z.mean,m);near(z.modes.flat(),expected,norm(expected));near([z.fluctuationEnergy,z.dissipation],E.slice(0,2),norm(E.slice(0,2)));near([z.tailFraction],[E[2]],1);assert.equal(z.frames.at(-1).step,steps);}
 }
 assert.equal(count,96);
});
test('pre-shock characteristic, exact isolated Galerkin mode and mean preservation',()=>{
 const K=16,N=64,m=.2,A=.8,dt=.005,steps=50,t=dt*steps,c=Array.from({length:K},(_,i)=>[0,i===0?-A/2:0]),z=solve(m,c,N,0,dt,steps,10);assert.equal(z.resolved,true);assert.equal(z.mean,m);
 let expected=Array.from({length:N},(_,i)=>{let x=2*Math.PI*i/N,y=x-m*t;for(let j=0;j<12;j++)y-=(y+t*A*Math.sin(y)-x+m*t)/(1+t*A*Math.cos(y));return m+A*Math.sin(y);});near(z.values,expected,1,2e-7);
 const p=Array.from({length:8},(_,i)=>i===7?[.1,-.2]:[0,0]),v=solve(.5,p,32,.2,.005,20,5),phase=-8*.5*.1,decay=Math.exp(-.2*64*.1);assert.equal(v.resolved,true);near(v.modes[7],[decay*(.1*Math.cos(phase)+.2*Math.sin(phase)),decay*(.1*Math.sin(phase)-.2*Math.cos(phase))],.2,5e-7);assert.ok(v.fluctuationEnergy<.05);
});
test('atomic practical refusal, exact supported tiny parameters, zero FFT path',()=>{
 const zero=solve(4,[[0,0]],8,0,.0625,3,2);assert.equal(zero.resolved,true);assert.equal(zero.fftCalls,0);assert.equal(zero.directComponentsTotal,0);assert.ok(zero.values.every(x=>x===4));assert.equal(solve(4,[[0,0]],8,0,.06250000000000001,1).acceptedSteps,0);
 const c=[[0,.125],[.11366217835321021,.06753778823351747],[-.09460031191349103,-.0520183545683928],[-.03492693727486573,-.12374906207505568]],dt=.09597407264994287,z=solve(0,c,16,0,dt,5,5),p=solve(0,c,16,0,dt,2,5);assert.equal(z.resolved,false);assert.equal(z.acceptedSteps,2);assert.deepEqual(z.modes,p.modes);assert.equal(z.frames.at(-1).step,2);
 const hi=Array.from({length:128},(_,i)=>[i===127?.1:0,0]);for(const [m,nu] of [[Number.MIN_VALUE,0],[0,Number.MIN_VALUE],[2**-1022,0],[0,2**-1022]])assert.throws(()=>rhs(m,hi,512,nu),/under resolution/);
 near(rhs(1e-100,hi,512,1e-100).derivative.at(-1),[-1.6384e-97,-1.28e-99],1.6384e-97,2e-15);
 assert.throws(()=>rhs(0,[[1e-101,0]],8,0));assert.throws(()=>rhs(0,Array(3),16,0));assert.throws(()=>rhs(0,Array.from({length:3},()=>[0,0]),8,0));
 const tiny=solve(1,[[1e-100,0]],8,0,.001,1);assert.equal(tiny.resolved,true);assert.ok(tiny.fluctuation.some(x=>x!==0));assert.equal(tiny.sampleVisibility,1);assert.ok(tiny.values.every(x=>x===1));
});
test('decayed mode preserves representable dissipation and scale-free tail',()=>{
 const c=Array.from({length:16},(_,i)=>[i===15?1e-100:0,0]),z=solve(0,c,64,1,.001953125,286,286);
 assert.equal(z.resolved,true);assert.equal(z.fluctuationEnergy,0);assert.equal(z.energyUnderflow,true);assert.equal(z.tailFraction,1);
 assert.equal(z.dissipation,3.95e-322);assert.equal(z.energyDerivative,-z.dissipation);assert.equal(z.energyBalanceResidual,0);assert.equal(z.frames.at(-1).energyUnderflow,true);
 near(z.modes.at(-1),[8.811771854856349e-163,0],8.811771854856349e-163,2e-12);
});
