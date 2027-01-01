import test from 'node:test';
import assert from 'node:assert/strict';
import { readFile } from 'node:fs/promises';
import { scan, copyDiscs } from '../../labs/tomography/scan.js';
const html=await readFile(new URL('../../labs/tomography/lab.html',import.meta.url),'utf8');
const ids=[...html.matchAll(/\bid="([^"]+)"/g)].map(m=>m[1]);

// Exercise the real mounted handlers and numerical modules in Node. This is deliberately
// not a browser emulator or a visual/layout test.
function mountMock(search) {
  const noop=()=>{}, frames=new Map(), listeners=new Map(), attrs={};
  let next=1, link, exported, focused=false;
  const context=new Proxy({}, {get(_o,k){
    if(k==='createImageData') return (w,h)=>({data:new Uint8ClampedArray(w*h*4)});
    if(k==='createLinearGradient')return ()=>({addColorStop:noop});
    return noop;
  },set(){return true;}});
  function element(id) {
    let captured=null;
    return {id,open:id==='edit-discs',value:'',textContent:'',hidden:false,disabled:false,
      getBoundingClientRect:()=>({left:0,top:0,width:276,height:276}),getContext:()=>context,
      setAttribute:(k,v)=>((attrs[id]??={})[k]=v),
      setPointerCapture:p=>{captured=p;},hasPointerCapture:p=>captured===p,
      before:noop,after:noop,scrollIntoView:noop,
      querySelector:()=>({focus:()=>{focused=true;}}),click:noop };
  }
  const elements=Object.fromEntries(ids.map(id=>[id,element(id)]));
  globalThis.document={getElementById:id=>elements[id],createElement:element,documentElement:{dataset:{}},addEventListener:(k,v)=>listeners.set(k,v)};
  globalThis.window={devicePixelRatio:1.5}; globalThis.location={search};
  globalThis.matchMedia=()=>({matches:false,addEventListener:noop});
  globalThis.requestAnimationFrame=fn=>{const k=next++;frames.set(k,fn);return k;};
  globalThis.cancelAnimationFrame=k=>frames.delete(k);
  globalThis.addEventListener=(k,v)=>listeners.set(k,v);
  globalThis.dispatchEvent=e=>{if(e.type==='lab-ready')link=e.detail.link;};
  globalThis.ResizeObserver=class {constructor(fn){this.fn=fn;}observe(){}};
  globalThis.URL.createObjectURL=blob=>{exported=blob;return 'blob:unit-test';};
  globalThis.URL.revokeObjectURL=noop;
  return {elements,attrs,listeners,runFrame(){const a=[...frames];frames.clear();for(const [k,fn] of a)fn(0);},
    state:()=>Object.fromEntries(new URLSearchParams(link())),exported:()=>exported,focused:()=>focused};
}

test('mounted first action, edited replay, actual export, puzzle and reduced motion', async()=>{
  const m=mountMock('?theme=light');
  await import('../../labs/tomography/lab.js?first');
  const e=m.elements;
  assert.equal(m.state().shown,'1');
  assert.match(e.progress.textContent,/^1 of 48 synthetic views included/);
  assert.match(html,/aria-describedby="sampling projection-scale acquisition-caption"/);
  assert.match(e['ray-acquisition'].textContent,/already included/);
  e.selected.oninput({target:{valueAsNumber:17}});
  assert.match(e['ray-acquisition'].textContent,/model prediction only/);
  assert.equal(m.state().shown,'1');
  e.step.onclick(); assert.equal(m.state().shown,'2');
  assert.match(e['ray-acquisition'].textContent,/already included/);
  e.disc.onchange({target:{value:'2'}});
  e['disc-x'].oninput({target:{valueAsNumber:-.38}});
  // A second action before the coalesced frame must flush the changed data.
  e.detector.oninput({target:{valueAsNumber:30}});
  assert.equal(m.state().shown,'2');
  assert.equal(JSON.parse(m.state().discs)[2][0],-.38);
  assert.equal(m.attrs['disc-x']['aria-valuetext'],'−0.380');
  e['pixel-x'].oninput({target:{valueAsNumber:9}});
  e['challenge-open'].onclick();
  assert.equal(m.focused(),true);
  e['puzzle-90'].onclick();
  assert.equal(m.attrs['puzzle-90']['aria-pressed'],'true');
  assert.match(e['puzzle-readout'].textContent,/separates/);
  // Touch scroll/cancel must not alter the numerical selection.
  const before=m.state();
  const p={isPrimary:true,button:0,pointerId:1,pointerType:'touch',clientX:30,clientY:40};
  e.sinogram.onpointerdown(p);
  e.sinogram.onpointermove({...p,clientY:90});
  e.sinogram.onpointerup({...p,clientY:90});
  assert.deepEqual(m.state(),before);
  e.sinogram.onpointerdown(p);e.sinogram.onpointercancel(p);
  assert.deepEqual(m.state(),before);
  e.export.onclick();
  const snapshot=JSON.parse(await m.exported().text());
  assert.match(e['export-status'].textContent,/including previews/);
  assert.equal(snapshot.state.px,9);
  assert.equal(snapshot.state.shown,2);
  const expected=scan({...snapshot.state,phantom:snapshot.state.discs});
  assert.deepEqual(snapshot.projections,expected.projections);
  assert.deepEqual(snapshot.reconstruction.rowMajorBottomToTop,Array.from(expected.image(2)));
  const saved=new URLSearchParams(m.state()).toString();
  const replay=mountMock('?'+saved);
  await import('../../labs/tomography/lab.js?replay');
  assert.deepEqual(replay.state(),m.state());
  assert.equal(replay.elements.reading.value,e.reading.value);
  assert.equal(replay.elements['pixel-reading'].textContent,e['pixel-reading'].textContent);
  const r=replay.elements;
  r.complete.onclick();assert.equal(r.step.disabled,true);
  assert.match(r['ray-acquisition'].textContent,/already included/);
  r.step.onclick();assert.equal(replay.state().shown,'48');
  document.documentElement.dataset.motion='less'; replay.listeners.get('physics-kits-motion')();
  assert.match(r['motion-status'].textContent,/Less motion/);
  r.again.onclick();replay.runFrame();
  assert.equal(replay.state().shown,'1');
  assert.deepEqual(JSON.parse(replay.state().discs),copyDiscs());
  assert.equal(replay.state().challenge,'0');
});
