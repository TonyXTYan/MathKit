// Exact rational point interaction -d²/dx² + g δ(x), ℏ²/(2m)=1.
// All complex triples are [real numerator, imaginary numerator, positive denominator].
const safe=x=>Number.isSafeInteger(x)&&Math.abs(x)<=10000;
export function deltaPole(g,scale) {
  if(!safe(g)||!safe(scale)||scale<=0)throw new RangeError('bad rational coupling');
  if(g===0)return null;
  return {poleImag:[-g,2*scale],bound:g<0,boundEnergy:g<0?[-g*g,4*scale*scale]:null,boundNormSquared:g<0?[-g,2*scale]:null};
}
export function deltaScattering(k,g,scale) {
  if(!safe(k)||k<=0||!safe(g)||!safe(scale)||scale<=0)throw new RangeError('bad rational scattering input');
  g+=0;
  const h=2*k,d=h*h+g*g,r=[-g*g+0,-h*g+0,d],t=[h*h,-h*g+0,d];
  return {reflection:r,transmission:t,scattering:[[r.slice(),t.slice()],[t.slice(),r.slice()]],
    transfer:[[[h,-g+0,h],[0,-g+0,h]],[[0,g,h],[h,g,h]]],
    flux:[g*g,h*h,d],greenFree:[0,-scale,h],
    greenOrigin:[-g*scale+0,-h*scale,d],
    greenCorrection:[-h*g*scale+0,scale*g*g,h*d],pole:deltaPole(g,scale)};
}
