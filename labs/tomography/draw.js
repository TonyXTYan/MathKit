// The lab and the moving card use the same drawing functions. Orange and blue are signed values,
// with a fixed scale for object and reconstruction. Mint always identifies the selected ray.
import { detectors, discs, densityAt, extent, ray, size } from './scan.js';

const space = '#091622', beam = '#92f5df', grid = '#243648';
// Fixed bound for this phantom: sum of maximum absolute chords, independent of angle or count.
export const projectionBound = phantom => Math.max(1e-12, phantom.reduce((total, d) => total + 2 * d[2] * Math.abs(d[3]), 0));
export const projectionLimit = projectionBound(discs);
export function imageStats(im) {
  let min = Infinity, max = -Infinity, below = 0, above = 0;
  for (const v of im) { min = Math.min(min, v); max = Math.max(max, v); if (v < -1) below++; else if (v > 1) above++; }
  return { min, max, below, above };
}
const clamp = v => Math.max(0, Math.min(1, v));
const colours = v => {
  if (v < -1) return [197, 234, 255]; // out-of-range, distinct from blue
  if (v > 1) return [255, 236, 188]; // out-of-range, distinct from orange
  const a = clamp(Math.abs(v));
  return v < 0 ? [9 + 83 * a, 22 + 158 * a, 34 + 221 * a] : [9 + 246 * a, 22 + 135 * a, 34 + 52 * a];
};
const colour = v => 'rgb(' + colours(v).map(Math.round).join(',') + ')';

function line(c, x, y, u, v) {
  c.beginPath(); c.moveTo(x, y); c.lineTo(u, v); c.stroke();
}
function disc(c, x, y, radius) {
  c.beginPath(); c.arc(x, y, radius, 0, 2 * Math.PI); c.fill();
}
function clear(c, w, h) {
  c.fillStyle = space; c.fillRect(0, 0, w, h);
}
function mark(c, x, y) {
  c.fillStyle = space; disc(c, x, y, 6);
  c.fillStyle = beam; disc(c, x, y, 4);
}

export function object(c, w, theta, t, phantom = discs, sheet = null, selectedDisc = -1) {
  clear(c, w, w);
  c.save(); c.translate(w / 2, w / 2);
  const unit = w / (2 * extent);
  if (sheet) {
    c.imageSmoothingEnabled = false;
    c.drawImage(sheet,-w/2,-w/2,w,w);
  }
  c.strokeStyle = grid; c.lineWidth = .8;
  for (let i = -2; i <= 2; i++) {
    const p = i * unit / 4;
    line(c, -w / 2, p, w / 2, p); line(c, p, -w / 2, p, w / 2);
  }
  if (!sheet) for (const [x, y, r, value] of phantom) {
    c.fillStyle = colour(value);
    disc(c, x * unit, -y * unit, r * unit);
  }
  if (selectedDisc >= 0) {
    const [x,y,r] = phantom[selectedDisc];
    c.beginPath(); c.arc(x*unit,-y*unit,r*unit,0,2*Math.PI);
    c.strokeStyle = '#fff1b7'; c.lineWidth = 2; c.setLineDash([5,3]); c.stroke(); c.setLineDash([]);
  }

  // The angle is measured from the x axis to the normal, counter-clockwise in the object.
  const { x, y, dx, dy } = ray(theta, t);
  const draw = (u, v) => line(c, u * unit - w * dx, -v * unit + w * dy, u * unit + w * dx, -v * unit - w * dy);
  c.strokeStyle = beam; c.globalAlpha = .19; c.lineWidth = 1;
  for (let i = -8; i <= 8; i++) {
    const offset = i / 8;
    if (Math.abs(offset - t) > .02) draw(offset * dy, -offset * dx);
  }
  c.globalAlpha = .8; c.strokeStyle = space; c.lineWidth = 4; draw(x, y);
  c.globalAlpha = 1; c.strokeStyle = beam; c.lineWidth = 2; draw(x, y);
  mark(c, x * unit, -y * unit);
  c.restore();
}

// Put unscaled detector and pixel samples into their own small canvases. drawImage applies the
// screen's pixel ratio. putImageData straight onto a scaled context would ignore it.
function raster(make, width, height, at) {
  const sheet = make(width, height), c = sheet.getContext('2d'), data = c.createImageData(width, height);
  for (let y = 0; y < height; y++) for (let x = 0; x < width; x++) {
    const offset = 4 * (y * width + x);
    const [r, g, b] = colours(at(x, height - 1 - y));
    data.data[offset] = r; data.data[offset + 1] = g; data.data[offset + 2] = b; data.data[offset + 3] = 255;
  }
  c.putImageData(data, 0, 0);
  return sheet;
}

export function drawings(data, make) {
  const views = data.angles.length, limit = projectionBound(data.discs ?? discs);
  const phantom = data.discs ?? discs;
  const centre = index => extent*((index+.5)*2/size-1);
  const source = raster(make,size,size,(x,y)=>densityAt(phantom,centre(x),centre(y)));
  const map = raster(make, views, detectors, (x, y) => data.projections[x][y] / limit);
  const px = i => (i + .5) / detectors;
  return {
    object(c, w, angle, detector, selectedDisc = -1) { object(c, w, data.angles[angle], data.detectors[detector], phantom, source, selectedDisc); },
    reconstruction(c, w, count, probe) {
      const im = data.image(count);
      const sheet = raster(make, size, size, (x, y) => im[y * size + x]);
      c.imageSmoothingEnabled = false; c.drawImage(sheet, 0, 0, w, w);
      if (probe) {
        const x = (probe.x + .5) / size * w, y = (1 - (probe.y + .5) / size) * w;
        c.strokeStyle = space; c.lineWidth = 4; c.strokeRect(x - 5, y - 5, 10, 10);
        c.strokeStyle = beam; c.lineWidth = 2; c.strokeRect(x - 5, y - 5, 10, 10);
      }
      return imageStats(im);
    },
    sinogram(c, w, h, angle, detector, count) {
      c.imageSmoothingEnabled = false; c.drawImage(map, 0, 0, w, h);
      if (count < views) {
        c.fillStyle = 'rgba(0,0,0,.56)'; c.fillRect(w * count / views, 0, w * (1 - count / views), h);
      }
      const x = (angle + .5) / views * w, y = (1 - px(detector)) * h;
      c.lineWidth = 1.6; c.strokeStyle = beam; line(c, x, 0, x, h);
      c.setLineDash([3, 4]); c.lineWidth = 1; line(c, 0, y, w, y); c.setLineDash([]);
      mark(c, x, y);
    },
    profile(c, w, h, angle, detector) {
      clear(c, w, h);
      const row = data.projections[angle], y = a => h * (.5 - .44 * a / limit);
      c.lineWidth = 1; c.strokeStyle = grid;
      for (let i = 1; i < 4; i++) {
        line(c, w * i / 4, 0, w * i / 4, h);
        line(c, 0, h * i / 4, w, h * i / 4);
      }
      c.strokeStyle = '#8494a7'; line(c, 0, y(0), w, y(0));
      const area = c.createLinearGradient(0, 0, 0, h);
      area.addColorStop(0, colour(1)); area.addColorStop(.5, colour(.65));
      area.addColorStop(.5, colour(-.7)); area.addColorStop(1, colour(-1));
      c.beginPath();
      row.forEach((a, i) => i ? c.lineTo(w * px(i), y(a)) : c.moveTo(w * px(i), y(a)));
      c.strokeStyle = area; c.lineWidth = 2.3; c.stroke();
      c.lineTo(w, y(0)); c.lineTo(0, y(0)); c.fillStyle = area;
      c.globalAlpha = .26; c.fill(); c.globalAlpha = 1;
      const x = w * px(detector);
      c.strokeStyle = beam; c.lineWidth = 1.5; line(c, x, 0, x, h);
      mark(c, x, y(row[detector]));
    },
  };
}

// Overlay both candidate detector rows on shared axes; dashed and solid distinguish them
// even in monochrome. The plot's scale is fixed for the three-view puzzle.
export function puzzleProfile(c,w,h,rows) {
  clear(c,w,h);
  const y=v=>h*(.87-.75*v/.52);
  c.strokeStyle=grid; c.lineWidth=1;
  for(let k=0;k<=4;k++) { line(c,w*k/4,0,w*k/4,h); line(c,0,h*k/4,w,h*k/4); }
  rows.forEach((row,i)=>{
    c.strokeStyle=i?'#92f5df':'#ffb56d'; c.lineWidth=i?1.8:3;
    c.setLineDash(i?[5,3]:[]); c.beginPath();
    row.forEach((v,k)=>k?c.lineTo((k+.5)*w/row.length,y(v)):c.moveTo((k+.5)*w/row.length,y(v)));
    c.stroke(); c.setLineDash([]);
  });
}
