// The picture of a part of the tutorial: boxes beside each other, or under each other where it is narrow, and what the boxes hold.
export const nice = (a, places = 2) => { const text = a.toFixed(places); return (Number(text) === 0 ? text.replace('-', '') : text).replace('-', '−'); };
export const signedNice = a => `${Number(a.toFixed(2)) > 0 ? '+' : ''}${nice(a)}`;

/**
 * Where each box goes. A box has `min`, the least width it can do with, `max`, the most it has a use for, and `high`, its height or a function of its width.
 * Those that fit beside each other share what is left of the line.
 */
export function flow(boxes, width, gap = 24, under = 22) {
  const lines = [];
  let line = [], used = 0;
  for (const box of boxes) {
    const min = Math.min(box.min, width);
    if (line.length && (used + gap + min > width || box.anew)) { lines.push(line); line = []; used = 0; }
    used += min + (line.length ? gap : 0);
    line.push({ box, w: min, most: Math.min(box.max ?? width, width) });
  }
  if (line.length) lines.push(line);
  const places = [];
  let y = 0;
  for (const its of lines) {
    let left = width - its.reduce((all, { w }) => all + w, 0) - gap * (its.length - 1);
    for (let open = its.filter(it => it.w < it.most); left > 0.01 && open.length; open = open.filter(it => it.w < it.most - 0.01)) {
      const share = left / open.length;
      for (const it of open) { const more = Math.min(share, it.most - it.w); it.w += more; left -= more; }
    }
    let x = 0, low = 0;
    for (const { box, w } of its) {
      const h = typeof box.high === 'function' ? box.high(w) : box.high, head = box.title ? 20 * (box.lines ?? 1) + 4 : 0;
      places.push({ box, x, y: y + head, w, h, head });
      x += w + gap;
      low = Math.max(low, head + h);
    }
    y += low + under;
  }
  return { places, height: Math.ceil(Math.max(0, y - under)) + 4 };
}

const css = ([r, g, b]) => `rgb(${r} ${g} ${b})`;

/** What the boxes are drawn with, in the lab's own colours. */
export function brushes({ grey, signed, colour }) {
  const text = (c, words, x, y, { align = 'left', paint = colour().soft, size = 14, bold = false, most } = {}) => {
    c.font = `${bold ? '600 ' : ''}${size}px ${colour().sans || 'sans-serif'}`;
    Object.assign(c, { textAlign: align, textBaseline: 'middle', fillStyle: paint });
    c.fillText(words, x, y, most);
  };
  const line = (c, points, { paint = colour().line, wide = 1, dash = [] } = {}) => {
    Object.assign(c, { strokeStyle: paint, lineWidth: wide });
    c.setLineDash(dash);
    c.beginPath();
    points.forEach(([x, y], i) => c[i ? 'lineTo' : 'moveTo'](x, y));
    c.stroke();
    c.setLineDash([]);
  };
  const dot = (c, x, y, r, paint) => { c.fillStyle = paint; c.beginPath(); c.arc(x, y, r, 0, 7); c.fill(); };
  /** 8 by 8 cells. With `full` they are weights, or what weights add, and the strong ones carry their sign as well as a colour. */
  const cells = (c, its, x, y, w, { full = 0, ring = -1, numbers = false } = {}) => {
    const size = w / 8, gap = size > 7 ? 0.7 : 0;
    its.forEach((value, k) => {
      const px = x + k % 8 * size, py = y + Math.floor(k / 8) * size;
      c.fillStyle = css(full ? signed(value, full) : grey(value));
      c.fillRect(px, py, size - gap + (gap ? 0 : 0.3), size - gap + (gap ? 0 : 0.3));
      if (full && size > 11 && Math.abs(value) > 0.25 * full) {
        line(c, [[px + size * 0.34, py + size / 2], [px + size * 0.62, py + size / 2]], { paint: colour().paper, wide: 1.6 });
        if (value > 0) line(c, [[px + size * 0.48, py + size * 0.36], [px + size * 0.48, py + size * 0.64]], { paint: colour().paper, wide: 1.6 });
      }
      if (numbers) text(c, String(value), px + size / 2, py + size / 2, { align: 'center', size: Math.round(size * 0.46), paint: value > 6 ? colour().paper : colour().text });
    });
    if (ring >= 0) { c.strokeStyle = colour().accent; c.lineWidth = 2.5; c.strokeRect(x + ring % 8 * size + 0.5, y + Math.floor(ring / 8) * size + 0.5, size - 1.7, size - 1.7); }
  };
  /** Bars from the line in the middle where values can be below nought, or up from the ground. `names` stand under them. */
  const bars = (c, values, x, y, w, h, { names, low = Math.min(0, ...values), high = Math.max(1e-9, ...values), paint, mark = -1, tell, goal } = {}) => {
    const room = tell ? 18 : 4, foot = names ? 20 : 2, top = y + room, ground = y + h - foot - (low < 0 && tell ? 14 : 0), Y = v => ground - (v - low) / (high - low || 1) * (ground - top), wide = w / values.length;
    values.forEach((v, i) => {
      const px = x + i * wide, a = Y(Math.max(0, v)), b = Y(Math.min(0, v));
      c.fillStyle = paint ? paint(i) : v < 0 ? colour().against : colour().for;
      c.fillRect(px + wide * 0.16, a, wide * 0.68, Math.max(1, b - a));
      if (goal) line(c, [[px + wide * 0.06, Y(goal[i])], [px + wide * 0.94, Y(goal[i])]], { paint: colour().accent, wide: 2 });
      if (tell && tell(v, i)) text(c, tell(v, i), px + wide / 2, v < 0 ? b + 9 : a - 9, { align: 'center', size: 13, paint: colour().text });
      if (names) text(c, names[i], px + wide / 2, y + h - 8, { align: 'center', size: i === mark ? 15 : 14, bold: i === mark, paint: i === mark ? colour().accent : colour().text });
    });
    line(c, [[x, Y(0)], [x + w, Y(0)]], { paint: colour().edge });
    return Y;
  };
  return { text, line, dot, cells, bars, fill: (c, paint, ...at) => { c.fillStyle = paint; c.fillRect(...at); } };
}

/** Draws the boxes on the canvas, as high as they need it, and remembers where they are, for a hand that presses one. */
export function picture(canvas, { sheet, colour }, brush) {
  let places = [];
  const at = event => {
    const r = canvas.getBoundingClientRect(), x = event.clientX - r.left, y = event.clientY - r.top;
    const it = places.find(p => p.box.press && x >= p.x && x < p.x + p.w && y >= p.y && y < p.y + p.h);
    return it && { it, x: x - it.x, y: y - it.y };
  };
  let held = null;
  canvas.addEventListener('pointerdown', event => {
    if (event.button || event.pointerType === 'touch') return;
    const hit = at(event);
    if (!hit) return;
    held = hit.it.box.drag ? hit.it.box.name : null;
    hit.it.box.press(hit.x, hit.y, hit.it.w, hit.it.h, true);
  });
  canvas.addEventListener('pointermove', event => {
    const hit = at(event);
    canvas.style.cursor = hit ? 'pointer' : '';
    if (held && event.buttons && hit?.it.box.name === held) hit.it.box.press(hit.x, hit.y, hit.it.w, hit.it.h, false);
  });
  for (const name of ['pointerup', 'pointercancel']) addEventListener(name, () => { held = null; });
  canvas.addEventListener('click', event => { if (event.pointerType === 'touch') { const hit = at(event); hit?.it.box.press(hit.x, hit.y, hit.it.w, hit.it.h, true); } });
  return boxes => {
    const width = canvas.clientWidth;
    if (!width) return;
    const all = flow(boxes, width);
    places = all.places;
    canvas.style.height = `${all.height}px`;
    const { c } = sheet(canvas, all.height);
    for (const { box, x, y, w, h, head } of places) {
      if (box.title) [box.title].flat().forEach((words, i) => brush.text(c, words, x, y - head + 9 + 20 * i, { paint: i ? colour().soft : colour().text, most: w }));
      box.draw(c, x, y, w, h);
    }
  };
}

/** The cell of 8 by 8 under a point of a square. */
export const cellOf = (x, y, w) => Math.max(0, Math.min(7, Math.floor(y / w * 8))) * 8 + Math.max(0, Math.min(7, Math.floor(x / w * 8)));
/** Where an arrow key goes from cell `k` of `count`, in rows of `wide`, or null. */
export function walk(key, k, wide, count) {
  const by = { ArrowLeft: -1, ArrowRight: 1, ArrowUp: -wide, ArrowDown: wide }[key];
  if (!by) return null;
  const to = k + by;
  return to < 0 || to >= count || (Math.abs(by) === 1 && Math.floor(to / wide) !== Math.floor(k / wide)) ? k : to;
}
