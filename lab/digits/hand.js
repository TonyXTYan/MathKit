// Digits written with a pen, as lists of strokes in a box of side 1, y down. They are made up for this lab: they come from no set and from nobody's hand.
const arc = (x, y, wide, high, from, to, n = 24) => Array.from({ length: n + 1 }, (_, i) => {
  const a = (from + (to - from) * i / n) * Math.PI / 180;
  return [x + wide * Math.cos(a), y + high * Math.sin(a)];
});

/** Each digit in the ways that people write it. */
export const DIGITS = [
  [[arc(0.5, 0.5, 0.28, 0.42, -90, 270)], [arc(0.5, 0.5, 0.22, 0.42, -60, 300)]],
  [[[[0.5, 0.08], [0.5, 0.92]]], [[[0.35, 0.25], [0.52, 0.08], [0.52, 0.92]]], [[[0.58, 0.08], [0.42, 0.92]]], [[[0.35, 0.25], [0.52, 0.08], [0.52, 0.92]], [[0.3, 0.92], [0.74, 0.92]]]],
  [[[...arc(0.5, 0.32, 0.25, 0.24, -170, 40), [0.25, 0.92], [0.78, 0.92]]], [[...arc(0.48, 0.3, 0.22, 0.22, -160, 60), [0.28, 0.9], [0.5, 0.85], [0.75, 0.92]]]],
  [[[...arc(0.48, 0.29, 0.24, 0.21, -150, 90), ...arc(0.48, 0.71, 0.27, 0.21, -90, 150)]], [[[0.25, 0.1], [0.72, 0.1], [0.48, 0.42], ...arc(0.48, 0.68, 0.25, 0.24, -90, 150)]]],
  [[[[0.55, 0.08], [0.2, 0.62], [0.8, 0.62]], [[0.6, 0.35], [0.6, 0.92]]], [[[0.25, 0.1], [0.25, 0.5], [0.75, 0.5]], [[0.72, 0.08], [0.72, 0.92]]]],
  [[[[0.72, 0.08], [0.32, 0.08], [0.28, 0.45], ...arc(0.48, 0.66, 0.26, 0.25, -110, 140)]], [[[0.3, 0.08], [0.28, 0.42], ...arc(0.45, 0.66, 0.28, 0.25, -100, 140)], [[0.3, 0.08], [0.75, 0.08]]]],
  [[[[0.62, 0.08], [0.38, 0.35], ...arc(0.5, 0.68, 0.22, 0.24, 180, -180)]], [[[0.68, 0.12], [0.5, 0.1], [0.33, 0.35], [0.28, 0.65], ...arc(0.5, 0.7, 0.22, 0.2, 180, -170)]]],
  [[[[0.22, 0.1], [0.76, 0.1], [0.42, 0.92]]], [[[0.22, 0.1], [0.76, 0.1], [0.42, 0.92]], [[0.32, 0.5], [0.7, 0.5]]]],
  [[[...arc(0.5, 0.28, 0.2, 0.2, 90, -270), ...arc(0.5, 0.7, 0.25, 0.22, -90, 270)]], [[...arc(0.5, 0.29, 0.2, 0.21, -45, -270), ...arc(0.5, 0.71, 0.24, 0.21, -90, 225), [0.64, 0.43]]]],
  [[[...arc(0.5, 0.32, 0.22, 0.22, 0, -360), [0.72, 0.32], [0.68, 0.92]]], [[...arc(0.48, 0.3, 0.2, 0.22, 0, -360), [0.68, 0.3], [0.66, 0.7], ...arc(0.45, 0.72, 0.21, 0.2, 0, 130)]]],
];

/** A heart, which is no digit. */
export const HEART = [[[0.5, 0.9], [0.16, 0.5], ...arc(0.33, 0.33, 0.18, 0.18, 150, 360), ...arc(0.67, 0.33, 0.18, 0.18, 180, 390), [0.5, 0.9]]];

/** The same strokes, smaller and elsewhere. */
export const placed = (strokes, size, x, y) => strokes.map(stroke => stroke.map(([a, b]) => [x + size * a, y + size * b]));

/** The first `share` of the way along the strokes, as a pen has gone by then. */
export function begun(strokes, share) {
  const far = stroke => stroke.slice(1).reduce((all, p, i) => all + Math.hypot(p[0] - stroke[i][0], p[1] - stroke[i][1]), 0);
  let left = Math.max(0, Math.min(1, share)) * strokes.reduce((all, stroke) => all + far(stroke), 0);
  const out = [];
  for (const stroke of strokes) {
    if (left <= 0) break;
    const now = [stroke[0]];
    for (let i = 1; i < stroke.length && left > 0; i++) {
      const [ax, ay] = stroke[i - 1], [bx, by] = stroke[i], long = Math.hypot(bx - ax, by - ay), s = long ? Math.min(1, left / long) : 1;
      now.push([ax + s * (bx - ax), ay + s * (by - ay)]);
      left -= long;
    }
    out.push(now);
  }
  return out;
}
