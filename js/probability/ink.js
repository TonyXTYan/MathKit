// A drawing made with a pen, turned into the 64 numbers that the digit networks read.
//
// The scans of the Optical Recognition of Handwritten Digits set went through a program of NIST before anybody counted their dots: Garris and others, NIST Form-Based
// Handprint Recognition System, NISTIR 5469 (1994), section 9.2.2.3 and the one after it. It put a box round the ink and scaled that to 20 by 32 dots, whatever its shape
// was. It thinned a character with very much ink and thickened one with very little, and took out its slant. Then the black dots were counted in blocks of 4 by 4, so a
// cell holds a whole number from 0 to 16. A network that only ever saw such digits misreads a drawing that didn't go the same way, so here it does.
//
// The report gives no numbers for "very much" and "very little". INK has those between which nine in ten of the 1797 test scans lie.

const SIDE = 32, WIDE = 20, BLOCK = 4, CELLS = SIDE / BLOCK;
const MOST = 4096; // points of a drawing
const ROUNDS = 3; // of thinning or thickening
export const INK = [260, 368];

function checked(strokes) {
  if (!Array.isArray(strokes)) throw new RangeError('strokes');
  let all = 0;
  for (const stroke of strokes) {
    if (!Array.isArray(stroke) || !stroke.length || (all += stroke.length) > MOST) throw new RangeError('stroke');
    for (const point of stroke) if (!Array.isArray(point) || point.length !== 2 || !point.every(a => Number.isFinite(a) && Math.abs(a) <= 1e3)) throw new RangeError('point');
  }
  return all;
}
const penOf = pen => { if (!(pen >= 1e-3 && pen <= 0.5)) throw new RangeError('pen'); return pen; };
const total = dots => dots.reduce((a, b) => a + b, 0);

/** Whether a round pen `pen` wide, led along the strokes, covers the point. */
function covers(strokes, pen, x, y) {
  const reach = pen * pen / 4;
  for (const stroke of strokes) for (let i = Math.min(1, stroke.length - 1); i < stroke.length; i++) {
    const [ax, ay] = stroke[Math.max(0, i - 1)], [bx, by] = stroke[i], dx = bx - ax, dy = by - ay, long = dx * dx + dy * dy;
    const s = long ? Math.max(0, Math.min(1, ((x - ax) * dx + (y - ay) * dy) / long)) : 0;
    if ((x - ax - s * dx) ** 2 + (y - ay - s * dy) ** 2 <= reach) return true;
  }
  return false;
}

/** The dots of a drawing as it stands in a box of side 1: 32 by 32, row by row from the top left, 1 where the middle of a dot is under the pen. */
export function plainDots(strokes, pen = 0.08) {
  checked(strokes);
  penOf(pen);
  return Uint8Array.from({ length: SIDE * SIDE }, (_, i) => Number(covers(strokes, pen, (i % SIDE + 0.5) / SIDE, (Math.floor(i / SIDE) + 0.5) / SIDE)));
}

const at = (dots, x, y) => x >= 0 && x < SIDE && y >= 0 && y < SIDE ? dots[y * SIDE + x] : 0;

/** One round of thinning or thickening by a cross of five dots. Nothing is known above and below the box, where the ink always ends, so those sides neither thin nor thicken it. */
function morph(dots, thin) {
  return dots.map((dot, i) => {
    const x = i % SIDE, y = Math.floor(i / SIDE), next = [at(dots, x - 1, y), at(dots, x + 1, y)];
    if (y > 0) next.push(at(dots, x, y - 1));
    if (y < SIDE - 1) next.push(at(dots, x, y + 1));
    return Number(thin ? dot && next.every(Boolean) : dot || next.some(Boolean));
  });
}

/** Slides the rows sideways until the leftmost dot of the lowest row with ink stands under that of the highest. The middle row stays. */
function straight(dots) {
  const left = y => { for (let x = 0; x < SIDE; x++) if (at(dots, x, y)) return x; return -1; };
  let top = 0, low = SIDE - 1;
  while (top < SIDE && left(top) < 0) top++;
  while (low > top && left(low) < 0) low--;
  if (low <= top) return dots;
  const slant = left(low) - left(top); // over low − top rows; whole numbers as far as the one division, so that halves are halves
  return dots.map((_, i) => { const y = Math.floor(i / SIDE); return at(dots, i % SIDE + Math.round(slant * (2 * y - top - low) / (2 * (low - top))), y); });
}

/** The dots of a drawing, prepared as the scans were: stretched to 20 by 32, its strokes brought to their usual width, and upright. */
export function scanDots(strokes, pen = 0.08) {
  penOf(pen);
  if (!checked(strokes)) return new Uint8Array(SIDE * SIDE);
  const all = strokes.flat(), edge = (pick, k, out) => all.reduce((a, p) => pick(a, p[k]), -out * Infinity) + out * pen / 2;
  const [x0, y0, x1, y1] = [edge(Math.min, 0, -1), edge(Math.min, 1, -1), edge(Math.max, 0, 1), edge(Math.max, 1, 1)], from = (SIDE - WIDE) / 2;
  let dots = Uint8Array.from({ length: SIDE * SIDE }, (_, i) => {
    const x = i % SIDE - from, y = Math.floor(i / SIDE);
    return Number(x >= 0 && x < WIDE && covers(strokes, pen, x0 + (x + 0.5) / WIDE * (x1 - x0), y0 + (y + 0.5) / SIDE * (y1 - y0)));
  });
  for (let n = 0; n < ROUNDS; n++) {
    const ink = total(dots);
    if (ink >= INK[0] && ink <= INK[1]) break;
    const next = morph(dots, ink > INK[1]);
    if (!total(next)) break;
    dots = next;
  }
  return straight(dots);
}

/** Counts the dots in each block of 4 by 4: 64 whole numbers from 0 to 16, row by row. */
export function countDots(dots) {
  if (dots?.length !== SIDE * SIDE) throw new RangeError('dots');
  const cells = new Array(CELLS * CELLS).fill(0);
  for (let i = 0; i < dots.length; i++) {
    if (dots[i] !== 0 && dots[i] !== 1) throw new RangeError('dot');
    cells[Math.floor(i / SIDE / BLOCK) * CELLS + Math.floor(i % SIDE / BLOCK)] += dots[i];
  }
  return cells;
}
