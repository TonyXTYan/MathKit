"""A drawing made with a pen, as the 64 numbers that the digit networks read.

An independent twin of js/probability/ink.js in exact fractions, so that no dot on
the rim of the pen is decided by rounding. Points are (x, y) with y down, in a box of
side 1. See docs/digit-network.md for the steps and where they come from.
"""
from fractions import Fraction as F
from math import floor

SIDE, WIDE, BLOCK, ROUNDS = 32, 20, 4, 3
MOST = 4096  # points of a drawing
INK = (260, 368)
PEN = F(2, 25)


def _exact(strokes):
    out = [[(F(str(x)), F(str(y))) for x, y in stroke] for stroke in strokes]
    if any(not stroke for stroke in out) or sum(map(len, out)) > MOST:
        raise ValueError("stroke")
    if any(abs(a) > 1000 for stroke in out for point in stroke for a in point):
        raise ValueError("point")
    return out


def _pen(pen):
    if not F(1, 1000) <= pen <= F(1, 2):
        raise ValueError("pen")
    return F(pen)


def _covers(strokes, pen, x, y):
    for stroke in strokes:
        pairs = list(zip(stroke, stroke[1:])) or [(stroke[0], stroke[0])]
        for (ax, ay), (bx, by) in pairs:
            dx, dy = bx - ax, by - ay
            long = dx * dx + dy * dy
            s = max(F(0), min(F(1), ((x - ax) * dx + (y - ay) * dy) / long)) if long else F(0)
            if (x - ax - s * dx) ** 2 + (y - ay - s * dy) ** 2 <= (pen / 2) ** 2:
                return True
    return False


def plain_dots(strokes, pen=PEN):
    """The dots of a drawing as it stands: rows of 32, True under the pen."""
    strokes, pen = _exact(strokes), _pen(pen)
    middle = [F(2 * i + 1, 2 * SIDE) for i in range(SIDE)]
    return [[_covers(strokes, pen, x, y) for x in middle] for y in middle]


def _morph(dots, thin):
    def near(x, y):
        # Left and right of the box there is no ink. Above and below it nothing is known.
        for i, j in ((x - 1, y), (x + 1, y), (x, y - 1), (x, y + 1)):
            if 0 <= j < SIDE:
                yield 0 <= i < SIDE and dots[j][i]
    if thin:
        return [[dots[y][x] and all(near(x, y)) for x in range(SIDE)] for y in range(SIDE)]
    return [[dots[y][x] or any(near(x, y)) for x in range(SIDE)] for y in range(SIDE)]


def _straight(dots):
    rows = [y for y in range(SIDE) if any(dots[y])]
    if not rows or rows[0] == rows[-1]:
        return dots
    top, low = rows[0], rows[-1]
    slant = F(dots[low].index(True) - dots[top].index(True), low - top)
    out = []
    for y in range(SIDE):
        by = floor(slant * (y - F(top + low, 2)) + F(1, 2))
        out.append([0 <= x + by < SIDE and dots[y][x + by] for x in range(SIDE)])
    return out


def scan_dots(strokes, pen=PEN):
    """The dots of a drawing prepared as the scans were: 20 by 32, even strokes, upright."""
    strokes, pen = _exact(strokes), _pen(pen)
    if not strokes:
        return [[False] * SIDE for _ in range(SIDE)]
    points = [p for stroke in strokes for p in stroke]
    low = [min(p[k] for p in points) - pen / 2 for k in (0, 1)]
    size = [max(p[k] for p in points) + pen / 2 - low[k] for k in (0, 1)]
    left = (SIDE - WIDE) // 2
    dots = [[left <= x < left + WIDE and _covers(
        strokes, pen, low[0] + F(2 * (x - left) + 1, 2 * WIDE) * size[0], low[1] + F(2 * y + 1, 2 * SIDE) * size[1])
        for x in range(SIDE)] for y in range(SIDE)]
    for _ in range(ROUNDS):
        ink = sum(map(sum, dots))
        if INK[0] <= ink <= INK[1]:
            break
        after = _morph(dots, ink > INK[1])
        if not any(map(any, after)):
            break
        dots = after
    return _straight(dots)


def count_dots(dots):
    """The dots in each block of 4 by 4: 64 whole numbers from 0 to 16."""
    return [sum(dots[y][x] for y in range(r, r + BLOCK) for x in range(c, c + BLOCK))
            for r in range(0, SIDE, BLOCK) for c in range(0, SIDE, BLOCK)]
