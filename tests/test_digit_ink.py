import sys
import unittest
from pathlib import Path

from python.digit_ink import count_dots, plain_dots, scan_dots

FILE = Path(__file__).parent / "digit-ink.tsv"


def rows():
    for line in FILE.read_text().splitlines():
        if not line.startswith("#"):
            name, strokes, prepared, plain = line.split("\t")
            yield name, strokes, prepared, plain


def points(text):
    return [[tuple(p.split(",")) for p in stroke.split(" ")] for stroke in text.split("|")]


def answer(strokes):
    return [",".join(map(str, count_dots(make(points(strokes))))) for make in (scan_dots, plain_dots)]


class DigitInk(unittest.TestCase):
    def test_fixtures(self):
        for name, strokes, *expected in rows():
            with self.subTest(name):
                self.assertEqual(answer(strokes), expected)

    def test_place_and_size_make_no_difference(self):
        strokes = [[("0.1", "0.1"), ("0.6", "0.1"), ("0.3", "0.9")]]
        moved = [[(str(float(x) / 2 + 0.25), str(float(y) / 2)) for x, y in strokes[0]]]
        from fractions import Fraction
        self.assertEqual(count_dots(scan_dots(strokes)), count_dots(scan_dots(moved, Fraction(1, 25))))

    def test_nothing(self):
        self.assertEqual(count_dots(scan_dots([])), [0] * 64)
        with self.assertRaises(ValueError):
            scan_dots([[]])

    def test_what_it_refuses(self):
        for strokes, pen in ([[("0.5", "0.5")]], 0), ([[("0.5", "0.5")]], 1), ([[("5000", "0")]], 0.08), ([[("0.5", "0.5")] * 4097], 0.08):
            for make in scan_dots, plain_dots:
                with self.assertRaises(ValueError):
                    make(strokes, pen)


if __name__ == "__main__" and "--write" in sys.argv:
    # Takes names and strokes from the file and works the numbers out again.
    head = [line for line in FILE.read_text().splitlines() if line.startswith("#")]
    body = ["\t".join([name, strokes, *answer(strokes)]) for name, strokes, *_ in rows()]
    FILE.write_text("\n".join(head + body) + "\n")
elif __name__ == "__main__":
    unittest.main()
