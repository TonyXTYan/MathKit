import unittest
from pathlib import Path
from python.scale_conformal import *
def ints(s):return list(map(int,s.split(',')))
def rows(s,n):
    a=ints(s);return [a[i:i+n] for i in range(0,len(a),n)]
class ScaleConformalTests(unittest.TestCase):
    def test_fixtures(self):
        lines=Path(__file__).with_name('fixtures').joinpath('scale-conformal.txt').read_text().splitlines();self.assertEqual(len(lines),264)
        for line in lines:
            typ,a,b,c,*rest=line.split('|')
            if typ=='R':
                r=ising_decimation_certificate(*ints(a));self.assertEqual(r['rows'],rows(b,10));self.assertEqual(r['fixedPoints'],rows(c,4))
            elif typ=='C':
                r=projective_cross_ratio_certificate(ints(a),rows(b,2));self.assertEqual(r['transformed'],rows(c,2));self.assertEqual([r['determinant'],*r['wedgeProducts'],*r['transformedWedges'],*r['ratio'],*r['transformedRatio']],ints(rest[0]))
            elif typ=='T':
                r=two_point_weight_certificate(ints(a),*rows(b,2));self.assertEqual(r['transformed'],rows(c,2));self.assertEqual([r['determinant'],*r['correlator'],*r['transformedCorrelator'],*r['derivatives'][0],*r['derivatives'][1],*r['weighted']],ints(rest[0]))
            else:self.fail(typ)
    def test_guards(self):
        for a in [(1,0,0),(1,9,0),(9,8,0),(-9,8,0),(1,1,4),(1,1,-1),(True,1,0),(1,1,.5),(float('nan'),1,0)]:
            with self.assertRaises(ValueError):ising_decimation_certificate(*a)
        p=[[1,0],[0,1],[1,1],[2,1]];m=[1,0,0,1]
        for a,b in [([1,2,2,4],p),(m,[[0,0],*p[1:]]),(m,[[1,0],[2,0],*p[2:]]),(m,p[1:]),([5,0,0,1],p),(m,[[True,1],*p[1:]])]:
            with self.assertRaises(ValueError):projective_cross_ratio_certificate(a,b)
        for a in [(m,[1,0],[1,1]),([0,1,1,0],[0,1],[1,1]),(m,[1,1],[2,2]),([1,1,1,1],[1,1],[2,1]),(m,[0,0],[1,1])]:
            with self.assertRaises(ValueError):two_point_weight_certificate(*a)
        r=projective_cross_ratio_certificate([0,1,1,0],p);self.assertEqual(r['transformed'][1],[1,0])
        neg=ising_decimation_certificate(-1,2,3);self.assertEqual((neg['rows'][1][1],neg['rows'][3][8],neg['rows'][3][9]),(1,-8,128))
        self.assertEqual(ising_decimation_certificate(1,1,3)['rows'][3][8],8)
