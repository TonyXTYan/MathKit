import unittest
from pathlib import Path
from python.exact_hodge_star import hodge_star,hodge_metric_pairing,hodge_four_decompose
def vals(s):return list(map(int,s.split(',')))
class HodgeTest(unittest.TestCase):
    def test_fixtures(self):
        for l in (Path(__file__).parent/'fixtures/exact-hodge-star.tsv').read_text().splitlines():
            f=l.split('|')
            if f[0]=='s':
                sig,o,k,a,b=vals(f[1]),int(f[2]),int(f[3]),vals(f[4]),vals(f[5]);v=hodge_star(sig,o,k,a);p=hodge_metric_pairing(sig,o,k,a,b)
                self.assertEqual(v['star'],vals(f[6]),l);self.assertEqual(v['starSquared'],vals(f[7]));self.assertEqual(v['starSquaredSign'],int(f[8]));self.assertEqual(p['metricInner'],int(f[9]));self.assertEqual(p['wedgeTop'],int(f[10]));self.assertEqual(p['expectedTop'],int(f[10]));self.assertEqual([[z[k] for k in ['mask','complement','sign','metricSign']] for z in v['basis']],[vals(z) for z in f[11].split(';')]);self.assertFalse(any(p['wedgeProduct'][:-1]))
            else:
                v=hodge_four_decompose(int(f[1]),vals(f[2]))
                for k,j in [('star',3),('selfDualNumerator',4),('antiSelfDualNumerator',5)]:self.assertEqual(v[k],vals(f[j]))
                for k,j in [('normSquared',6),('selfNormNumerator',7),('antiNormNumerator',8)]:self.assertEqual(v[k],int(f[j]))
                self.assertEqual(v['dotNumerators'],0);self.assertEqual(v['denominator'],2);self.assertEqual(v['normDenominator'],4)
    def test_guards(self):
        a=[0]*16;a[3]=1
        self.assertEqual(hodge_star([-1,1,1,1],1,2,a)['starSquaredSign'],-1)
        self.assertEqual(hodge_star([-1,1,1,1],1,2,a)['star'][12],-1)
        self.assertEqual(hodge_metric_pairing([-1,1,1,1],-1,2,a,a)['wedgeTop'],1)
        b=[0,1,0,0]
        for args in [([],1,0,[1]),([0,1],1,1,b),([1,1],0,1,b),([1,1],1,3,b),([1,1],1,0,b),([1,1],1,1,[0,17,0,0]),([True,1],1,1,b),([1,1],1,1,[0,True,0,0])]:
            with self.assertRaises(ValueError):hodge_star(*args)
