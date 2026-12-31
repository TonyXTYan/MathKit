import unittest
from pathlib import Path
from python.reducible_markov import reducible_markov,absorbing_walk,exact_markov_prefix
def v(s):return s.split(',') if s else []
def ints(s):return list(map(int,v(s)))
def rows(s):return [v(r) for r in s.split(';')] if s else []
class TestMarkov(unittest.TestCase):
    def test_reference(self):
        for line in (Path(__file__).parent/'probability/reducible-markov-fixtures.txt').read_text().splitlines():
            w,m,k,c,t,b,h,e,a,p,g,d,ca,pa,l=line.split('|');W=[list(map(int,r)) for r in rows(w)];M=ints(m)
            x=reducible_markov(W,M);y=exact_markov_prefix(W,M,int(k))
            self.assertEqual(';'.join(','.join(map(str,z['states']))+':'+str(z['period'] or 0) for z in x['classes']),c)
            for q,r in [(x['transientStates'],ints(t)),(x['stationaryBasis'],rows(b)),(x['absorption'],rows(h)),(x['expectedStepsToClosed'],v(e)),(x['classWeights'],v(a)),(x['stationaryMixture'],v(p)),(y['distributions'],rows(d)),(y['cesaroAverage'],v(ca)),(y['postStepAverage'],v(pa))]:self.assertEqual(q,r)
            self.assertEqual(x['pointwiseConvergenceGuaranteed'],g=='1');self.assertEqual(y['commonRowDenominator'],l)
            self.assertTrue(x['certificateValid'] and y['certificateValid'])
    def test_domain(self):
        self.assertEqual(absorbing_walk(6,2,1,1)['expectedStepsToClosed'],['0','78/31','141/31','174/31','147/31','0'])
        for w in [[],[[0]],[[17]],[[1.5]],[[True]],[[1,0]]]:
            with self.assertRaises(ValueError):reducible_markov(w)
        with self.assertRaises(ValueError):exact_markov_prefix([[1]],[1],9)
        with self.assertRaises(ValueError):reducible_markov([[1]],[0])
    def test_phase_capacity(self):
        from fractions import Fraction
        W=[[0,1,0,3],[0,1,3,0],[0,3,1,0],[0,0,0,1]]
        self.assertTrue(reducible_markov(W,[1,0,0,0])['pointwiseConvergenceGuaranteed'])
        for n,d in enumerate(exact_markov_prefix(W,[1,0,0,0],8)['distributions'][1:],1):
            self.assertEqual(abs(Fraction(d[1])-Fraction(1,8)),Fraction(1,8)*Fraction(1,2)**(n-1))
        W=[[min(16,max(0,s-16*i)) for i in range(6)] for s in [89,83,79,73,71,67]]
        with self.assertRaisesRegex(ValueError,'capacity'):exact_markov_prefix(W,[1]*6,8)
