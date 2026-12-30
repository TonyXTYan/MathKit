import pathlib,sys,unittest
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/'python'))
from finite_polynomial import polynomial_division as D,buchberger_certificate as B,quadratic_extension as Q
def csv(a):return ','.join(map(str,a))
def ps(a):return ';'.join(csv(v) for v in a) if a else '-'
def pss(a):return '~'.join(ps(v) for v in a)
def pc(c):return ':'.join([csv(c['pair']),ps(c['sPolynomial']),pss(c['quotients']),ps(c['remainder']),str(c['steps'])])
def cs(c):return '/'.join(pc(v)+':'+str(v['scaleFactor'])+':'+str(v['addedIndex']) for v in c) if c else '!'
def pcs(c):return '/'.join(pc(v) for v in c) if c else '!'
def rd(r):return [ps(r['normalizedDividend']),pss(r['normalizedDivisors']),pss(r['quotients']),ps(r['remainder']),str(r['steps'])]
def rb(r):return [pss(r['normalizedGenerators']),csv(r['initialScales']),pss(r['basis']),cs(r['construction']),pcs(r['pairs']),ps(r['normalizedTarget']),pss(r['targetQuotients']),ps(r['targetRemainder']),str(r['targetSteps']),str(int(r['member']))]
def rq(r):return [csv(r[k]) for k in ('modulus','left','right','sum','product','leftConjugate','rightConjugate','leftFrobenius','rightFrobenius','traces','norms')]+['null' if r[k] is None else csv(r[k]) for k in ('leftInverse','rightInverse')]
def ints(s):return list(map(int,s.split(',')))
def inp(s):return [] if s=='-' else [ints(v) for v in s.split(';')]
def inps(s):return [inp(a) for a in s.split('~')]
degreeCap=[[[3,1,1],[1,1,4],[4,1,2],[1,4,1],[4,0,2],[3,2,1]],[[1,4,2],[2,2,1],[1,0,2],[1,5,4],[2,4,3],[0,3,2]],[[6,0,4],[4,2,2],[1,5,2],[0,5,1],[0,2,1],[0,4,2]]]
basisCap=[[[2,1,3],[0,1,2],[0,0,2],[2,2,2]],[[2,2,5],[0,1,1],[2,1,5],[4,0,4]],[[0,0,2],[4,0,5],[0,1,5],[0,3,1]]]
class FinitePolynomialTests(unittest.TestCase):
    def test_fixtures(self):
        lines=(pathlib.Path(__file__).parent/'fixtures'/'finite-polynomial.txt').read_text().splitlines();self.assertEqual(len(lines),120)
        for line in lines:
            f=line.split('|');p=int(f[1])
            if f[0]=='D':self.assertEqual(rd(D(p,inp(f[2]),inps(f[3]))),f[4:])
            elif f[0]=='B':self.assertEqual(rb(B(p,inps(f[2]),inp(f[3]))),f[4:])
            else:self.assertEqual(rq(Q(p,ints(f[2]),ints(f[3]),ints(f[4]))),f[5:])
    def test_guards(self):
        for p in (1,4,33,True,3.5,10**100):
            with self.assertRaises(ValueError):D(p,[],[[[0,0,1]]])
        for f in ([[6,1,1]],[[0,0,3]],[[0,0,True]],[[0,0,float('nan')]],[[0,0]],[[0,0,1]]*33):
            with self.assertRaises(ValueError):D(3,f,[[[0,0,1]]])
        with self.assertRaises(ValueError):D(3,[],[[]])
        with self.assertRaises(ValueError):D(3,[],[[[1,1,1],[1,1,-1]]])
        with self.assertRaises(ValueError):B(3,[[]],[])
        with self.assertRaisesRegex(ValueError,"resource cap: total degree"):B(5,degreeCap,[])
        with self.assertRaisesRegex(ValueError,"resource cap: basis size"):B(7,basisCap,[])
        with self.assertRaises(ValueError):Q(2,[0,1],[0,0],[0,1])
        with self.assertRaises(ValueError):Q(3,[0,0],[0,0],[0,0])
        with self.assertRaises(ValueError):Q(2,[1,1],[True,0],[0,1])
        self.assertEqual(Q(2,[1,1],[0,1],[0,1])['product'],[1,1]);self.assertIsNone(Q(2,[1,1],[0,0],[0,1])['leftInverse'])
        self.assertFalse(B(3,[[[1,0,1]],[[0,1,1]]],[[0,0,1]])['member'])
