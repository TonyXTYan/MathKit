import unittest,math
from pathlib import Path
from python.complex_schmidt import complex_schmidt
def vec(s):return list(map(float,s.split(',')))
def ints(s):return list(map(int,s.split(',')))
def flat(x):return [v for z in x for v in z]
def mat(s,n):
    a=ints(s);z=[a[i:i+2] for i in range(0,len(a),2)];return [z[i:i+n] for i in range(0,len(z),n)]
class SchmidtTests(unittest.TestCase):
    def close(self,a,b,t=5e-12):
        self.assertEqual(len(a),len(b))
        for x,y in zip(a,b):self.assertLessEqual(abs(x-y),t*max(1,abs(y)),(x,y))
    def test_fixtures(self):
        for k in range(1,4):
            for line in (Path(__file__).parent/f'linear-algebra/complex-schmidt-fixtures-{k}.txt').read_text().splitlines():
                n,w,ga,gb,t,d,disc,r,repeat,purity,prob,e,u,v0,v1,tr=line.split('|');A=mat(w,int(n));x=complex_schmidt(A)
                self.assertEqual(flat(flat(x['gramA'])),ints(ga));self.assertEqual(flat(flat(x['gramB'])),ints(gb))
                for key,y in [('normSquared',int(t)),('determinantNumerator',int(d)),('minorSquareSum',int(d)),('discriminant',int(disc)),('rank',int(r)),('repeatedSpectrum',repeat=='1'),('purity',purity)]:self.assertEqual(x[key],y)
                self.close(x['probabilities'],vec(prob));self.close([x['entropyNats']],[float(e)]);self.close(flat(flat(x['left'])),vec(u));self.close(flat(x['right'][0]),vec(v0))
                if v1=='-':self.assertIsNone(x['right'][1])
                else:self.close(flat(x['right'][1]),vec(v1))
                self.close(flat(flat(x['rankOne'])),vec(tr));self.close(flat(flat(x['reconstructed'])),[v/math.sqrt(int(t)) for v in ints(w)])
                self.assertTrue(x['certificateValid']);self.assertLessEqual(x['fullResidualSquared'],1e-24)
    def test_domain(self):
        for a in [[],[[]],[[[0,0]],[[0,0]]],[[[17,0]],[[1,1]]],[[[1.5,0]],[[1,1]]],[[1],[2]],[[[True,0]],[[1,0]]]]:
            with self.assertRaises(ValueError):complex_schmidt(a)
        x=complex_schmidt([[[1,2]],[[2,1]]]);self.assertEqual(x['rank'],1);self.assertIsNone(x['right'][1]);self.assertEqual(x['left'][0][0][1],0);self.assertEqual(x['left'][1][0][1],0)
