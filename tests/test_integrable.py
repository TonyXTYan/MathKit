import pathlib,unittest
from python.integrable import *
def arr(s):return list(map(int,s.split(',')))
def rows(a,n):return [a[i:i+n] for i in range(0,len(a),n)]
KEYS='u ux uxx uxxx ut nonlinear residual speed mass l2 hamiltonian'.split()
class TestsIntegrable(unittest.TestCase):
    def test_fixtures(self):
        for line in pathlib.Path('tests/fixtures/integrable.txt').read_text().splitlines():
            p=line.split('|')
            if p[0]=='toda':
                a,b,s=arr(p[1]),arr(p[2]),int(p[3]);n=len(b)
                self.assertEqual(toda_lax(a,b,s),dict(L=rows(arr(p[4]),n),B=rows(arr(p[5]),n),Ldot=rows(arr(p[6]),n),aDot=arr(p[7]),bDot=arr(p[8]),scale=s,derivativeScale=s*s,moments=rows(arr(p[9]),5),determinant=arr(p[10])))
            else:self.assertEqual(kdv_soliton(*map(int,p[1:4])),dict(zip(KEYS,rows(arr(p[4]),2))))
    def test_guards(self):
        for x in [([],[0],1),([0],[0,0],0),([101],[0,0],1),([True],[0,0],1),([0],[0,float('nan')],1)]:
            with self.assertRaises(ValueError):toda_lax(*x)
        for x in [(0,0,1),(1,2,1),(1,0,0),(21,0,1),(1,0,21),(1,0.5,1),(True,0,1)]:
            with self.assertRaises(ValueError):kdv_soliton(*x)
        self.assertEqual(toda_lax([0],[0,1],1)['determinant'],[0,1,0,1])
        self.assertEqual(kdv_soliton(1,1,1)['u'],[0,1])
