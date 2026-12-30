import unittest,pathlib,math
from python.pivoted_factorizations import *
def arr(s):return list(map(float,s.split(',')))
def rows(a,n):return [a[i:i+n] for i in range(0,len(a),n)]
def norm(a):return math.hypot(*a)
def flat(A):return [v for r in A for v in r]
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def col(A,j):return [r[j] for r in A]
def near(a,b,t):return norm([x-y for x,y in zip(a,b)])<=t*max(1,norm(b))
class FactorTests(unittest.TestCase):
    def verify(self,A,f,qr):
        m,n=len(A),len(A[0]);k=min(m,n);S=[[x/f['scale'] for x in r] for r in A];L=f['Q' if qr else 'L'];U=f['R' if qr else 'U'];p=f['permutation']
        self.assertEqual(sorted(p),list(range(n if qr else m)));expected=[[S[i][p[j]] if qr else S[p[i]][j] for j in range(n)] for i in range(m)]
        self.assertTrue(near(flat([[dot(r,col(U,j)) for j in range(n)] for r in L]),flat(expected),2e-12));self.assertLess(f['factorResidual'],2e-12)
        if qr:
            self.assertTrue(near(flat([[dot(col(L,i),col(L,j)) for j in range(k)] for i in range(k)]),flat([[int(i==j) for j in range(k)] for i in range(k)]),2e-12));self.assertLess(f['orthogonalityResidual'],2e-12)
    def test_fixtures(self):
        cases=0
        for f in pathlib.Path('tests/fixtures').glob('pivoted-factorizations-*.txt'):
            for line in f.read_text().splitlines():
                cases+=1;p=line.split('|');m,n,tol=int(p[1]),int(p[2]),float(p[3]);A=rows(arr(p[4]),n)
                if p[0]=='q':
                    g=pivoted_qr(A,tol);self.verify(A,g,True);self.assertEqual(g['ambiguous'],bool(int(p[6])))
                    if not g['ambiguous']:self.assertEqual(g['rank'],int(p[5]))
                elif p[0]=='u':
                    g=pivoted_lu(A,tol);self.verify(A,g,False);self.assertEqual((g['fullRank'],g['ambiguous']),(bool(int(p[5])),bool(int(p[6]))))
                else:
                    b=arr(p[5]);g=(least_squares_qr if p[6]=='ls' else solve_pivoted_lu)(A,b,tol);ref=arr(p[7]);bs=max(map(abs,b)) or 1;ratio=bs/g['factor']['scale']
                    self.assertTrue(near([v/ratio for v in g['coefficients']],[v/ratio for v in ref],float(p[8])))
                    S=[[x/g['factor']['scale'] for x in r] for r in A];B=[v/bs for v in b];xs=[v/ratio for v in g['coefficients']];r=[v-dot(row,xs) for row,v in zip(S,B)];den=norm(flat(S))*norm(xs)+norm(B)
                    self.assertLess(abs(g['normalizedResidual']-(norm(r)/den if den else 0)),2e-12)
        self.assertEqual(cases,163)
    def test_guards(self):
        p=2**53
        for sign in (1,-1):
            A=[[sign*p,0],[0,sign*(p+1)]];f=pivoted_qr(A)
            self.assertEqual(f['permutation'],[0,1]);self.assertEqual(f['scale'],float(p))
            self.assertTrue(near(least_squares_qr(A,[p+1,-p])['coefficients'],[sign,-sign],1e-12))
        orth=least_squares_qr([[1],[0]],[0,1])
        self.assertEqual((orth['normalizedResidual'],orth['backwardError'],orth['orthogonalityResidual']),(1,None,0))
        for n in (16,32,64):
            A=[[1 if j==n-1 or i==j else -1 if i>j else 0 for j in range(n)] for i in range(n)];b=list(map(sum,A))
            self.assertEqual(pivoted_lu(A)['growthFactor'],2**(n-1))
            if n==16:self.assertTrue(near(solve_pivoted_lu(A,b)['coefficients'],[1]*n,1e-8))
            else:
                with self.assertRaisesRegex(ValueError,'backward error'):solve_pivoted_lu(A,b)
        I=[[1,0],[0,1]];self.assertEqual(pivoted_qr(I)['permutation'],[0,1]);self.assertEqual(pivoted_qr([[1,1],[2,2],[3,3]])['rank'],1)
        for A,b in [([[1,1],[2,2],[3,3]],[1,2,3]),([[1,0,0],[0,1,0]],[1,2]),([[1],[1],[1],[1]],[1e100,1,1,-1e100]),(I,[1])]:
            with self.assertRaises(ValueError):least_squares_qr(A,b)
        self.assertTrue(solve_pivoted_lu([[1,1],[0,1]],[1,1])['cancellationRisk']);self.assertEqual(least_squares_qr(I,[0,0])['coefficients'],[0,0])
        for sa,sb in [(1e-100,1e100),(1e100,1e-100)]:
            for solve in (solve_pivoted_lu,least_squares_qr):self.assertTrue(near([v/(sb/sa) for v in solve([[sa,0],[0,sa]],[sb,-sb])['coefficients']],[1,-1],1e-12))
        for A in [[],[[1],[2,3]],[[float('nan')]],[[float('inf')]],[[5e-324]],[[1e100,1e-100]],[[1]]*129]:
            with self.assertRaises(ValueError):pivoted_qr(A)
        for t in [0,-1,float('nan'),.51]:
            with self.assertRaises(ValueError):pivoted_qr(I,t)
        A=[[1. if i==j else .125 if j==i+1 else -.125 if i==j+1 else 0. for j in range(128)] for i in range(128)]
        self.verify(A,pivoted_qr(A),True);self.verify(A,pivoted_lu(A),False)
