import pathlib
import sys
import unittest
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/'python'))
from affine_forms import affine_chart_geometry as G,affine_chart_transition as T,affine_exterior_forms as F
def rows(obj):return [','.join(map(str,v if isinstance(v,list) else [v])) for v in obj.values()]
class AffineFormsTests(unittest.TestCase):
    def test_fixtures(self):
        lines=(pathlib.Path(__file__).parent/'fixtures'/'affine-forms.txt').read_text().splitlines()
        self.assertEqual(len(lines),150)
        for line in lines:
            f=line.split('|');n=5 if f[0]=='G' else 4
            self.assertEqual(rows({'G':G,'T':T,'F':F}[f[0]](*[list(map(int,a.split(','))) for a in f[1:n+1]])),f[n+1:],line)
    def test_bounds(self):
        I=[1,0,0,1];z=[0,0];f=[0,0,0,0,1,0]
        for j in ([1,2,2,4],[0]*4,[1,0,0,17],[1,0,0,float('nan')],[1,0,0,True],[1,0,0],[1,0,0,10**100]):
            with self.assertRaises(ValueError):G(j,z,z,z,z)
        with self.assertRaises(ValueError):T(I,z,[1,2,2,4],z)
        with self.assertRaises(ValueError):F(I,z,f,[0])
        self.assertEqual(rows(F([0,1,1,0],z,f,f))[-2:],['-1','-1'])
        self.assertEqual(G([16,15,15,14],z,z,z,z)['inverse'],['-14','15','15','-16'])
