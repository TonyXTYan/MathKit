import pathlib,unittest
from python.delta_scattering import *
def arr(s):return list(map(int,s.split(',')))
class DeltaScatteringTests(unittest.TestCase):
    def test_fixtures(self):
        for line in pathlib.Path('tests/fixtures/delta-scattering.txt').read_text().splitlines():
            p=line.split('|');r,t,m=map(arr,p[3:6]);ps=p[10].split(';')
            pole=None if p[10]=='none' else dict(poleImag=arr(ps[0]),bound=len(ps)==3,boundEnergy=arr(ps[1]) if len(ps)==3 else None,boundNormSquared=arr(ps[2]) if len(ps)==3 else None)
            self.assertEqual(delta_scattering(*map(int,p[:3])),dict(reflection=r,transmission=t,scattering=[[r,t],[t,r]],transfer=[[m[:3],m[3:6]],[m[6:9],m[9:12]]],flux=arr(p[6]),greenFree=arr(p[7]),greenOrigin=arr(p[8]),greenCorrection=arr(p[9]),pole=pole))
            self.assertEqual(delta_pole(int(p[1]),int(p[2])),pole)
    def test_guards(self):
        for a in [(0,1,1),(-1,1,1),(1,0,0),(1,0,-1),(10001,0,1),(1,10001,1),(1,1,10001),(1.5,1,1),(True,1,1),(1,float('nan'),1)]:
            with self.assertRaises(ValueError):delta_scattering(*a)
        for a in [(True,1),(0,0),(10001,1),(1,1.5)]:
            with self.assertRaises(ValueError):delta_pole(*a)
        self.assertEqual(delta_scattering(1,0,1)['greenCorrection'],[0,0,8])
        self.assertIsNone(delta_pole(0,1))
