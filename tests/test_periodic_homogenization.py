import unittest
from pathlib import Path
from python.periodic_homogenization import periodic_layered_homogenization as h
def ints(s):return list(map(int,s.split(',')))
def qs(s):return [v.split('/') for v in s.split(',')]
keys=['effectiveConductivity','totalResistance','firstResistanceMoment','reciprocalContrast','initialFlux','effectiveInitialFlux','initialFluxDifference','initialFluxDifferenceBound','uniformErrorBound','maxSampleError']
sk=['x','value','effectiveValue','error','flux','resistancePrimitive']
class TestHomog(unittest.TestCase):
 def test_fixtures(self):
  for k in range(1,4):
   for line in (Path(__file__).parent/f'periodic-homogenization-{k}.txt').read_text().splitlines():
    a=line.split('|');r=h(ints(a[0]),ints(a[1]),*map(int,a[2:6]));self.assertEqual([r[k] for k in keys],qs(a[6]));self.assertEqual(len(r['samples']),int(a[7]));self.assertEqual(len(r['segments']),int(a[8]))
    for item in a[9].split(';'):
     i,v=item.split(':');self.assertEqual([r['samples'][int(i)][k] for k in sk],qs(v))
    for item in a[10].split(';'):
     i,v=item.split(':');x=v.split(',');s=r['segments'][int(i)];self.assertEqual([s[k] for k in ('period','phase','start','end','conductivity')],list(map(int,x[:5])));self.assertEqual([s[k] for k in ('gradientStart','gradientEnd','fluxBalanceResidual')],[v.split('/') for v in x[5:]])
    self.assertTrue(r['certificateValid'])
 def test_guards(self):
  for v in [([],[],1,0,1,0),([1],[2],1,0,1,0),([1,2],[0,3],1,0,1,0),([1,2],[2,65],1,0,1,0),([17,1],[2,3],1,0,1,0),([1,2],[2,3],65,0,1,0),([1,2],[2,3],1,True,1,0)]:
   with self.assertRaises(ValueError):h(*v)
  r=h([1,2,3],[5,5,5],64,-1000,1000,1000);self.assertEqual(r['uniformErrorBound'],['0','1']);self.assertEqual(r['maxSampleError'],['0','1'])
  self.assertEqual(h([1,1],[2,4],2,0,1,0)['maxSampleError'],['1','12']);self.assertEqual(h([1,1],[2,4],4,0,1,0)['maxSampleError'],['1','24'])
