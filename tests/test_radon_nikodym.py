import unittest
from pathlib import Path
from python.radon_nikodym import finite_radon_nikodym as decomp,finite_density_chain as chain,shrinking_interval_spike as spike
def ints(s):return [] if s=='-' else list(map(int,s.split(',')))
def q(s):return s.split('/')
def ds(s):return [None if v=='-' else q(v) for v in s.split(',')]
def ix(s):return None if s=='-' else int(s)
class TestRN(unittest.TestCase):
 def test_fixtures(self):
  for k in range(1,4):
   for line in (Path(__file__).parent/f'radon-nikodym-{k}.txt').read_text().splitlines():
    a=line.split('|')
    if a[0]=='d':
     r=decomp(ints(a[1]),ints(a[2]),ints(a[3]))
     keys=['muTotal','nuTotal','acMasses','singularMasses','acTotal','singularTotal','density','absoluteContinuityWitness','mutuallySingular','singularSupport','muNullAtoms','integral','acIntegral','singularIntegral','densityIntegral']
     expected=[a[4],a[5],a[6].split(','),a[7].split(','),a[8],a[9],ds(a[10]),ix(a[11]),a[12]=='1',ints(a[13]),ints(a[14]),a[15],a[16],a[17],a[16]]
     self.assertEqual([r[k] for k in keys],expected);self.assertEqual(r['absolutelyContinuous'],a[11]=='-');self.assertTrue(r['certificateValid'])
    elif a[0]=='c':
     r=chain(ints(a[1]),ints(a[2]),ints(a[3]));self.assertEqual(r['nuNotDominatedByMu'],ix(a[4]));self.assertEqual(r['rhoNotDominatedByNu'],ix(a[5]));self.assertEqual(r['certificateValid'],a[6]=='ok')
     if a[6]=='ok':self.assertEqual([r[k] for k in ('nuOverMu','rhoOverNu','rhoOverMu','product','zeroExtended')],[ds(a[7]),ds(a[8]),ds(a[9]),ds(a[10]),ints(a[11])])
     else:self.assertEqual(r['status'],'hypotheses-fail')
    else:
     r=spike(*map(int,a[1:7]));keys=['point','epsilon','value','supportMeasure','strictSuperlevelMeasure','integral','l1Norm','l2NormSquared','pointwiseZeroFrom','dominatorIntegralLowerBound']
     self.assertEqual([r[k] for k in keys],[q(a[7]),q(a[8]),a[9],q(a[10]),q(a[11]),q(a[12]),q(a[12]),q(a[13]),a[14],q(a[15])]);self.assertEqual(len(r['dyadicIntervals']),int(a[6]))
     for j,v in enumerate(r['dyadicIntervals']):self.assertEqual(v,dict(order=str(2**j),left=['1',str(2**(j+1))],right=['1',str(2**j)],integralLowerBound=['1','2']))
 def test_guards(self):
  for a in [([],[],[]),([0],[1],[1,2]),([0],[-1],[1]),([1000001],[0],[0]),([0],[0],[True])]:
   with self.assertRaises(ValueError):decomp(*a)
  for a in [(0,0,1,1,1,1),(1,2,1,1,1,1),(1,0,1,0,1,1),(1,0,1,1,1,21)]:
   with self.assertRaises(ValueError):spike(*a)
  self.assertEqual(decomp([0],[0],[1])['density'],[None]);self.assertEqual(chain([1],[0],[0])['zeroExtended'],[0])
