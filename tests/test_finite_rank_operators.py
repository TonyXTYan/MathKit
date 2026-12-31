import unittest
from pathlib import Path
from python.finite_rank_operators import finite_rank_operator
FIELDS=['weights','inputNormSquared','testNormSquared','action','adjointAction','retainedAction','residualAction','pairing','adjointPairing','selfAdjointMismatch','retainedSelfAdjoint','hilbertSchmidtSquared','retainedHilbertSchmidtSquared','residualHilbertSchmidtSquared','actionNormSquared','residualActionNormSquared','actionBoundSquared','residualBoundSquared','actionBoundSlack','residualBoundSlack','rowCauchySlacks','residualRowCauchySlacks','truncationResidualHilbertSchmidtSquared']
V={0,3,4,5,6,20,21,22}
def ints(s):return list(map(int,s.split(',')))
class TestFiniteRank(unittest.TestCase):
 def test_fixtures(self):
  for k in range(1,4):
   for line in (Path(__file__).parent/f'finite-rank-operators-{k}.txt').read_text().splitlines():
    nn,mm,cs,fs,gs,*expected=line.split('|');n=int(nn);m=int(mm);a=ints(cs);C=[a[i*n:(i+1)*n] for i in range(n)];r=finite_rank_operator(C,ints(fs),ints(gs),m)
    for j,field in enumerate(FIELDS):
     e=expected[j];v=[x.split('/') for x in e.split(',')] if j in V else (None if e=='-' else ints(e)) if j==9 else e=='-' if j==10 else e.split('/')
     self.assertEqual(r[field],v)
    self.assertEqual(r['selfAdjoint'],expected[9]=='-');self.assertEqual(r['dimension'],n);self.assertEqual(r['retained'],m);self.assertTrue(r['certificateValid'])
 def test_domain(self):
  for args in [([],[],[],0),([[1,2]],[1],[1],0),([[1]],[1,2],[1],1),([[1001]],[1],[1],1),([[1]],[True],[1],0),([[1]],[1],[1],2),([[1]],[1],[1],.5)]:
   with self.assertRaises(ValueError):finite_rank_operator(*args)
  r=finite_rank_operator([[1000]*8 for _ in range(8)],[1000]*8,[1000]*8,8);self.assertEqual(r['actionBoundSlack'],['0','1']);self.assertEqual(r['residualBoundSquared'],['0','1'])
