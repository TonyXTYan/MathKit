from pathlib import Path
import unittest
from python.exact_tensors import *
def parse(s):return [[int(v) for v in row.split(',')] for row in s.split(';')]
def flat(x):
    if isinstance(x,(tuple,list)):
        for y in x:yield from flat(y)
    else:yield x
class ExactTensorTests(unittest.TestCase):
    def test_fixtures(self):
        for line in (Path(__file__).parent/'fixtures/exact-tensors.tsv').read_text().splitlines():
            op,aa,bb,scale,want=line.split('|');a=parse(aa)
            if op=='contract':got=exact_tensor_contract(a,parse(bb))
            elif op=='kron':got=exact_tensor_kronecker(a,parse(bb))
            elif op=='commutator':got=list(exact_operator_commutator(a,parse(bb)).values())
            elif op=='reduction':got=list(exact_bipartite_reduction(a).values())
            else:
                r=exact_real_kraus_channel(a,[parse(k) for k in bb.split('!')],int(scale));got=list(r.values())
                self.assertEqual(sum(row[i] for i,row in enumerate(r['out'])),r['denominator'])
            self.assertEqual(','.join(map(str,flat(got))),want,op)
    def test_domain(self):
        for a in ([],[[True]],[[17]],[[0.5]],[[1],[2,3]],[[0]]):
            self.assertRaises(ValueError,exact_bipartite_reduction,a)
        self.assertRaises(ValueError,exact_tensor_contract,[[1,2]],[[1]])
        self.assertRaises(ValueError,exact_operator_commutator,[[1,2]],[[1,2]])
        self.assertRaises(ValueError,exact_real_kraus_channel,[[1]],[[[1]]],2)
        self.assertRaises(ValueError,exact_real_kraus_channel,[[1]],[[[1]],[[1],[0]]],2)
