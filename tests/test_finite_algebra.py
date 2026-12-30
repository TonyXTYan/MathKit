import unittest
from pathlib import Path
from python.finite_algebra import *
def vals(s):return list(map(int,s.split(','))) if s else []
def csv(a):return ','.join('-' if x is None else str(x) for x in a)
def mat(a):return ':'.join(map(csv,a))
def truth(x):return '1' if x else '0'
def group_args(s):
    n,g=s.split(';');return int(n),[vals(x) for x in g.split(':')] if g else []
class FiniteAlgebraTests(unittest.TestCase):
    def test_oracle(self):
        for l in Path(__file__).with_name('finite-algebra.tsv').read_text().splitlines():
            k,a,b,want=l.split('\t')
            if k=='group':
                g=finite_permutation_group(*group_args(a));self.assertTrue(check_finite_group_table(g['table'],g['identity'],g['inverses']))
                got='~'.join([mat(g['elements']),mat(g['table']),csv(g['inverses']),mat(g['orbits']),mat(g['conjugacyClasses']),truth(g['abelian'])])
            elif k=='subgroup':
                h=finite_permutation_subgroup(*group_args(a),vals(b));got='~'.join([truth(h['isSubgroup']),truth(h['normal']),mat(h['leftCosets']),mat(h['rightCosets']),'-' if h['quotientTable'] is None else mat(h['quotientTable'])])
            elif k=='compose':got=csv(permutation_compose(vals(a),vals(b)))
            elif k=='inverse':got=csv(permutation_inverse(vals(a)))
            elif k=='ring':
                r=finite_modular_ring(int(a));got='~'.join([mat(r['add']),mat(r['multiply']),csv(r['inverses']),csv(r['units']),truth(r['field'])])
            elif k=='ring-summary':
                r=finite_modular_ring(int(a));got='~'.join([csv(r['inverses']),csv(r['units']),truth(r['field'])])
                self.assertTrue(all((z is not None)==(exact_gcd(i,r['modulus'])==1) for i,z in enumerate(r['inverses'])))
            elif k=='mod':
                r=modular_arithmetic(*vals(a));got=csv(r[x] for x in ('a','b','sum','product','negative','gcd','inverse'))
            elif k=='gcd':got=str(exact_gcd(*vals(a)))
            else:self.fail(k)
            self.assertEqual(got,want,k+' '+a+' '+b)
    def test_invalid(self):
        for f,args in [
          (permutation_compose,([0,0],[0,1])),(permutation_inverse,([0,True],)),(finite_permutation_group,(2,[[0,1]]*13)),
          (finite_permutation_subgroup,(2,[[1,0]],[0,0])),(finite_permutation_subgroup,(2,[[1,0]],[2])),
          (modular_arithmetic,(1,0,0)),(finite_modular_ring,(65,)),(exact_gcd,(1000001,0)),
          (check_finite_group_table,([[0,1],[1,2]],0,[0,1]))]:
            with self.assertRaises(ValueError):f(*args)
        self.assertFalse(check_finite_group_table([[0,1,2],[1,0,1],[2,2,0]],0,[0,1,2]))
        self.assertFalse(check_finite_group_table([[0,1],[1,0]],1,[0,1]))
