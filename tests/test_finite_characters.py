import unittest
from pathlib import Path
from python.finite_characters import finite_representation,finite_character_decomposition
from python.finite_algebra import finite_permutation_group
def v(s):return s.split(',')
def ints(s):return list(map(int,v(s)))
def chunks(a,n):return [a[i:i+n] for i in range(0,len(a),n)]
def flat(a):return [x for r in a for x in r]
def rep(s):
    d,x=s.split(':');return chunks(chunks(chunks(ints(x),2),int(d)),int(d))
class CharacterTests(unittest.TestCase):
    def cert(self,x,f):
        d,c,cc,k,fa,no,ir=f.split('/')
        for a,b in [(x['dimension'],int(d)),(flat(x['character']),ints(c)),(flat(x['classCharacter']),ints(cc)),(x['kernel'],ints(k)),(x['faithful'],fa=='1'),(x['characterNorm'],int(no)),(x['irreducible'],ir=='1')]:self.assertEqual(a,b)
        self.assertTrue(x['certificateValid'])
    def test_reference(self):
        for k in range(1,5):
            for line in (Path(__file__).parent/f'finite-characters-{k}.tsv').read_text().splitlines():
                name,n,e,t,iv,rs,tar,cl,cs,tc,gram,o,sd,complete,reg,rm,tm=line.split('|');x=finite_character_decomposition(chunks(ints(t),int(n)),int(e),ints(iv),[rep(s) for s in rs.split(';')],rep(tar))
                self.assertEqual(x['order'],int(n));self.assertEqual(x['conjugacyClasses'],[ints(s) for s in cl.split(';')])
                for q,f in zip(x['representations'],cs.split(';')):self.cert(q,f)
                self.cert(x['target'],tc);self.assertEqual(flat(flat(x['innerProducts'])),v(gram))
                for a,b in [(x['orthonormal'],o=='1'),(x['sumSquaredDimensions'],int(sd)),(x['complete'],complete=='1'),(flat(x['regularCharacter']),ints(reg))]:self.assertEqual(a,b)
                self.assertTrue(x['certificateValid'])
                if rm=='-':
                    for k in ['regularMultiplicities','regularReconstruction','targetMultiplicities','targetReconstruction']:self.assertIsNone(x[k])
                else:
                    self.assertEqual(x['regularMultiplicities'],ints(rm));self.assertEqual(x['targetMultiplicities'],ints(tm));self.assertEqual(x['regularReconstruction'],x['regularCharacter']);self.assertEqual(x['targetReconstruction'],x['target']['character'])
    def test_domain(self):
        g=finite_permutation_group(3,[[1,0,2],[1,2,0]])
        R=[[[[int(p[j]==i),0] for j in range(3)] for i in range(3)] for p in g['elements']]
        x=finite_representation(g['table'],g['identity'],g['inverses'],R);self.assertTrue(x['faithful']);self.assertEqual(x['characterNorm'],2)
        t=[[0,1],[1,0]];iv=[0,1];r=[[[[1,0]]],[[[-1,0]]]]
        for q in [[],[[0,1],[0,0]],[[0,1],[1,2]]]:
            with self.assertRaises(ValueError):finite_representation(q,0,iv,r)
        for q in [[],[[[[1,0]]],[[[17,0]]]],[[[[1,0]]],[[[1.5,0]]]],[[[[1,0]]],[[[True,0]]]],[[[[1,0]]],[[[0,1]]]]]:
            with self.assertRaises(ValueError):finite_representation(t,0,iv,q)
        self.assertFalse(finite_character_decomposition(t,0,iv,[r])['complete'])
