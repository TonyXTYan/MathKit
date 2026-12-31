from pathlib import Path
import unittest
from python.shortest_path import shortest_path_certificate as solve, verify_shortest_path_certificate as verify
def vec(x):return [None if p=='-' else int(p) for p in x.split(',')]
class ShortestPathTest(unittest.TestCase):
    def test_fixtures(self):
        for l in (Path(__file__).parent/'fixtures/shortest-path.tsv').read_text().splitlines():
            ns,es,ds,ps,os=l.split('\t');n,s=vec(ns);e=[] if es=='-' else list(map(vec,es.split(';')));r=solve(n,e,s)
            self.assertEqual(r['distances'],vec(ds));self.assertEqual(r['parents'],vec(ps));self.assertEqual(r['settledOrder'],vec(os));self.assertTrue(verify(n,e,s,r['distances'],r['parents']))
            for i,p in enumerate(r['paths']):
                if r['distances'][i] is None:self.assertIsNone(p);continue
                vs=p['vertices'];self.assertEqual((vs[0],vs[-1]),(s,i));self.assertEqual(len(vs),len(set(vs)))
                self.assertEqual([e[k][:2] for k in p['edgeIds']],[vs[j:j+2] for j in range(len(vs)-1)])
                self.assertEqual(sum(e[k][2] for k in p['edgeIds']),r['distances'][i])
    def test_guards(self):
        e=[[0,1,0],[0,2,0],[1,2,0],[2,1,0],[1,1,0]]
        self.assertTrue(verify(4,e,0,[0,0,0,None],[None,0,2,None]))
        for d,p in [([0,0,0,None],[None,3,2,None]),([0,0,0,None],[None,4,1,None]),([0,None,0,None],[None,None,1,None]),([0,0,0,0],[None,0,1,None]),([0,1,0,None],[None,0,1,None])]:self.assertFalse(verify(4,e,0,d,p))
        for args in [(0,[],0),(33,[],0),(2,[[0,1,-1]],0),(2,[[0,1,1000001]],0),(2,[[0,1,True]],0),(2,[[0,1,0]],2)]:
            with self.assertRaises(ValueError):solve(*args)
            self.assertFalse(verify(*args,[],[]))
