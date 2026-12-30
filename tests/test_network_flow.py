import unittest
from pathlib import Path
from python.network_flow import *
def ints(s):return [] if s=='-' else list(map(int,s.split(',')))
def rows(s,n):
    a=ints(s);return [a[i:i+n] for i in range(0,len(a),n)]
def aug(s):
    if s=='-':return []
    out=[]
    for r in s.split('/'):
        p,i,d,b=r.split('~');out.append(dict(path=ints(p),edgeIds=ints(i),directions=ints(d),bottleneck=int(b)))
    return out
class NetworkFlowTests(unittest.TestCase):
    def test_fixtures(self):
        lines=Path(__file__).with_name('fixtures').joinpath('network-flow.txt').read_text().splitlines();self.assertEqual(len(lines),130)
        for line in lines:
            a,b,c,d,e,f,g=line.split('|');n,s,t=ints(a);edges=rows(b,3);r=max_flow_certificate(n,edges,s,t)
            self.assertEqual(r['flows'],ints(c));self.assertEqual([r['value'],r['cutCapacity']],ints(d));self.assertEqual(r['sourceSide'],ints(e));self.assertEqual(r['cutEdges'],ints(f));self.assertEqual(r['augmentations'],aug(g))
            self.assertTrue(verify_max_flow_certificate(n,edges,s,t,r['flows'],r['sourceSide'],r['value']));self.assertFalse(verify_max_flow_certificate(n,edges,s,t,r['flows'],r['sourceSide'],r['value']+1))
    def test_guards(self):
        e=[[0,1,1],[0,2,1],[1,3,1],[1,4,1],[2,3,1],[3,5,1],[4,5,1]];r=max_flow_certificate(6,e,0,5)
        self.assertEqual(r['value'],2);self.assertTrue(any(-1 in a['directions'] for a in r['augmentations']));self.assertEqual(r['flows'][2],0)
        p=[[0,1,3],[0,1,5],[1,0,16]];v=max_flow_certificate(2,p,0,1);self.assertEqual((v['value'],v['flows']),(8,[3,5,0]))
        for a in [(1,[],0,0),(11,[],0,1),(2,[],0,0),(2,[[0,0,1]],0,1),(2,[[0,1,17]],0,1),(2,[[0,1,-1]],0,1),(2,[[0,1,True]],0,1),(2,[[0,2,1]],0,1),(2,[[0,1,1]]*33,0,1),(2,[[0,1,1.5]],0,1)]:
            with self.assertRaises(ValueError):max_flow_certificate(*a)
        for a in [(2,p,0,1,[4,4,0],[0],8),(2,p,0,1,[3,5,0],[1],8),(2,p,0,1,[3,5,0],[0,0],8),(2,p,0,1,[3,5],[0],8),(2,p,0,1,[3,5,0],[0],7),(2,p,0,1,[3,5,-1],[0],9),(2,p,0,1,[3,5,0],[0],float('nan')),(3,[[0,1,3],[1,2,3]],0,2,[3,2],[0],3)]:
            self.assertFalse(verify_max_flow_certificate(*a))
        self.assertEqual(max_flow_certificate(2,[[0,1,16]]*32,0,1)['value'],512)
