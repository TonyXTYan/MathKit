import pathlib,unittest,math
from python.smooth_ad import smooth_graph
FIELDS=('values','tangent','second','outputValues','jvp','directionalSecond','vjp','hvp','weightedValue','weightedDirectionalSecond')
def flatten(r):return [v for k in FIELDS for v in (r[k] if isinstance(r[k],list) else [r[k]])]
def vector(s):return list(map(float,s.split(',')))
class TestSmoothAD(unittest.TestCase):
 def test_fixture(self):
    for row in (pathlib.Path(__file__).parent/'fixtures-smooth-ad.txt').read_text().splitlines():
      n,x,o,d,w,e=row.split('|');nodes=[]
      for s in n.split(';'):
        op,a,b=s.split(',');op=int(op);nodes.append([op,float(a) if op==0 else int(a),int(b)])
      r=smooth_graph(nodes,vector(x),list(map(int,o.split(','))),vector(d),vector(w));got=flatten(r);want=vector(e)
      self.assertEqual(len(got),len(want))
      for a,b in zip(got,want): self.assertLessEqual(abs(a-b),2e-10*max(1,abs(b)))
 def test_adverse(self):
    r=smooth_graph([[1,0,0],[9,0,0]],[-230],[1],[1],[1])
    for a in [r['outputValues'][0],r['jvp'][0],r['vjp'][0],r['hvp'][0],r['directionalSecond'][0]]:self.assertLess(abs(a/math.exp(-230)-1),1e-13)
    r=smooth_graph([[1,0,0]],[1],[0,0,0],[1],[1e100,1,-1e100]);self.assertEqual(r['vjp'],[1]);self.assertEqual(r['weightedValue'],1)
    r=smooth_graph([[1,0,0],[12,0,0],[12,0,2]],[0],[1,2],[2],[1,1]);self.assertEqual(r['directionalSecond'],[0,8])
    for n,x in [([[1,0,0],[6,0,0]],0),([[1,0,0],[10,0,0]],0),([[1,0,0],[11,0,0]],0),([[1,0,0],[12,0,-1]],0),([[1,0,0],[7,0,0]],2**20+1),([[1,0,0],[9,0,0]],231),([[0,1e-200,0],[0,1e-100,0],[4,0,1]],1),([[0,1e100,0],[0,2,0],[4,0,1]],1),([[2,0,0]],1),([[13,0,0]],1),([[1,0,0],[12,0,9]],1),([[0,float('nan'),0]],1),([[1,0,0]],True),([[1,False,0]],1)]:
      with self.assertRaises(ValueError):smooth_graph(n,[x],[len(n)-1],[1],[1])
    with self.assertRaises(ValueError):smooth_graph([[1,0,0]],[1],[1],[1],[1])
