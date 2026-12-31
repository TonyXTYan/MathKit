import unittest
from pathlib import Path
from python.integral_homology_smith import smith_normal_form,integral_chain_homology
def vals(s):return [] if s=='-' else list(map(int,s.split(',')))
def mat(r,c,data):return dict(rows=r,cols=c,data=data)
def mm(a,b):
    assert a['cols']==b['rows']
    return mat(a['rows'],b['cols'],[sum(a['data'][i*a['cols']+k]*b['data'][k*b['cols']+j] for k in range(a['cols'])) for i in range(a['rows'])for j in range(b['cols'])])
def eye(n):return mat(n,n,[int(i==j) for i in range(n)for j in range(n)])
class SmithTest(unittest.TestCase):
    def verify(self,s,a):
        u,ui,v,vi,d=[s[k] for k in ['rowTransform','rowInverse','columnTransform','columnInverse','diagonalMatrix']]
        self.assertEqual(mm(mm(u,a),v),d);self.assertEqual(mm(u,ui),eye(a['rows']));self.assertEqual(mm(ui,u),eye(a['rows']));self.assertEqual(mm(v,vi),eye(a['cols']));self.assertEqual(mm(vi,v),eye(a['cols']))
        b=mat(a['rows'],a['cols'],a['data'].copy());c=b['cols'];r=b['rows'];x=b['data']
        for op in s['operations']:
            i,j,q=op['target'],op['source'],op['multiple'];kind=op['kind']
            if kind=='row-swap':
                for k in range(c):x[i*c+k],x[j*c+k]=x[j*c+k],x[i*c+k]
            elif kind=='column-swap':
                for k in range(r):x[k*c+i],x[k*c+j]=x[k*c+j],x[k*c+i]
            elif kind=='row-add':
                for k in range(c):x[i*c+k]+=q*x[j*c+k]
            elif kind=='column-add':
                for k in range(r):x[k*c+i]+=q*x[k*c+j]
            elif kind=='row-negate':
                for k in range(c):x[i*c+k]=-x[i*c+k]
            else:self.fail('unknown op')
        self.assertEqual(b,d)
    def test_fixtures(self):
        for l in (Path(__file__).parent/'fixtures/integral-homology-smith.tsv').read_text().splitlines():
            f=l.split('|')
            if f[0]=='s':
                r,c=int(f[1]),int(f[2]);a=vals(f[3]);v=smith_normal_form(r,c,a);self.assertEqual(v['diagonal'],vals(f[4]),l);self.verify(v,mat(r,c,a))
            elif f[0]=='x':
                with self.assertRaisesRegex(ValueError,'cap'):smith_normal_form(int(f[1]),int(f[2]),vals(f[3]))
            else:
                p,n,q=map(int,f[1:4]);a,b=vals(f[4]),vals(f[5]);v=integral_chain_homology(p,n,q,a,b);lo,up=mat(p,n,a),mat(n,q,b)
                self.assertEqual([v['rankLower'],v['rankUpper'],v['freeRank']],list(map(int,f[6:9])));self.assertEqual(v['torsion'],vals(f[9]));self.verify(v['lowerSmith'],lo);self.verify(v['quotientSmith'],v['imageCoordinates'])
                self.assertFalse(any(mm(lo,v['kernelBasis'])['data']));self.assertFalse(any(mm(lo,v['quotientGenerators'])['data']))
                for z in v['relations']:self.assertEqual(mm(up,mat(q,1,z['witness']))['data'],[x*z['order'] for x in z['generator']])
    def test_guards(self):
        self.assertEqual(smith_normal_form(2,2,[2,0,0,3])['diagonal'],[1,6]);self.assertEqual(integral_chain_homology(0,1,1,[],[2])['torsion'],[2]);self.assertEqual(integral_chain_homology(0,3,0,[],[])['freeRank'],3)
        for a in [(6,1,[0]*6),(2,2,[1]),(1,1,[33]),(1,1,[True])]:
            with self.assertRaises(ValueError):smith_normal_form(*a)
        with self.assertRaises(ValueError):integral_chain_homology(1,1,1,[1],[1])
