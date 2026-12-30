import pathlib,unittest,math
from python.csr_spectral import *
root=pathlib.Path(__file__).parent/'linear-algebra'
def unpack(a):
    n,m,k=map(int,a[:3]);o=4+n
    return dict(rows=n,cols=m,rowPtr=list(map(int,a[3:o])),columns=list(map(int,a[o:o+k])),values=list(map(int,a[o+k:o+2*k]))),a[o+2*k:]
def pack(a):return [a['rows'],a['cols'],len(a['values']),*a['rowPtr'],*a['columns'],*a['values']]
class CsrTests(unittest.TestCase):
    def test_exact(self):
        for line in (root/'csr-exact-fixtures.tsv').read_text().splitlines():
            op,args,want=line.split('\t');a,rest=unpack(list(map(int,args.split(','))));w=list(map(int,want.split(',')))
            if op=='matvec':got=csr_matvec_exact(a,rest)
            elif op=='transpose':got=pack(csr_transpose_exact(a))
            else:
                r=csr_rayleigh_certificate(a,rest);got=[*r['rayleigh'],*r['residualSquared'],r['normSquared'],int(r['exactEigenpair']),r['lower'],r['upper'],*r['image']]
            self.assertEqual(got,w,line[:200])
    def test_numeric(self):
        for line in (root/'csr-numeric-fixtures.tsv').read_text().splitlines():
            op,args,meta,want,tol=line.split('\t');a,rest=unpack(list(map(float,args.split(','))));status,it,lo,hi=meta.split(',')
            r=csr_power_sequence(a,list(map(int,rest[1:])),int(rest[0])) if op=='power' else csr_conjugate_gradient(a,list(map(int,rest[2:])),int(rest[0]),rest[1])
            self.assertEqual([r['status'],r['iterations'],r['lower'],r['upper']],[status,int(it),int(lo),int(hi)])
            got=r['vector']+[v for t in r['trace'] for v in (t['rayleigh'],t['residual'])] if op=='power' else r['solution']+[v for t in r['trace'] for v in (t['residual'],t['errorBound'])]
            w,e=list(map(float,want.split(','))),list(map(float,tol.split(',')))
            self.assertEqual(len(got),len(w))
            for u,v,t in zip(got,w,e):self.assertAlmostEqual(u,v,delta=t,msg=line[:200])
    def test_domains(self):
        a=dict(rows=2,cols=2,rowPtr=[0,2,4],columns=[0,1,0,1],values=[2,1,1,2])
        b=canonical_csr(a);b['values'][0]=0;self.assertEqual(a['values'][0],2)
        for change in (dict(rows=0),dict(rowPtr=[0,3,2]),dict(rowPtr=[1,2,4]),dict(columns=[0,0,0,1]),dict(columns=[1,0,0,1]),dict(columns=[0,2,0,1]),dict(values=[2,0,1,2]),dict(values=[2,1.1,1,2]),dict(values=[2,math.nan,1,2])):
            self.assertRaises(ValueError,canonical_csr,dict(a,**change))
        self.assertRaises(ValueError,csr_rayleigh_certificate,a,[0,0])
        self.assertRaises(ValueError,csr_rayleigh_certificate,dict(a,values=[2,1,2,2]),[1,1])
        self.assertRaises(ValueError,csr_rayleigh_certificate,dict(a,values=[1001,1,1,2]),[1,1])
        self.assertRaises(ValueError,csr_power_sequence,a,[1,1],129)
        self.assertRaises(ValueError,csr_power_sequence,a,[0,0],1)
        self.assertRaises(ValueError,csr_conjugate_gradient,dict(a,values=[1,1,1,2]),[1,2],3,1e-8)
        self.assertRaises(ValueError,csr_conjugate_gradient,a,[1,2],3,0)
        self.assertRaises(ValueError,csr_conjugate_gradient,a,[1,2],3,math.nan)
        self.assertEqual(csr_matvec_exact(dict(rows=2,cols=3,rowPtr=[0,0,0],columns=[],values=[]),[1,2,3]),[0,0])
