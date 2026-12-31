import unittest,math
from pathlib import Path
from python.complex_theorems import *
def pt(s):return tuple(map(int,s.split(',')))
def pts(s):return [] if s=='-' else list(map(pt,s.split(';')))
def fs(s):return [] if s=='-' else [(p[:2],p[2]) for p in pts(s)]
def ex(p):return ','.join(map(str,p))
class ComplexTheoremsTests(unittest.TestCase):
    def close(self,a,b,t=1e-11):self.assertLessEqual(abs(a-b),t*max(1,abs(b)),(a,b))
    def test_refs(self):
        for line in (Path(__file__).parent/'fixtures/complex-theorems.txt').read_text().splitlines():
            a=line.split('|');v=pts(a[1])
            if a[0]=='C':
                args=(v,pts(a[2]),pt(a[3]),int(a[4]))
                if a[5]=='ERR':
                    with self.assertRaises(ValueError):polynomial_cauchy(*args)
                    continue
                r=polynomial_cauchy(*args);self.assertEqual(r['winding'],int(a[5]));self.assertEqual(';'.join(map(ex,r['taylorCoefficients'])),a[6])
                for key,b in zip(['coefficient','derivative','integralOverTwoPiI'],a[7:]):self.assertEqual(ex(r[key]),b)
                x,y=pt(a[9]);self.close(r['integral'][0],-2*math.pi*y);self.close(r['integral'][1],2*math.pi*x)
            elif a[0]=='A':
                args=(v,fs(a[2]),fs(a[3]))
                if a[4]=='ERR':
                    with self.assertRaises(ValueError):factored_argument_principle(*args)
                    continue
                r=factored_argument_principle(*args);self.assertEqual(ex([r['zerosWindingTotal'],r['polesWindingTotal'],r['argumentWinding']]),a[4])
                rows=[]
                for f in r['factors']:rows.append(ex([*f['point'],f['zeroMultiplicity'],f['poleMultiplicity'],f['canceledMultiplicity'],f['netMultiplicity'],'-' if f['winding'] is None else f['winding'],int(f['removableOnContour'])]))
                self.assertEqual(';'.join(rows) or '-',a[5]);self.assertEqual(factored_argument_principle(v,args[1][::-1],args[2][::-1]),r)
            else:
                args=(v,int(a[2]))
                if a[3]=='ERR':
                    with self.assertRaises(ValueError):polygon_monodromy(*args)
                    continue
                r=polygon_monodromy(*args);self.assertEqual(ex([r['winding'],r['endSheet'],r['sqrtSignChange']]),a[3])
                for key,b in zip(['deltas','phases'],a[4:]):
                    for u,w in zip(r[key],map(float,b.split(','))):self.close(u,w)
                for i,z in enumerate(r['values']):
                    q=v[i%len(v)];x,y=z['sqrt'];self.close(z['log'][0],math.log(math.hypot(*q)));self.close(z['log'][1],r['phases'][i]);self.assertLessEqual(abs(x*x-y*y-q[0]),4e-12*max(1,math.hypot(*q)));self.assertLessEqual(abs(2*x*y-q[1]),4e-12*max(1,math.hypot(*q)))
                self.assertEqual(r['values'][-1]['sqrt'],tuple(x*r['sqrtSignChange'] for x in r['values'][0]['sqrt']))
    def test_guards(self):
        v=pts('8,0;0,8;-8,0;0,-8');f=fs('8,0,2')
        self.assertTrue(factored_argument_principle(v,f,f)['factors'][0]['removableOnContour'])
        for func,args in [(factored_argument_principle,(v,f,fs('8,0,1'))),(factored_argument_principle,(v,[((0,0),0)],[])),(polynomial_cauchy,(v,[],(0,0),0)),(polynomial_cauchy,(v,[(0,0)],(33,0),0)),(polygon_monodromy,(v,33)),(polygon_monodromy,(pts('1,0;-1,0'),0))]:
            with self.assertRaises(ValueError):func(*args)
