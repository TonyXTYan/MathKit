import math,pathlib,unittest
from python.safeguarded import *
ROOT=[(lambda x:x*x-2,lambda x:2*x),(lambda x:math.cos(x)-x,lambda x:-math.sin(x)-1),(lambda x:x*x*x-7,lambda x:3*x*x),(lambda x:math.exp(x)-3,math.exp),(lambda x:x-.125,lambda x:1)]
QUAD=[lambda x:x**4,lambda x:x**5,math.sin,math.exp,lambda x:1/(1+x*x),lambda x:math.sin(4*math.pi*x)**2]
def vec(s):return list(map(float,s.split(',')))
class SafeguardedTests(unittest.TestCase):
 def test_fixtures(self):
    for row in (pathlib.Path(__file__).parent/'fixtures-safeguarded.txt').read_text().splitlines():
      v=row.split('|');k,a,b,c=v[:4]
      if k=='R':
        lo,hi,j=vec(b);f,df=ROOT[int(a)];r=root_bracket(f,lo,hi,['bisection','newton','secant'][int(j)],df,1e-12,0,128);z=float(c)
        self.assertIn(r['status'],('sampledZero','widthReached'));self.assertTrue(r['lo']-2e-15<=z<=r['hi']+2e-15);self.assertLessEqual(abs(r['estimate']-z),2e-12)
        self.assertEqual(r['evaluations'],len(r['trace'])+2)
      elif k=='Q':
        lo,hi=vec(b);r=adaptive_simpson(QUAD[int(a)],lo,hi,1e-9,8193,20,1);self.assertEqual(r['status'],'estimatedConverged');self.assertLess(abs(r['value']-float(c)),2e-9);self.assertLessEqual(r['estimatedError'],1e-9);self.assertEqual(r['evaluations'],4*r['acceptedPanels']+1)
      else:
        f=barycentric_interpolate if k=='B' else piecewise_linear;r=f(vec(a),vec(b),float(c));z=float(v[4]);self.assertLessEqual(abs(r['value']-z),2e-9*max(1e-290,abs(z)),row)
 def test_adverse(self):
    r=root_bracket(lambda x:(x-.5)**2,0,1);self.assertEqual(r['status'],'noSignChange');self.assertFalse(r['signBracket'])
    r=root_bracket(lambda x:-1 if x<.3 else 1,0,1,'secant',None,1e-12);self.assertEqual(r['status'],'widthReached');self.assertEqual(r['residual'],1)
    r=root_bracket(lambda x:-1 if x==1 else 1,1,math.nextafter(1,2),'bisection',None,0);self.assertEqual(r['status'],'stagnated');self.assertEqual(r['evaluations'],2)
    r=root_bracket(lambda x:float('nan') if x==.5 else x-.7,0,1);self.assertEqual(r['status'],'invalidEvaluation');self.assertIsNone(r['trace'][-1]['fx']);self.assertTrue(r['signBracket'])
    r=root_bracket(lambda x:x*x-2,0,2,'newton',lambda x:0,0,0,1);self.assertEqual(r['status'],'iterationLimit');self.assertEqual(r['trace'][0]['used'],'bisection')
    q=adaptive_simpson(QUAD[5],0,1,1e-9,8193,20,0);self.assertEqual(q['status'],'estimatedConverged');self.assertLess(abs(q['value']),1e-20)
    q=adaptive_simpson(QUAD[5],0,1,1e-9,8193,20,1);self.assertLess(abs(q['value']-.5),2e-9)
    q=adaptive_simpson(math.exp,0,1,1e-15,3);self.assertEqual(q['status'],'evaluationLimit');self.assertIsNone(q['estimatedError']);self.assertEqual(q['unresolvedPanels'],1)
    q=adaptive_simpson(math.exp,0,1,1e-15,8193,0);self.assertEqual(q['status'],'depthLimit')
    q=adaptive_simpson(lambda x:x,1e16,1e16+6);self.assertEqual(q['status'],'stagnated');self.assertIsNone(q['value'])
    q=adaptive_simpson(lambda x:float('nan') if x==.25 else 1,0,1);self.assertEqual(q['status'],'invalidEvaluation');self.assertIsNone(q['value'])
    q=adaptive_simpson(lambda x:1,1,1);self.assertEqual(q['value'],0);self.assertEqual(q['evaluations'],0)
    for f in [barycentric_interpolate,piecewise_linear]:
      self.assertEqual(f([0,4],[1e100,-3.333333333333333e99],3)['value'],1.2141680576410807e83);self.assertEqual(f([0,1],[-1,1],.5)['value'],0)
      with self.assertRaises(ValueError):f([0,1e100],[0,1e100],math.ulp(0.))
      with self.assertRaises(ValueError):f([0,0],[1,2],0)
    with self.assertRaises(ValueError):barycentric_interpolate([0,1e-10,1],[1,2,3],.5)
    with self.assertRaises(ValueError):barycentric_interpolate([0,1,2],[-1,1,3],.5)
    with self.assertRaises(ValueError):adaptive_simpson(lambda x:x,0,1,1e-8,True)
