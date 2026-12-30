import math,pathlib,unittest
from python.ode_pde_reference import *
class ReferenceTests(unittest.TestCase):
    def test_fixtures(self):
        for line in (pathlib.Path(__file__).parent/'numerical-analysis/ode-pde-fixtures.tsv').read_text().splitlines():
            op,*fields=line.split('\t');a,want,tol=[list(map(float,v.split(','))) for v in fields]
            if op=='logistic':got=[logistic_reference(*a)]
            elif op=='oscillator':got=damped_oscillator_reference(*a)
            elif op=='transport':got=upwind_transport(a[1:],a[0])
            elif op=='laplace':
                values,res=laplace_jacobi(a[2:],int(a[0]),int(a[1]));got=values+[res]
            else:
                b,c,n=a[:3];n=int(n);old,p=a[3:3+n],a[3+n:];b='periodic' if b else 'fixed'
                got=wave_start(p,old,c,b) if op=='start' else wave_step(old,p,c,b)
            self.assertEqual(len(got),len(want))
            for v,w,e in zip(got,want,tol):self.assertAlmostEqual(v,w,delta=e,msg=line)
    def test_domains_and_fixed_points(self):
        p=[0,1,2,3,0];before=p[:]
        self.assertEqual(upwind_transport(p,1),[0,0,1,2,3])
        self.assertEqual(upwind_transport(p,-1),[1,2,3,0,0])
        self.assertEqual(p,before)
        self.assertEqual(wave_step(p,p,0),p)
        self.assertEqual(wave_start([2,2,2],[0,0,0],1,'periodic'),[2,2,2])
        h=[i*i-j*j for i in range(5) for j in range(7)]
        self.assertEqual(laplace_jacobi(h,5,7),(h,0))
        for c in (math.nan,math.inf,1.0000001,-1.0000001,True):self.assertRaises(ValueError,upwind_transport,p,c)
        for c in (math.nan,math.inf,1.0000001,-1,math.ulp(0.)):self.assertRaises(ValueError,wave_step,p,p,c)
        self.assertRaises(ValueError,wave_step,[1,2,3],[1,2,3],.5)
        self.assertRaises(ValueError,wave_step,p,p,.5,'bad')
        self.assertRaises(ValueError,wave_start,p,[0,1,0],.5)
        self.assertRaises(ValueError,laplace_jacobi,p,3,3)
        self.assertRaises(ValueError,logistic_reference,-.1,1,1)
        self.assertRaises(ValueError,damped_oscillator_reference,1,0,0,1,1)
    def test_existing_rk4(self):
        from python.ode import rk4_step
        for initial,reference,rhs in (
            ([.2],[logistic_reference(.2,1.3,2)],lambda t,y:[1.3*y[0]*(1-y[0])]),
            ([1,.5],damped_oscillator_reference(1,.5,2,.4,2),lambda t,y:[y[1],-.8*y[1]-4*y[0]])):
            last=None
            for n in (16,32,64):
                y=initial;h=2/n
                for i in range(n):y=rk4_step(rhs,i*h,y,h)
                error=math.hypot(*(a-b for a,b in zip(y,reference)))
                if last is not None:self.assertTrue(12<last/error<20)
                last=error
