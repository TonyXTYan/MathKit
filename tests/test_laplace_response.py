import unittest,math
from pathlib import Path
from python.laplace_response import *
from python.ode import rk4_step
def vals(s):return list(map(float,s.split(',')))
class LaplaceResponseTests(unittest.TestCase):
    def close(self,x,y,scale=None,label=''):
        if scale is None:scale=abs(y)
        self.assertTrue(math.isfinite(x) and abs(x-y)<=5e-12*scale+math.ulp(0.)*4,f'{label}: {x} vs {y}')
    def test_fixtures(self):
        for line in Path(__file__).with_name('laplace-response.tsv').read_text().splitlines():
            k,a,w=line.split('\t');v=vals(a)
            if k in ('poly','cos','sin'):
                got=laplace_exponential_polynomial(v[0],int(v[1]),v[2],v[3]) if k=='poly' else laplace_oscillation(k,*v)
                y=vals(w);scale=math.hypot(*y)
                for x,z in zip(got,y):self.close(x,z,scale,k+' '+a)
            elif k=='grid':
                head,contractive,ts,ys,zs=w.split(';');h,q=vals(head)
                grid=volterra_exponential_grid(*v[:4],int(v[4]))
                self.close(grid['step'],h);self.close(grid['homogeneousMultiplier'],q,max(1,abs(q)))
                self.assertEqual(grid['contractive'],contractive=='1')
                for key,s in [('times',ts),('values',ys),('auxiliary',zs)]:
                    y=vals(s);self.assertEqual(len(grid[key]),len(y))
                    for x,z in zip(grid[key],y):self.close(x,z,max(1,abs(z)),k+' '+a)
            else:
                fn={'green':causal_green,'conv':exponential_convolution,'ode':first_order_response,'volterra':volterra_exponential_response}[k]
                y,scale=vals(w);self.close(fn(*v),y,scale,k+' '+a)
    def test_guards(self):
        for f,args in [(laplace_exponential_polynomial,(0,0,0,1)),(laplace_exponential_polynomial,(0,0,1e-13,0)),
                       (laplace_exponential_polynomial,(0,9,1,0)),(laplace_oscillation,('tan',0,1,1,0)),
                       (laplace_oscillation,('cos',0,1,1e-13,1)),(causal_green,(1,10,-10)),
                       (first_order_response,(0,1,1,-1)),(volterra_exponential_response,(21,0,1,1)),
                       (volterra_exponential_grid,(0,0,1,0,1)),(volterra_exponential_grid,(0,0,1,1,4097)),
                       (exponential_convolution,(10**1000,0,1))]:
            with self.assertRaises(ValueError):f(*args)
        self.assertEqual(laplace_transform_info('poly',2,3)['poles'],[dict(point=(2,0),order=4)])
        self.assertEqual(laplace_transform_info('cos',-1,-4)['poles'],[dict(point=(-1,-4),order=1),dict(point=(-1,4),order=1)])
        self.assertEqual(laplace_transform_info('sin',2,0)['roc'],'all-complex')
        self.assertEqual(laplace_oscillation('sin',0,0,1e-15,0),(0.,0.))
    def test_convergence(self):
        exact=volterra_exponential_response(-1,0,.5,1)
        errors=[abs(volterra_exponential_grid(-1,0,.5,1,n)['values'][n]-exact) for n in (32,64,128,4096)]
        self.assertLess(errors[1],.6*errors[0]);self.assertLess(errors[2],.6*errors[1]);self.assertLess(errors[3],errors[2])
        self.close(volterra_exponential_response(20,20,-20,10),1.)
        self.close(volterra_exponential_response(-20,-20,-20,10),math.exp(-400))
        z=[0.];h=1/200
        for i in range(200):z=rk4_step(lambda t,q:[-1.6*q[0]+math.exp(t)],i*h,z,h)
        self.assertLess(abs(math.e+.4*z[0]-volterra_exponential_response(-2,1,.4,1)),1e-9)

    def test_cancellation(self):
        for a,b,y,t,w in [(20,4,-1/16,10,-1.471157917731375e16),
            (20,4,math.nextafter(-1/16,0),10,5.014026532944131e69),
            (20,4,math.nextafter(-1/16,-1),10,-1.002805306588826e70),
            (50,50,math.nextafter(-10,0),10,2.493280635911854e202),(1,math.nextafter(1,2),-1,1,3.0178990733754025e-16)]:
            self.close(first_order_response(a,b,y,t),w)
        self.close(volterra_exponential_response(0,-1/3,-1/3,3),2.042141129373855e-17)
        self.close(volterra_exponential_response(2.**-52,-1/3,-1/3,3),-1.0210705646869279e-16)
        for n,w in [(128,7.491690182865752e54),(512,5.246002563402891e-24),(4096,.006423346627642164)]:
            g=volterra_exponential_grid(20,20,-20,10,n);self.close(g["values"][n],w);self.assertEqual(g["contractive"],n!=128)
        q=volterra_exponential_grid(0,0,-1/3,3,1);self.close(q["homogeneousMultiplier"],2.**-54);self.close(q["values"][1],2.**-54)
        g=volterra_exponential_grid(0,0,-.3,10,3);self.close(g["homogeneousMultiplier"],3.700743415417188e-17);self.close(g["values"][3],5.068353820619274e-50)
        g=volterra_exponential_grid(-1,-1,-2,3,4);self.assertTrue(g["contractive"] and g["homogeneousMultiplier"]<0);self.close(g["values"][4],.003111691772991496)
        for k,a,v,s,w,im in [('cos',0,1,2,1e-16,-1.2e-17),('sin',0,1,1,1e-100,-5e-101),
            ('cos',0,1,1,1e-100,-2.5e-301),('cos',1e-100,1,1,1e-100,5e-201),
            ('sin',0,1e-12,1e-12,math.ulp(0.),-2.4703282292062327e-300),('cos',0,1,1e-12,1,-.25)]:
            self.close(laplace_oscillation(k,a,v,s,w)[1],im)
        adj=math.nextafter(20.,math.inf);self.close(laplace_exponential_polynomial(20,0,adj,1)[0],2.**-48)
        with self.assertRaises(ValueError):laplace_exponential_polynomial(20,0,adj,0)
        with self.assertRaises(ValueError):causal_green(1,10,-1e-100)
