import unittest
from pathlib import Path
from python.calculus import (
    polynomial_value, polynomial_jet, derivative_coefficients, antiderivative_coefficients,
    polynomial_integral, newton_coefficients, evaluate_newton, trapezoid, simpson,
)


class TestCalculus(unittest.TestCase):
    def near(self,a,b):
        self.assertLessEqual(abs(a-b),1e-12*max(1,abs(b)),(a,b))

    def vec(self,a,b):
        self.assertEqual(len(a),len(b))
        for u,v in zip(a,b):
            self.near(u,v)

    def test_shared_fixtures(self):
        parse=lambda t:list(map(float,t.split(",")))
        for line in (Path(__file__).with_name("calculus-fixtures.tsv")).read_text().splitlines():
            if not line or line.startswith("#"):
                continue
            kind,*r=line.split("\t")
            if kind=="poly":
                cs,t,a,b,v,d,e,q=r;c=parse(cs);t,a,b,v,d,e,q=map(float,[t,a,b,v,d,e,q])
                self.vec(polynomial_jet(c,t),[v,d,e])
                self.near(polynomial_value(c,t),v)
                self.near(polynomial_value(derivative_coefficients(c),t),d)
                self.near(polynomial_value(derivative_coefficients(derivative_coefficients(c)),t),e)
                self.vec(derivative_coefficients(antiderivative_coefficients(c)),c)
                self.near(polynomial_integral(c,a,b),q)
                self.near(polynomial_integral(c,b,a),-q)
            elif kind=="interp":
                ns,ys,t,cs,p=r;x,y=parse(ns),parse(ys);c=newton_coefficients(x,y)
                self.vec(c,parse(cs));self.near(evaluate_newton(x,c,float(t)),float(p))
                for z,v in zip(x,y):self.near(evaluate_newton(x,c,z),v)
            elif kind=="quad":
                cs,a,b,n,tr,si=r;c=parse(cs);f=lambda x:polynomial_value(c,x)
                self.near(trapezoid(f,float(a),float(b),int(n)),float(tr))
                self.near(simpson(f,float(a),float(b),int(n)),float(si))
            else:self.fail(kind)

    def test_refinement_endpoints_scale(self):
        e1,e2=[trapezoid(lambda x:x*x,0,1,n)-1/3 for n in [8,16]]
        self.near(e1/e2,4)
        e1,e2=[simpson(lambda x:x**4,0,1,n)-1/5 for n in [8,16]]
        self.near(e1/e2,16)
        self.assertEqual(polynomial_integral([1],1e16,1e16+2),2)
        self.assertEqual(derivative_coefficients([2]),[0])
        self.assertEqual(trapezoid(lambda x:self.fail("zero width sampled"),3,3,1),0)
        seen=[]
        self.near(simpson(lambda x:seen.append(x) or 2,-1,1,4),4)
        self.assertEqual(seen,[-1,-0.5,0,0.5,1])
        self.near(trapezoid(lambda x:1e308,0,0.1,100),1e307)

    def test_invalid(self):
        cases=[
            lambda:polynomial_jet([],1),lambda:polynomial_jet([float("nan")],1),
            lambda:polynomial_value([1e308,1e308],2),lambda:polynomial_jet([True],1),
            lambda:polynomial_integral([1],-1e308,1e308),lambda:polynomial_jet([1],float("nan")),
            lambda:newton_coefficients([0,-0.0],[1,2]),lambda:newton_coefficients([0],[1,2]),
            lambda:newton_coefficients([-1e308,1e308],[1,2]),lambda:evaluate_newton([0,1],[1],0),
            lambda:simpson(lambda x:x,0,1,1),lambda:simpson(lambda x:x,0,1,1.5),
            lambda:simpson(lambda x:x,0,1,1000001),lambda:trapezoid(lambda x:x,1e16,1e16+2,2),
            lambda:trapezoid(lambda x:float("inf"),0,1,1),lambda:simpson(lambda x:1e308,0,2,2),
        ]
        for f in cases:
            with self.assertRaises(ValueError):f()

    def test_under_resolved_grid_and_scale(self):
        from math import ulp
        from sys import float_info
        a,b=1e16,1e16+6
        for rule in (trapezoid,simpson):
            with self.assertRaisesRegex(ValueError,"materially unequal"):
                rule(lambda x:x-a,a,b,2)
            with self.assertRaisesRegex(ValueError,"materially unequal"):
                rule(lambda x:x-a,b,a,2)
            with self.assertRaisesRegex(ValueError,"Weighted quadrature term"):
                rule(lambda x:ulp(0.0),0,1e308,8)
            with self.assertRaisesRegex(ValueError,"Weighted quadrature term"):
                rule(lambda x:float_info.min,1e308,0,8)
            self.near(rule(lambda x:1+x,0,1,10000),1.5)
            self.near(rule(lambda x:1+x,1,0,10000),-1.5)
            self.assertEqual(rule(lambda x:0,0,1e308,8),0)
        for v in (ulp(0.0),3*ulp(0.0),-ulp(0.0),-3*ulp(0.0)):
            with self.assertRaisesRegex(ValueError,"Primitive coefficient"):
                antiderivative_coefficients([0,v])
            with self.assertRaisesRegex(ValueError,"Primitive coefficient"):
                polynomial_integral([0,v],0,1e162)
            with self.assertRaisesRegex(ValueError,"Primitive coefficient"):
                polynomial_integral([0,v],1e162,0)
        self.assertEqual(antiderivative_coefficients([ulp(0.0),0]),[0,ulp(0.0),0])
        self.assertEqual(polynomial_integral([0,ulp(0.0)],1,1),0)


if __name__=="__main__":
    unittest.main()
