import sys,unittest,math
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"python"))
from complex_maps import *

def pairs(a):return [tuple(a[i:i+2]) for i in range(0,len(a),2)]
def flatten(m):return [*m["value"],*m["derivative"]]
def evaluate(k,a):
    if k in ("add","mul","div"):return list({"add":complex_add,"mul":complex_multiply,"div":complex_divide}[k](*pairs(a)))
    if k in ("exp","sqrt","log"):return list({"exp":complex_exp,"sqrt":complex_sqrt,"log":complex_log}[k](a))
    if k=="poly":return flatten(complex_polynomial(pairs(a[3:]),a[:2]))
    if k=="rational":
        end=3+2*int(a[2]);return flatten(complex_rational(pairs(a[3:end]),pairs(a[end+1:]),a[:2]))
    if k=="mobius":return flatten(mobius_map(*pairs(a)))
    if k=="winding":return [winding_number(pairs(list(map(int,a[2:]))),tuple(map(int,a[:2])))]
    if k=="cut":return [int(contour_hits_cut(pairs(list(map(int,a)))))]
    if k=="contour":
        end=2+2*int(a[1]);v=pairs(list(map(int,a[2:end])));t=a[end+1:]
        terms=[(tuple(map(int,t[5*i:5*i+2])),tuple(t[5*i+2:5*i+4]),int(t[5*i+4])) for i in range(int(a[end]))]
        r=laurent_contour_integral(v,terms,int(a[0]));return [*r["integral"],*r["prediction"],r["minDistance"],r["truncationBound"],r["errorEstimate"],r["evaluations"],*r["windings"]]
    raise ValueError(k)
class ComplexTests(unittest.TestCase):
    def near(self,a,b,tol=2e-11):self.assertLessEqual(abs(a-b),tol*max(1,abs(b)),(a,b))
    def test_fixtures(self):
        for line in (Path(__file__).parent/"analysis/complex-fixtures.txt").read_text().splitlines():
            k,raw,expected=line.split("|");a=list(map(float,raw.split(",")))
            if expected=="error":
                with self.assertRaises(ValueError):evaluate(k,a)
                continue
            got=evaluate(k,a);want=list(map(float,expected.split(",")));self.assertEqual(len(got),len(want))
            for x,y in zip(got,want):self.near(x,y)
    def test_branches(self):
        self.assertEqual(complex_branch((-1,-0.)),"cut");self.assertEqual(complex_branch((0,0)),"zero")
        self.assertEqual(complex_branch((-1,1e-6)),"regular");self.near(complex_log((-1,-0.))[1],math.pi)
        self.assertLess(complex_log((-1,-1e-6))[1],0);self.near(complex_sqrt((-4,-0.))[1],2)
        self.assertEqual(complex_divide((1e100,1e-300),(1,0))[1],1e-300)
        tiny=math.ulp(0.)
        with self.assertRaisesRegex(ValueError,"Unresolved subnormal"):complex_divide((tiny,tiny),(1,1))
        with self.assertRaisesRegex(ValueError,"Unresolved subnormal"):complex_divide((1e100,0),(10,tiny))
        self.assertEqual(complex_divide((tiny,0),(1,0)),(tiny,0))
        self.assertEqual(complex_divide((tiny,tiny),(tiny,tiny)),(1,0))
        small=math.ulp(0.);r=math.sqrt(small);x,y=complex_sqrt((small,small))
        self.near(x/r,math.sqrt((math.sqrt(2)+1)/2));self.near(y/r,math.sqrt((math.sqrt(2)-1)/2))
        self.near(complex_log((small,small))[0],math.log(small)+math.log(math.sqrt(2)))
        q=(2,-1);s=complex_sqrt(q)
        for x,y in zip(complex_multiply(s,s),q):self.near(x,y)
        for x,y in zip(complex_log(complex_exp(q)),q):self.near(x,y)
    def test_convergence_and_derivative(self):
        a,b,c,d,z=(1,1),(2,0),(1,-1),(3,1),(-2,1);h=1e-5
        r=mobius_map(a,b,c,d,z);u=mobius_map(a,b,c,d,(z[0]+h,z[1]))["value"];v=mobius_map(a,b,c,d,(z[0]-h,z[1]))["value"]
        for j in (0,1):self.near((u[j]-v[j])/(2*h),r["derivative"][j],1e-8)
        e1=complex_multiply(r["derivative"],(1,0));e2=complex_multiply(r["derivative"],(0,1))
        self.near(sum(x*y for x,y in zip(e1,e2)),0);self.near(math.hypot(*e1),math.hypot(*e2))
        v=[(-2,-2),(2,-2),(2,2),(-2,2)];terms=[((0,0),(1,0),1)]
        r1=laurent_contour_integral(v,terms,16);r2=laurent_contour_integral(v,terms,32);e=abs(r2["integral"][1]-r2["prediction"][1])
        self.assertGreater(abs(r1["integral"][1]-r1["prediction"][1])/e,3.7);self.near(r2["errorEstimate"]/e,1,.01)
        self.near(laurent_contour_integral(v[::-1],terms,32)["integral"][1],-r2["integral"][1]);self.assertEqual(r2["minDistance"],2);self.assertLessEqual(e,r2["truncationBound"])
    def test_invalid(self):
        v=[(-2,-2),(2,-2),(2,2),(-2,2)]
        for fun,args in [(winding_number,(v,(2,0))),(winding_number,([(0,0),(1.1,2)],(0,0))),
                         (winding_number,([(0,0),(1000001,0)],(1,0))),(contour_hits_cut,([(0,0)],)),
                         (laurent_contour_integral,(v,[((2,0),(0,0),1)],16)),
                         (laurent_contour_integral,(v,[((0,0),(0,0),0)],16)),
                         (laurent_contour_integral,(v,[],16)),(complex_exp,((701,0),)),
                         (complex_multiply,((float("inf"),0),(0,0))),(complex_polynomial,([],(0,0)))]:
            with self.assertRaises(ValueError):fun(*args)
if __name__=="__main__":unittest.main()
