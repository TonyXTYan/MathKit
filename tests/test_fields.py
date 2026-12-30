import sys,unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"python"))
from fields import *
from implicit import gradient,hessian
def evaluate(k,a):
    j=0
    def take(n):
        nonlocal j;r=a[j:j+n];j+=n;return r
    def scalar():return take(1)[0]
    def poly(n):return [take(n+1) for _ in range(scalar())]
    def field(n):return [poly(n) for _ in range(n)]
    def stokes(r):return [r["circulation"],r["curlIntegral"],*r["circulationEdges"]]
    if k=="jet":
        n=scalar();x=take(n);r=multivariable_polynomial_jet(poly(n),x)
        return [r["value"],*r["gradient"],*[v for row in r["hessian"] for v in row]]
    if k=="direction":
        n=scalar();x=take(n);d=take(n);r=polynomial_directional(poly(n),x,d);return [r["derivative"],r["tangent"]]
    if k=="field":
        n=scalar();x=take(n);r=field_jet(field(n),x)
        return [*r["value"],*[v for row in r["jacobian"] for v in row],r["divergence"],*r["curl"],r["determinant"]]
    if k=="integral":
        n=scalar();lo=take(n);hi=take(n);return [polynomial_box_integral(poly(n),lo,hi)]
    if k=="rect":
        lo=take(2);hi=take(2);o=scalar();r=rectangle_theorems(field(2),lo,hi,o)
        return [*stokes(r),r["flux"],r["divergenceIntegral"],*r["fluxEdges"]]
    if k=="box":
        lo=take(3);hi=take(3);o=scalar();r=box_theorem(field(3),lo,hi,o);return [r["flux"],r["divergenceIntegral"],*r["faceFlux"]]
    if k=="stokes":
        axis=scalar();z=scalar();lo=take(2);hi=take(2);o=scalar();return stokes(stokes_rectangle(field(3),axis,z,lo,hi,o))
    raise ValueError(k)
class FieldTests(unittest.TestCase):
    def test_fixtures(self):
        for line in (Path(__file__).parent/"analysis/fields-fixtures.txt").read_text().splitlines():
            k,raw,expected=line.split("|")
            self.assertEqual(evaluate(k,list(map(int,raw.split(",")))),expected.split(","),line)
    def test_finite_difference(self):
        p=[[2,2,1],[-3,0,2],[4,1,0],[1,0,0]];point=[2,-1]
        def f(v):
            x,y=v;return 2*x*x*y-3*y*y+4*x+1
        exact=multivariable_polynomial_jet(p,point)
        for x,y in zip(gradient(f,point),exact["gradient"]):self.assertAlmostEqual(x,int(y),places=6)
        for a,b in zip(hessian(f,point),exact["hessian"]):
            for x,y in zip(a,b):self.assertLess(abs(x-int(y)),1e-5)
        self.assertEqual(multivariable_polynomial_jet([[1,2,0],[-1,0,2]],[0,0]),dict(value="0",gradient=["0","0"],hessian=[["2","0"],["0","-2"]]))
        self.assertEqual(polynomial_box_integral([[1,4,0]],[0,0],[1,1]),"1/5")
    def test_orientation_and_domain(self):
        rot=[[[-1,0,1]],[[1,1,0]]];r=rectangle_theorems(rot,[0,0],[2,3])
        self.assertEqual((r["circulation"],r["curlIntegral"],r["flux"]),("12","12","0"))
        self.assertEqual(rectangle_theorems(rot,[0,0],[2,3],-1)["circulation"],"-12")
        f=[[],[[-1,0,0,1]],[[1,0,1,0]]]
        self.assertEqual(stokes_rectangle(f,0,2,[0,0],[2,3])["circulation"],"12")
        self.assertEqual(stokes_rectangle(f,0,2,[0,0],[2,3],-1)["curlIntegral"],"-12")
        for fun,args in [(multivariable_polynomial_jet,([[1,1,4]],[0,0])),(multivariable_polynomial_jet,([[1,-1,0]],[0,0])),
                         (multivariable_polynomial_jet,([[1001,0,0]],[0,0])),(multivariable_polynomial_jet,([[1,0,0]],[101,0])),
                         (multivariable_polynomial_jet,([[1,0,0]]*65,[0,0])),(field_jet,([[]],[0,0])),
                         (polynomial_directional,([],[0,0],[1,2,3])),(rectangle_theorems,(rot,[0,0],[0,2])),
                         (rectangle_theorems,(rot,[0,0],[1,1],0)),(stokes_rectangle,(f,3,0,[0,0],[1,1])),
                         (stokes_rectangle,(f,0,101,[0,0],[1,1]))]:
            with self.assertRaises(ValueError):fun(*args)
if __name__=="__main__":unittest.main()
