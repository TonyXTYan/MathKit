import unittest,math
from pathlib import Path
from python.constant_curvature_geodesics import sphere_geodesic,hyperbolic_geodesic
class GeodesicTest(unittest.TestCase):
    def test_fixtures(self):
        for row in (Path(__file__).parent/'fixtures/constant-curvature-geodesics.tsv').read_text().splitlines():
            mode,a,ref=row.split('|');args=list(map(float,a.split(',')));expected=list(map(float,ref.split(',')));v=(sphere_geodesic if mode=='s' else hyperbolic_geodesic)(*args)
            actual=sum([v[k] for k in ['startPosition','startTangent','startTransport','position','tangent','transverse','transport']],[])
            for x,y in zip(actual,expected):
                self.assertLessEqual(abs(x-y),1e-12*max(1,abs(y)),row);self.assertLessEqual(abs(x-y),v['errorIndicator'],row)
            self.assertLessEqual(v['maxResidual'],1e-8);self.assertEqual(v['signedDistance'],args[0]*args[4])
            for k in ['position','tangent','transport']:self.assertEqual(v[k+'RelativeResolved'],[abs(x)>1024*v['errorIndicator'] for x in v[k]])
    def test_guards(self):
        self.assertEqual(sphere_geodesic(1,0,0,0,math.pi/2,0)['position'],[0,0,1])
        self.assertEqual(hyperbolic_geodesic(1,2,0,0,-2,0)['position'],[1,0,0])
        for f,args in [(sphere_geodesic,(0,0,0,0,0,0)),(sphere_geodesic,(1,math.pi,0,0,0,0)),(sphere_geodesic,(1e-50,0,0,0,3e-274,0)),(sphere_geodesic,(1e-50,0,0,0,-3e-274,0)),(sphere_geodesic,(True,0,0,0,0,0)),(sphere_geodesic,(1,0,0,0,float('nan'),0)),(hyperbolic_geodesic,(1,4,0,0,2,0))]:
            with self.assertRaises(ValueError):f(*args)
        n=2.**-1022
        self.assertEqual(sphere_geodesic(1,0,0,0,n,0)['signedDistance'],n)
        with self.assertRaises(ValueError):sphere_geodesic(1,0,0,0,math.nextafter(n,0),0)
