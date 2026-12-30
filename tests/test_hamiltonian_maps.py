import unittest
from pathlib import Path
from python.hamiltonian_maps import *
from python.symplectic import velocity_verlet_step
def ints(s):return [] if s=='-' else list(map(int,s.split(',')))
def rows(s,n):
    a=ints(s);return [a[i:i+n] for i in range(0,len(a),n)]
class HamiltonianMapTests(unittest.TestCase):
    def test_fixtures(self):
        lines=Path(__file__).with_name('fixtures').joinpath('hamiltonian-maps.txt').read_text().splitlines();self.assertEqual(len(lines),210)
        for line in lines:
            typ,a,*rest=line.split('|')
            if typ=='B':self.assertEqual(planar_poisson_bracket(rows(a,3),rows(rest[0],3)),rows(rest[1],3))
            elif typ=='R':
                with self.assertRaises(ValueError):canonical_shear_orbit(*ints(a))
            elif typ=='S':
                r=canonical_shear_orbit(*ints(a));self.assertEqual(r['rows'],rows(rest[0],8))
                if rest[1]=='-':self.assertIsNone(r['finiteTimeLogStretch'])
                else:self.assertAlmostEqual(r['finiteTimeLogStretch'],float(rest[1]),delta=1e-12)
            elif typ=='H':
                r=harmonic_step_certificate(*ints(a));self.assertEqual(r['verlet'],rows(rest[0],6));self.assertEqual(r['euler'],rows(rest[1],6))
                q,p,n=ints(a)
                for i in range(1,n+1):
                    step=velocity_verlet_step(lambda x:x,lambda x:[-x[0]],[q],[p],0.5);q,p=step.q[0],step.p[0]
                    row=r['verlet'][i];self.assertEqual((q,p),(row[0]/row[2],row[1]/row[2]))
            else:self.fail(typ)
    def test_guards(self):
        for t in [(1,0,0,9),(5,0,0,1),(0,0,3,1),(True,0,1,1),(0,0,0,1.5),(float('nan'),0,0,0),(1,1,2,8)]:
            with self.assertRaises(ValueError):canonical_shear_orbit(*t)
        for t in [(0,0,5),(0,0,-1),(4,4,1.5),(0,0,float('inf'))]:
            with self.assertRaises(ValueError):harmonic_step_certificate(*t)
        for f in [[[5,0,1]],[[3,2,1]],[[1,1,17]],[[1,1,True]],[[1]],'bad',[[0,0,1]]*16]:
            with self.assertRaises(ValueError):planar_poisson_bracket(f,[])
        self.assertEqual(planar_poisson_bracket([[1,0,1],[1,0,-1]],[[0,1,1]]),[])
        r=canonical_shear_orbit(0,0,0,8);self.assertEqual(r['rows'][-1],[0,0,1,8,0,1,66,1]);self.assertGreater(r['finiteTimeLogStretch'],0)
