import unittest
from pathlib import Path
from python.exact_qp import box_quadratic_program,box_quadratic_certificate,simplex_quadratic_program,simplex_quadratic_certificate
def v(s):return s.split(',')
def ints(s):return list(map(int,v(s)))
def mat(s):return [ints(z) for z in s.split(';')]
class QPTests(unittest.TestCase):
    def test_reference(self):
        for k in range(1,3):
            for line in (Path(__file__).parent/f'numerical-analysis/exact-qp-fixtures-{k}.txt').read_text().splitlines():
                kind,A,b,p1,p2,status,margin,x,g,d1,d2,state,obj,quad,lin,patterns,solves,pat,index=line.split('|');Q=mat(A);B=ints(b)
                r=box_quadratic_program(Q,B,ints(p1),ints(p2)) if kind=='b' else simplex_quadratic_program(Q,B,int(p1))
                self.assertEqual(r['status'],status);self.assertEqual(r['convexityMargin'],int(margin));self.assertTrue(r['certificateValid'])
                if status=='infeasible':
                    if kind=='b':self.assertEqual(r['index'],int(index))
                    continue
                for a,c in [('x',v(x)),('gradient',v(g)),('activeState',v(state)),('objective',obj),('quadraticEnergy',quad),('linearEnergy',lin),('patternsChecked',int(patterns)),('systemsSolved',int(solves))]:self.assertEqual(r[a],c)
                if kind=='b':
                    self.assertEqual(r['lowerMultipliers'],v(d1));self.assertEqual(r['upperMultipliers'],v(d2));self.assertEqual(r['searchPattern'],v(pat));self.assertTrue(box_quadratic_certificate(Q,B,ints(p1),ints(p2),r['x'])['certificateValid'])
                else:
                    self.assertEqual(r['lambda'],d1);self.assertEqual(r['nonnegativeMultipliers'],v(d2));self.assertEqual(r['searchSupport'],[] if pat=='_' else ints(pat));self.assertTrue(simplex_quadratic_certificate(Q,B,int(p1),r['x'],r['lambda'])['certificateValid'])
    def test_guards(self):
        Q=[[1,0],[0,1]];b=[0,0]
        self.assertTrue(simplex_quadratic_certificate(Q,b,1,['1/2','1/2'],'-1/2')['certificateValid'])
        for x in [['-1','2'],['1','1'],['0','1']]:self.assertFalse(simplex_quadratic_certificate(Q,b,1,x)['certificateValid'])
        self.assertFalse(simplex_quadratic_certificate(Q,b,1,['1/2','1/2'],'0')['certificateValid'])
        self.assertFalse(box_quadratic_certificate(Q,b,[1,0],[0,1],['0','0'])['certificateValid'])
        for x in [['2/4','1/2'],['-0','1'],['65','0'],['1/999999937','1/999999929']]:
            with self.assertRaises(ValueError):simplex_quadratic_certificate(Q,b,1,x)
        with self.assertRaises(ValueError):simplex_quadratic_certificate(Q,b,1,['1/2','1/2'],'10001')
        with self.assertRaises(ValueError):simplex_quadratic_certificate(Q,b,1,['1/999999937','0'],'1/999999929')
        for a in [[],[[0]],[[1,1],[1,1]],[[2,1],[0,2]],[[17]],[[True]],[[1.5]]]:
            with self.assertRaises(ValueError):simplex_quadratic_program(a,[0],1)
