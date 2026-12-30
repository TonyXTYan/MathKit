import unittest
from pathlib import Path
from python.exact_graph import *
def seq(s):return [int(x) for x in s.split(",")]
def rows(v,n):return [v[i:i+n] for i in range(0,len(v),n)]
class ExactGraphTests(unittest.TestCase):
    def test_symbolic_fixtures(self):
        data=Path("tests/fixtures/exact-graph.tsv").read_text().splitlines();self.assertEqual(len(data),100)
        for line in data:
            g,x,b,v,d,a,r=line.split("\t");g=[seq(t) for t in g.split(";")];x=seq(x);v=seq(v);d=rows(seq(d),len(x));r=rows(seq(r),2)
            self.assertEqual(exact_graph_forward(g,x),dict(values=v,gradients=d,value=v[-1],gradient=d[-1]))
            self.assertEqual(exact_graph_reverse(g,x),dict(values=v,adjoints=seq(a),value=v[-1],gradient=d[-1]))
            self.assertEqual(exact_graph_intervals(g,rows(seq(b),2)),dict(intervals=r,interval=r[-1]))
    def test_bracket_integral(self):
        g=[[1,0,0],[4,0,0],[0,2,0],[3,1,2]]
        self.assertEqual(exact_graph_root_bracket(g,1,2),dict(endpointValues=[-1,2],bracket=True,excluded=False,interval=[-1,2]))
        self.assertEqual(exact_graph_root_bracket(g,2,3),dict(endpointValues=[2,7],bracket=False,excluded=True,interval=[2,7]))
        self.assertEqual(exact_graph_root_bracket(g,-2,2),dict(endpointValues=[2,2],bracket=False,excluded=False,interval=[-6,2]))
        self.assertEqual(exact_graph_integral_bounds(g,[0,1,2]),[-3,1])
        self.assertTrue(exact_graph_root_bracket([[1,0,0],[3,0,0]],0,0)["bracket"])
    def test_invalid(self):
        M=2**53-1
        for g in [[],[[2,0,0]],[[1,1,0]],[[0,1,1]],[[5,0,0]],[[0,0,0],[5,0,1]],[[6,0,0]],[[0,0,.5]],[[0,True,0]],[[0,M+1,0]],[[0,1]],[[0,0,0],[2,-1,0]],[[0,0,0]]*129]:
            self.assertRaises(ValueError,exact_graph_forward,g,[1]);self.assertRaises(ValueError,exact_graph_reverse,g,[1]);self.assertRaises(ValueError,exact_graph_intervals,g,[[0,1]])
        for x in [[],[True],[1.2],[float("inf")],[0]*17]:self.assertRaises(ValueError,exact_graph_forward,[[0,1,0]],x)
        for b in [[[2,1]],[[0,True]],[[0,M+1]]]:self.assertRaises(ValueError,exact_graph_intervals,[[1,0,0]],b)
        g=[[0,M,0],[0,1,0],[2,0,1]]
        self.assertRaises(ValueError,exact_graph_forward,g,[0]);self.assertRaises(ValueError,exact_graph_reverse,g,[0]);self.assertRaises(ValueError,exact_graph_intervals,g,[[0,1]])
        g=[[1,0,0],[0,M,0],[4,0,1],[2,2,2]]
        self.assertRaises(ValueError,exact_graph_forward,g,[0]);self.assertRaises(ValueError,exact_graph_reverse,g,[0])
        self.assertRaises(ValueError,exact_graph_intervals,[[1,0,0],[4,0,0]],[[-M,M]])
        self.assertRaises(ValueError,exact_graph_integral_bounds,[[0,1,0]],[0,0])
        self.assertRaises(ValueError,exact_graph_integral_bounds,[[0,1,0]],[-M,M])
