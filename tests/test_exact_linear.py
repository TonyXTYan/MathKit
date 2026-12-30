import sys, unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"python"))
from exact_linear import exact_linear_system,exact_map2

def vec(s):return s.split(",") if s else []
def rows(s):return [vec(r) for r in s.split(";")] if s else []
class ExactLinearTests(unittest.TestCase):
    def test_fixtures(self):
        p=Path(__file__).parent/"linear-algebra/exact-fixtures.txt"
        for line in p.read_text().splitlines():
            a,b,piv,k,part,r,e,w,ops=line.split("|")
            A=[list(map(int,v)) for v in rows(a)]; B=list(map(int,vec(b))); pivots=list(map(int,vec(piv)))
            self.assertEqual(exact_linear_system(A,B),dict(rank=len(pivots),pivots=pivots,
                free=[i for i in range(len(A[0])) if i not in pivots],kernel=rows(k),operations=rows(ops),
                particular=None if part=="-" else vec(part),reduced=rows(r),left=rows(e),
                witness=None if w=="-" else vec(w)),line)
    def test_map(self):
        self.assertEqual(exact_map2([[0,-2],[1,0]],[2,3]),dict(image=["-6","2"],determinant="2"))
        self.assertEqual(exact_map2([[2,4],[1,2]],[2,3]),dict(image=["16","8"],determinant="0"))
        a,b,c,x=[[2,3],[1,-1]],[[0,1],[1,0]],[[3,2],[-1,1]],[2,4]
        bx=exact_map2(b,x); cx=exact_map2(c,x)
        self.assertEqual(exact_map2(a,list(map(int,bx["image"])))["image"],cx["image"])
        self.assertEqual(int(cx["determinant"]),int(exact_map2(a,x)["determinant"])*int(bx["determinant"]))
    def test_domain(self):
        for a,b in [([],[]),([[]],[0]),([[1,2],[3]],[1,2]),([[1]],[]),([[1001]],[1]),([[1.5]],[1]),([[True]],[1])]:
            with self.assertRaises(ValueError):exact_linear_system(a,b)
if __name__=="__main__":unittest.main()
