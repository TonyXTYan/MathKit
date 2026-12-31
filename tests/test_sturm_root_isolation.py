import unittest
from pathlib import Path
from python.sturm_root_isolation import sturm_root_count,isolate_sturm_roots
def ints(s):return list(map(int,s.split(',')))
def rat(s):return list(map(int,s.split('/')))
def csv(x):return ','.join(map(str,x))
def rp(x):return '/'.join(x)
class SturmTest(unittest.TestCase):
    def test_fixtures(self):
        for line in (Path(__file__).parent/'fixtures/sturm-root-isolation.tsv').read_text().splitlines():
            f=line.split('|');c=ints(f[1])
            if f[0]=='c':
                v=sturm_root_count(c,*rat(f[2]),*rat(f[3]))
                self.assertEqual([csv(v['squareFreeCoefficients']),csv(v['gcdCoefficients']),';'.join(map(csv,v['sturmChain'])),csv(v['leftLimitSigns']),csv(v['rightLimitSigns']),csv([v['leftVariation'],v['rightVariation'],v['openCount'],int(v['leftRoot']),int(v['rightRoot']),v['closedCount']])],f[4:],line)
            else:
                v=isolate_sturm_roots(c,*map(int,f[2:5]))
                self.assertEqual(v['closedCount'],int(f[5]));self.assertEqual(';'.join(rp(z['point'])+':'+str(z['multiplicity']) for z in v['points']),f[6],line);self.assertEqual(';'.join(rp(z['left'])+':'+rp(z['right'])+':'+str(z['openCount']) for z in v['intervals']),f[7],line)
    def test_guards(self):
        self.assertEqual(isolate_sturm_roots([1,-1000,1000],0,2,1)['status'],'unresolved-clusters')
        for c in [[0],[True],[1.0],[1001],[],[1]*6]:
            with self.assertRaises(ValueError):sturm_root_count(c,0,1,1,1)
        for a in [(0,0,1,1),(0,1,0,1),(0,1,17,1)]:
            with self.assertRaises(ValueError):sturm_root_count([1],*a)
