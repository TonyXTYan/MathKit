import unittest,math
from pathlib import Path
from python.finite_cumulant_tilt import finite_cumulant,finite_tilt_for_mean
def vals(s):return list(map(float,s.split(',')))
def ints(s):return list(map(int,s.split(',')))
class TiltTest(unittest.TestCase):
    def rel(self,x,y,line):
        if y==0:self.assertEqual(x,0,line)
        else:self.assertLessEqual(abs(x-y),2e-10*abs(y),line+f' {x} vs {y}')
    def test_fixtures(self):
        for line in (Path(__file__).parent/'fixtures/finite-cumulant-tilt.tsv').read_text().splitlines():
            f=line.split('|');xs,ws=ints(f[1]),ints(f[2]);theta=float(f[3])
            if f[0]=='m':
                v=finite_cumulant(xs,ws,theta);r=vals(f[5]);self.assertEqual(v['baseMeanRational'],ints(f[4]))
                for k,j in [('centeredCgf',0),('meanShift',3),('variance',4),('rate',5),('anchorOffset',6)]:self.rel(v[k],r[j],line)
                self.assertLessEqual(abs(v['cgf']-r[1]),2e-12*(abs(theta*v['baseMean'])+r[0]+5e-324),line);self.assertLessEqual(abs(v['mean']-r[2]),2e-12*max(1,abs(r[2])),line)
                for k,j in [('probabilities',6),('logProbabilities',7)]:
                    for x,y in zip(v[k],vals(f[j])):self.rel(x,y,line)
            else:
                v=finite_tilt_for_mean(xs,ws,theta);self.assertEqual(v['status'],'resolved',line);self.rel(v['theta'],float(f[4]),line);self.rel(v['rate'],float(f[5]),line);self.assertLessEqual(v['meanResidual'],v['meanTolerance']);self.assertTrue(v['bracket'][0]<=v['theta']<=v['bracket'][1])
    def test_guards(self):
        v=finite_cumulant([0,10],[1,1],50);self.assertEqual(v['probabilities'][1],1);self.rel(v['logProbabilities'][1],-math.exp(-500),'dominant log tail')
        self.assertGreater(finite_cumulant([-1,0,1],[1,2,1],1e-140)['rate'],0)
        self.assertEqual(finite_tilt_for_mean([0,1],[1,1],.5)['status'],'base-mean')
        self.assertEqual(finite_tilt_for_mean([0,1],[1,2],2/3)['status'],'unresolved-target')
        self.assertEqual(finite_tilt_for_mean([0,1],[1,2],1)['status'],'endpoint')
        self.assertEqual(finite_tilt_for_mean([0,1],[1,2],math.nextafter(1,0))['status'],'unresolved-target')
        self.assertEqual(finite_tilt_for_mean([0,1],[1,2],2)['status'],'outside-support')
        self.assertEqual(finite_tilt_for_mean([5,5],[1,1],5)['status'],'base-mean')
        self.assertEqual(finite_tilt_for_mean([-1000,999,1000],[1,1,1],999.9)['status'],'tilt-limit')
        for a in [([],[],0),([1],[0],0),([0,1],[1,1],1e-141),([0,1000],[1,1],1),([0],[1.1],0),([True],[1],0)]:
            with self.assertRaises(ValueError):finite_cumulant(*a)
