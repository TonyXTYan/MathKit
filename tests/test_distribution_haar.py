import pathlib,unittest
from python.distribution_haar import *
class DistributionHaarTests(unittest.TestCase):
    def test_fixtures(self):
        for line in (pathlib.Path(__file__).parent/'analysis/distribution-haar-fixtures.tsv').read_text().splitlines():
            op,args,want=line.split('\t');a=list(map(int,args.split(',')));w=list(map(int,want.split(',')))
            if op=='delta':got=polynomial_delta_pair(a[3:],*a[:3])
            elif op=='box':
                r=polynomial_box_pair(a[4:],*a[:4]);got=r['pair']+r['delta']+r['error']+r['bound']
            elif op=='jump':
                r=polynomial_weak_jump(a[6:],*a[:6]);got=r['negativeIntegral']+r['jump']+r['boundary']
            elif op=='haar':
                c=finite_haar_analyze(a);got=c+[finite_haar_energy(c)]+finite_haar_synthesize(c)['valuesScaled']
            elif op=='threshold':
                r=finite_haar_threshold(a[1:],a[0]);got=r['coefficients']+[r['removed'],r['removedEnergy']]+finite_haar_synthesize(r['coefficients'])['valuesScaled']
            else:
                r=finite_haar_synthesize(a);got=[r['scale']]+r['valuesScaled']+[finite_haar_energy(a)]
            self.assertEqual(got,w,msg=line[:200])
    def test_domains(self):
        self.assertEqual(polynomial_delta_pair([0,1],0,1,1),[-1,1])
        self.assertEqual(polynomial_box_pair([0,0,1],0,1,2),dict(pair=[1,12],delta=[0,1],error=[1,12],bound=[1,12]))
        self.assertEqual(polynomial_weak_jump([1],-1,0,1,1,0,1),dict(negativeIntegral=[0,1],jump=[1,1],boundary=[-1,1]))
        self.assertEqual(finite_haar_threshold([0,2,0,0],1),dict(coefficients=[0,2,0,0],removed=0,removedEnergy=0))
        self.assertEqual(finite_haar_synthesize([1,0]),dict(scale=2,valuesScaled=[1,1]))
        for f,args in ((polynomial_delta_pair,([],0,1)),(polynomial_delta_pair,([1001],0,1)),(polynomial_delta_pair,([1],0,0)),(polynomial_delta_pair,([1],5,1)),(polynomial_delta_pair,([1],0,1,7)),(polynomial_box_pair,([1],0,0,1)),(polynomial_box_pair,([1],0,2,1)),(polynomial_weak_jump,([0],0,0,1,1,0,1)),(finite_haar_analyze,([1,2,3],)),(finite_haar_analyze,([1.5],)),(finite_haar_analyze,([1000001],)),(finite_haar_synthesize,([0,2000001],)),(finite_haar_threshold,([1],-1)),(finite_haar_threshold,([1],32000001))):
            self.assertRaises(ValueError,f,*args)
