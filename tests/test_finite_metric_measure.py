import pathlib,unittest
from python.finite_metric_measure import *
class FiniteMetricMeasureTests(unittest.TestCase):
    def test_fixtures(self):
        for line in (pathlib.Path(__file__).parent/'analysis/finite-metric-measure-fixtures.tsv').read_text().splitlines():
            op,astr,wstr=line.split('\t');a=list(map(int,astr.split(',')));want=list(map(int,wstr.split(','))) if wstr else []; n=a[0];n2=n*n if op in ("contract","cauchy") else 0
            if op=='metric':got=finite_metric_check(n,a[1:])
            elif op=='ball':got=finite_metric_ball(n,a[5:],a[1],a[2],a[3],bool(a[4]))
            elif op=='contract':
                r=finite_metric_contraction(n,a[4:4+n2],a[4+n2:],a[1],a[2],a[3]);got=[int(r['valid']),r['fixed'] if r['valid'] else -1,len(r['witness']),*r['witness'],len(r['orbit']),*r['orbit'],*r['distances']]
            elif op=='cauchy':
                r=finite_metric_cauchy_tail(n,a[4:4+n2],a[4+n2:],a[1],a[2]);got=[r['first'],*r['diameters']]
            elif op=='measure':got=[finite_atomic_measure(a[1:1+n],a[1+n:])]
            elif op=='integral':
                r=finite_atomic_integral(a[2:2+n],a[2+n:2+2*n],a[2+2*n:]);got=[r['mass'],r['integral'],r['l1'],len(r['levels'])]
                for l in r['levels']:got.extend([l['value'],l['mass'],len(l['indices']),*l['indices']])
            elif op=='deviation':
                r=finite_atomic_deviation(a[3:3+n],a[3+n:3+2*n],a[3+2*n:],a[1],a[2]);got=[r['badMass'],r['l1'],r['essentialMax'],r['pointwiseMax'],*r['bad']]
            elif op=='product':
                m=a[1];r=finite_atomic_product_integral(a[2:2+n],a[2+n:2+n+m],a[2+n+m:]);got=[r['direct'],r['rowTotal'],r['colTotal'],*r['rows'],*r['columns']]
            else:got=[finite_observed_tail_below(a[1:],n)]
            self.assertEqual(got,want,msg=line)
    def test_invalid(self):
        d=[0,1,1,0]
        for f,args in ((finite_metric_check,(0,[])),(finite_metric_check,(2,[0,1,1,float('nan')])),(finite_metric_check,(2,[0,-1,1,0])),(finite_metric_check,(2,[0,1,1,.5])),(finite_metric_ball,(2,[0]*4,0,1,1,False)),(finite_metric_ball,(2,d,0,1,0,False)),(finite_metric_ball,(2,d,0,1,1,0)),(finite_metric_contraction,(2,d,[0,1],0,1,1)),(finite_metric_contraction,(2,d,[0,2],0,0,1)),(finite_metric_cauchy_tail,(2,d,[],1,1)),(finite_atomic_measure,([1,1],[0,0])),(finite_atomic_integral,([1],[1000001],[0])),(finite_atomic_deviation,([1],[0],[1],0,1)),(finite_atomic_product_integral,([1001],[1],[1])),(finite_observed_tail_below,([1],0))):
            self.assertRaises(ValueError,f,*args)
        self.assertEqual(finite_metric_ball(2,d,0,1,1,False),[0])
        self.assertEqual(finite_metric_ball(2,d,0,1,1,True),[0,1])
        self.assertEqual(finite_atomic_deviation([0],[0],[1],1,1),dict(badMass=0,l1=0,essentialMax=0,pointwiseMax=1,bad=[0]))
        self.assertEqual(finite_observed_tail_below([2,1,2],2),3)
