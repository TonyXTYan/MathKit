import unittest
from pathlib import Path
from math import sqrt
from python import probability as P


class TestFiniteProbability(unittest.TestCase):
    def near(self,a,b):
        if a is None or b is None:self.assertEqual(a,b)
        else:self.assertLessEqual(abs(a-b),1e-12*max(1,abs(b)),(a,b))
    def vec(self,a,b):
        self.assertEqual(len(a),len(b))
        for x,y in zip(a,b):self.near(x,y)
    def test_shared_fixtures(self):
        parse=lambda t:[None if x=="null" else float(x) for x in t.split(",")]
        matrix=lambda t:[parse(row) for row in t.split(";")]
        for line in Path(__file__).with_name("probability-fixtures.tsv").read_text().splitlines():
            if not line or line.startswith("#"):continue
            kind,*r=line.split("\t")
            if kind=="pmf":
                xs,w,p,c,m,v,t,C,u,Q=r;s,w=parse(xs),parse(w)
                self.vec(P.finite_pmf(s,w),parse(p));self.vec(P.finite_cdf(s,w),parse(c))
                self.vec(P.finite_moments(s,w),[float(m),float(v)])
                self.near(P.cdf_at(s,w,float(t)),float(C));self.near(P.quantile(s,w,float(u)),float(Q))
            elif kind=="sample":
                xs,w,seed,n,values,final=r;got,end=P.seeded_samples(parse(xs),parse(w),int(seed),int(n))
                self.assertEqual(got,parse(values));self.assertEqual(end,int(final))
            elif kind=="bin":
                n,p,w=r;s,q=P.binomial_pmf(int(n),float(p));self.assertEqual(s,list(range(int(n)+1)));self.vec(q,parse(w))
            elif kind=="chain":
                m,p,n,result,period,pi,target,times=r;T=matrix(m)
                self.vec(P.markov_propagate(T,parse(p),int(n)),parse(result))
                expected=(False,None,None) if period=="null" else (True,int(period),int(period)==1)
                self.assertEqual(P.classify_markov(T),expected)
                if pi=="null":
                    with self.assertRaises(ValueError):P.stationary_distribution(T)
                else:
                    stationary=P.stationary_distribution(T);self.vec(stationary,parse(pi));self.vec(P.markov_step(T,stationary),stationary)
                self.vec(P.hitting_times(T,int(target)),parse(times))
            elif kind=="path":
                m,start,seed,n,states,final=r;got,end=P.markov_path(matrix(m),int(start),int(seed),int(n))
                self.assertEqual(got,parse(states));self.assertEqual(end,int(final))
            elif kind=="stats":
                xs,n,m,v,e=r;self.vec(P.sample_statistics(parse(xs)),[int(n),float(m),*parse(v+","+e)])
            else:self.fail(kind)
    def test_uncertainty_and_scale(self):
        self.vec(P.finite_pmf([0,1],[1e308,1e308]),[.5,.5])
        self.vec(P.finite_moments([-1e150,1e150],[1,1]),[0,1e300])
        s,p=P.binomial_pmf(100,.4);self.vec(P.finite_moments(s,p),[40,24])
        values,end=P.seeded_samples([0,1],[1,3],42,20000)
        self.assertEqual(sum(values),14979);self.assertEqual(end,3974182858)
        n,m,v,e=P.sample_statistics(values);self.assertLessEqual(abs(m-.75),5*sqrt(.75*.25/n));self.near(e,sqrt(v/n))
        self.vec(P.markov_propagate([[.8,.2],[.3,.7]],[1,0],100),[.6,.4])
        self.vec(P.hitting_times([[1,1e-20],[0,1]],1),[1e20,0])
        self.assertEqual(P.quantile([0,1],[1,1e-16],1),1)
        self.assertEqual(P.seeded_samples([0,1],[1,0],7,0),([],7))
    def test_invalid(self):
        cases=[
            lambda:P.finite_pmf([0,0],[1,1]),lambda:P.finite_pmf([1,0],[1,1]),lambda:P.finite_pmf([0,1],[1]),
            lambda:P.finite_pmf([0,1],[0,0]),lambda:P.finite_pmf([0,1],[-1,1]),lambda:P.finite_pmf([0,1],[None,1]),
            lambda:P.finite_pmf([0,1],[5e-324,1e308]),lambda:P.finite_moments([-1e308,1e308],[1,1]),
            lambda:P.quantile([1],[1],1.1),lambda:P.seeded_samples([1],[1],-1,2),lambda:P.next_seed(2**32),
            lambda:P.next_seed(1.5),lambda:P.seeded_samples([1],[1],1,1000001),lambda:P.sample_statistics([]),
            lambda:P.binomial_pmf(513,.5),lambda:P.binomial_pmf(5,1.1),
            lambda:P.markov_step([[.1,.2],[.3,.7]],[1,0]),lambda:P.markov_step([[1,0],[0,1]],[1,1]),
            lambda:P.markov_step([[1,0],[0]],[1,0]),lambda:P.markov_step([[1,0],[0,-1]],[1,0]),
            lambda:P.markov_propagate([[1]],[1],10001),lambda:P.markov_path([[1]],1,0,1),lambda:P.hitting_times([[1]],1),
        ]
        for f in cases:
            with self.assertRaises(ValueError):f()


if __name__=="__main__":unittest.main()
