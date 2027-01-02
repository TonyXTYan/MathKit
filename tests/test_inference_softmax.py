import unittest,math
from pathlib import Path
from python.inference_softmax import *
ROOT=Path(__file__).parent
def lines(p):return (ROOT/p).read_text().splitlines()
def vals(s):return [None if x=='-' else float(x) for x in s.split(',')]
def mat(s):return [vals(x) for x in s.split(':')]
def flat(a):return [v for r in a for v in r]
class InferenceTests(unittest.TestCase):
    def close(self,a,b,label=''):
        if b is None:self.assertIsNone(a,label)
        else:self.assertTrue(math.isfinite(a) and abs(a-b)<=2e-10*max(1,abs(b)),f'{label} {a} vs {b}')
    def compare(self,a,b,k=''):
        self.assertEqual(len(a),len(b))
        for x,y in zip(a,b):self.close(x,y,k)
    def test_fixtures(self):
        for l in lines('inference-softmax.tsv'):
            k,a,w=l.split('\t');args=a.split(';');e=w.split(';')
            if k in ('gauss','gaussfit'):
                x=vals(args[0]);v=vals(args[1]);r=gaussian_mean_likelihood(x,*v) if k=='gauss' else gaussian_mean_fit(x,*v)
                z=vals(w);rvals=[r[i] for i in ('count','estimate','logLikelihood','score','fisherInformation','standardError')]+r.get('confidence95',[])
                for i,(q,y) in enumerate(zip(rvals,z)):
                    if i==3 and k=='gaussfit':
                        b=8*math.ulp(1.)*max(1,*map(abs,x))*len(x)/(v[0]*v[0]);self.assertLessEqual(abs(q),max(b,2e-10))
                    else:self.close(q,y,k)
            elif k in ('poisson','poissonfit'):
                x=list(map(int,vals(args[0])));r=poisson_mean_likelihood(x,*vals(args[1])) if k=='poisson' else poisson_mean_fit(x)
                self.compare([r[i] for i in ('count','total','estimate','logLikelihood','score','fisherInformation','standardError')],vals(e[0]));self.assertEqual(r['status'],e[1])
            elif k=='soft':
                r=softmax_cross_entropy(vals(args[0]),int(args[1]))
                self.compare(r['probabilities'],vals(e[0]));self.compare(r['logProbabilities'],vals(e[1]))
                self.compare([r[i] for i in ('prediction','loss','maxLogit','logNormalizerOffset')],vals(e[2]));self.compare(r['gradient'],vals(e[3]))
            elif k=='dense':
                r=dense_layer(mat(args[0]),vals(args[1]),vals(args[2]),args[3])
                self.compare(r['preActivation'],vals(e[0]));self.compare(r['activation'],vals(e[1]))
            elif k=='batch':
                W,B,X,Y,eta=mat(args[0]),vals(args[1]),mat(args[2]),list(map(int,vals(args[3]))),float(args[4])
                r=linear_softmax_step(W,B,X,Y,eta);q=r['before']
                self.compare([q['meanLoss'],q['accuracy'],q['safeRate']],vals(e[0]))
                self.compare(flat(q['weightGradient']),flat(mat(e[1])));self.compare(q['biasGradient'],vals(e[2]))
                self.compare(flat(r['weights']),flat(mat(e[3])));self.compare(r['bias'],vals(e[4]))
                self.assertLessEqual(linear_softmax_batch(r['weights'],r['bias'],X,Y)['meanLoss'],q['meanLoss']+1e-9)
            else:self.fail(k)
    def test_invalid(self):
        for f,a in [(gaussian_mean_likelihood,([],0,1)),(gaussian_mean_fit,([1],0)),(poisson_mean_fit,([-1],)),(poisson_mean_fit,([1.5],)),
          (poisson_mean_likelihood,([1],1e-7)),(stable_softmax,([1,float('inf')],)),(softmax_cross_entropy,([0,1],2)),
          (dense_layer,([[1,2],[1]],[0,0],[1,2])),(linear_softmax_batch,([[0],[0]],[0,0],[],[])),
          (linear_softmax_step,([[0],[0]],[0,0],[[1]],[0],1))]:
            with self.assertRaises(ValueError):f(*a)
        r=softmax_cross_entropy([1e12,-1e12],1);self.assertEqual(r['loss'],2e12);self.assertEqual(r['probabilities'][1],0.)
        self.assertIsNone(poisson_mean_fit([0,0])['standardError'])
    def test_synthetic_digits(self):
        tr=[];te=[]
        for l in lines('synthetic-digits.tsv'):
            split,y,x=l.split('\t');(tr if split=='train' else te).append((int(y),vals(x)))
        self.assertTrue(set(tuple(x) for _,x in tr).isdisjoint(tuple(x) for _,x in te))
        X=[x for _,x in tr];Y=[y for y,_ in tr];H=[x for _,x in te];HY=[y for y,_ in te]
        meta,losses,refW,refB,pred,hpred=lines('synthetic-digits-reference.txt')
        steps,eta,acc,ha,loss,hl=vals(meta);W=[[0.]*35 for _ in range(10)];B=[0.]*10;actual=[];prev=math.inf
        for i in range(int(steps)):
            r=linear_softmax_step(W,B,X,Y,eta);q=r['before']['meanLoss'];self.assertLessEqual(q,prev+1e-12);prev=q
            if i in (0,59,119,179):actual.append(q)
            W,B=r['weights'],r['bias']
        r=linear_softmax_batch(W,B,X,Y);h=linear_softmax_batch(W,B,H,HY);actual.append(r['meanLoss'])
        self.compare(actual,vals(losses));self.compare(flat(W),flat(mat(refW)));self.compare(B,vals(refB))
        self.compare([r['accuracy'],h['accuracy'],r['meanLoss'],h['meanLoss']],[acc,ha,loss,hl])
        def predict(x):return stable_softmax(dense_layer(W,B,x)['activation'])['prediction']
        self.assertEqual([predict(x) for x in X],vals(pred));self.assertEqual([predict(x) for x in H],vals(hpred))

    def test_strict_cancellation(self):
        from itertools import permutations
        def rel(a,b):self.assertTrue(a!=0 and abs(a/b-1)<3e-14,f'{a} vs {b}')
        for xs in permutations([1e6,1e-12,-1e6]):
            r=gaussian_mean_likelihood(xs,0,1e-6);rel(r['estimate'],1e-12/3);rel(r['score'],1.)
        rel(gaussian_mean_likelihood([1e6,-1e6],1e-12,1e-6)['score'],-2.)
        rel(poisson_mean_likelihood([1,0,0],1/3)['score'],1.6653345369377348e-16)
        rel(dense_layer([[1000,1,-1000]],[0],[1e6,1e-8,1e6])['preActivation'][0],1e-8)
        a=dense_layer([[1+2**-27,1],[0,0]],[0,0],[1-2**-27,-1])
        self.assertEqual(a['preActivation'][0],-2**-54);self.assertEqual(stable_softmax(a['activation'])['prediction'],1)
        rel(dense_layer([[1,1]],[1],[1e-12,-1])['activation'][0],1e-12)
        for xs in permutations([1000.,1e-13,-1000.]):
            r=linear_softmax_batch([[0],[0]],[0,0],[[x] for x in xs],[0,0,0])
            rel(r['weightGradient'][0][0],-1.6666666666666667e-14);rel(r['weightGradient'][1][0],1.6666666666666667e-14)
        for gap,ref in [(40,4.248354255291589e-18),(100,3.720075976020836e-44),(700,9.85967654375977e-305)]:
            for label in (0,1):
                r=softmax_cross_entropy([0,-gap] if label==0 else [-gap,0],label)
                rel(r['loss'],ref);rel(r['gradient'][label],-ref);rel(r['gradient'][1-label],ref)
