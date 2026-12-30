import unittest
from pathlib import Path
from python.information_tail import *
def seq(s):return [int(x) for x in s.split(",")]
def fixture(n):return Path("tests/fixtures/"+n).read_text().splitlines()
def numbers(v):return [None if a=="-" else float(a) for a in v]
class InformationTests(unittest.TestCase):
    def close(self,a,b,tol=5e-11):
        if b is None:self.assertIsNone(a)
        else:self.assertLessEqual(abs(a-b),max(5e-324,abs(b)*tol))
    def test_info(self):
        lines=fixture("finite-information.tsv");self.assertEqual(len(lines),76)
        for l in lines:
            p,q,h,c,d,s=l.split("\t");g=finite_information_metrics(seq(p),seq(q))
            for a,b in zip(list(g.values())[:3],numbers([h,c,d])):self.close(a,b,5e-12)
            self.assertEqual(g["supportMismatch"],s=="1")
    def test_huffman(self):
        lines=fixture("huffman.tsv");self.assertEqual(len(lines),72)
        for l in lines:
            w,s,c,cost,total,avg,b=l.split("\t");W=seq(w);S=[] if s=="-" else seq(s);bits="" if b=="-" else b;codes=[None if v=="-" else v for v in c.split(",")]
            self.assertEqual(huffman_codebook_exact(W),dict(codes=codes,weightedBits=int(cost),totalWeight=int(total),averageBits=seq(avg)))
            self.assertEqual(huffman_encode_exact(W,S),bits);self.assertEqual(huffman_decode_exact(W,bits),S)
    def test_tails(self):
        C=fixture("bernoulli-cgf.tsv");T=fixture("binomial-tail.tsv");self.assertEqual(len(C),71);self.assertEqual(len(T),79)
        for l in C:
            p,t,*w=l.split("\t")
            for a,b in zip(bernoulli_cgf_reference(int(p),float(t)).values(),numbers(w)):self.close(a,b)
        for l in T:
            n,k,p,*w=l.split("\t")
            for a,b in zip(binomial_tail_rate_reference(int(n),int(k),int(p)).values(),numbers(w)):self.close(a,b)
    def test_guards(self):
        self.assertEqual(finite_information_metrics([1,2],[2,4])["klDivergence"],0)
        self.assertIsNone(finite_information_metrics([1,0],[0,1])["klDivergence"])
        self.assertGreater(finite_information_metrics([1000000,999999],[999999,999998])["klDivergence"],0)
        self.assertEqual(huffman_codebook_exact([0,5]),dict(codes=[None,"0"],weightedBits=5,totalWeight=5,averageBits=[1,1]))
        for w in [[],[0],[True],[1.2],[-1],[1000001],[1]*129]:self.assertRaises(ValueError,huffman_codebook_exact,w)
        self.assertRaises(ValueError,finite_information_metrics,[1],[1,1])
        for s in [[0],[2],[False],[0.5],[1]*4097]:self.assertRaises(ValueError,huffman_encode_exact,[0,1],s)
        for bits in ["1","x","0"*4097,"0"*65537]:self.assertRaises(ValueError,huffman_decode_exact,[0,1],bits)
        self.assertRaises(ValueError,huffman_decode_exact,[1,1,1],"1")
        fib=[1,1]
        while fib[-1]+fib[-2]<=10**6:fib.append(fib[-1]+fib[-2])
        self.assertRaises(ValueError,huffman_encode_exact,fib,[0]*4096)
        for p,t in [(-1,0),(1000001,0),(True,0),(1,1001),(1,float("nan")),(1,True)]:self.assertRaises(ValueError,bernoulli_cgf_reference,p,t)
        for n,k,p in [(0,0,1),(4097,1,1),(1,-1,1),(1,3,1),(1,1,-1),(1,1,1000001),(1,1,True),(1,.5,1)]:self.assertRaises(ValueError,binomial_tail_rate_reference,n,k,p)
        self.assertLess(binomial_tail_rate_reference(4096,4096,1)["logTail"],-50000)
