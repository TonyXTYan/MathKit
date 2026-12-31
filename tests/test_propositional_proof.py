import unittest
from pathlib import Path
from python.propositional_proof import *
FT={'F':'false','C':'and','D':'or','I':'imp'}
PT={'II':'impI','IE':'impE','AI':'andI','AL':'andL','AR':'andR','OL':'orL','OR':'orR','OE':'orE','FE':'falseE'}
def parse(s,mode):
    a=iter(s.split(','))
    def f():
        t=next(a)
        if t[0]=='A':return ['atom',int(t[1:])]
        if t=='F':return ['false']
        return [FT[t],f(),f()]
    def p():
        t=next(a)
        if t[0]=='H':return ['assume',int(t[1:])]
        if t in ('II','OR','FE'):return [PT[t],f(),p()]
        if t=='OL':return [PT[t],p(),f()]
        if t in ('AL','AR'):return [PT[t],p()]
        if t=='OE':return [PT[t],p(),p(),p()]
        return [PT[t],p(),p()]
    r=f() if mode=='f' else p()
    assert next(a,None) is None
    return r
def ctx(s):return [] if s=='E' else [parse(x,'f') for x in s.split(';')]
def fc(f):
    if f is None:return '-'
    if f[0]=='atom':return 'A'+str(f[1])
    if f[0]=='false':return 'F'
    return {'and':'C','or':'D','imp':'I'}[f[0]]+','+fc(f[1])+','+fc(f[2])
def path(p):return '.'.join(map(str,p)) or 'E'
def sig(r):
    if r['valid']:return 'ok'
    w=r['witness'];return 'bad:'+w['kind']+':'+path(w['path'])+':'+fc(w['expected'])+':'+fc(w['actual'])
def stepstr(r):return ';'.join(path(s['path'])+'/'+s['rule']+'/'+str(s['contextDepth'])+'/'+fc(s['formula']) for s in r['steps']) or 'E'
class PropTests(unittest.TestCase):
    def test_refs(self):
        for line in (Path(__file__).parent/'fixtures/propositional-proof.txt').read_text().splitlines():
            a=line.split('|');h=ctx(a[1]);g=parse(a[2],'f')
            if a[0]=='P':
                r=check_propositional_proof(h,g,parse(a[3],'p'));self.assertEqual(sig(r),a[4]);self.assertEqual(stepstr(r),a[5]);self.assertEqual(r['lean'] or '-',a[6])
            else:
                r=propositional_counterexample(h,g);m='-' if r['counterexample'] is None else str(sum(1<<i for i,b in enumerate(r['counterexample']) if b))
                self.assertEqual(m,a[3]);self.assertEqual(r['testedAssignments'],int(a[4]));self.assertEqual(r['classicallyValid'],m=='-')
    def test_guards(self):
        p=['atom',0];excluded=['or',p,['imp',p,['false']]]
        for g,d in [(p,['eval','bad']),(['atom',8],['assume',0]),(['atom','sorry'],['assume',0]),(p,['assume',48]),(p,['assume',True]),(p,['impI',p,['assume',0],p])]:
            with self.assertRaises(ValueError):check_propositional_proof([],g,d)
        self.assertTrue(propositional_counterexample([],excluded)['classicallyValid']);self.assertFalse(check_propositional_proof([],excluded,['orL',['assume',0],excluded[2]])['valid'])
        f=p
        for _ in range(34):f=['imp',p,f]
        with self.assertRaises(ValueError):propositional_counterexample([],f)
