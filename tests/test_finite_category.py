import unittest
from pathlib import Path
from python.finite_category import *
def li(s):return [] if s=='E' else [None if x=='-' else int(x) for x in s.split(',')]
def rows(s):return [] if s=='E' else list(map(li,s.split(';')))
def csv(a):return ','.join('-' if x is None else str(x) for x in a) or 'E'
def enc(a):return ';'.join(map(csv,a)) or 'E'
def cat(s):
    n,a,i,c=s.split('~');return dict(objectCount=int(n),arrows=rows(a),identities=li(i),composition=rows(c))
def fm(s):
    o,a=s.split('~');return dict(objects=li(o),arrows=li(a))
def sig(r):
    if not r['valid']:return 'bad:'+r['witness']['kind']+':'+csv(r['witness']['indices'])
    assert r['witness'] is None
    if 'isNaturalIsomorphism' in r:return 'ok:'+str(int(r['isNaturalIsomorphism']))+':'+('-' if r['componentInverses'] is None else csv(r['componentInverses']))
    if 'composite' in r:return 'ok:'+str(r['composite'])
    if 'mediators' in r:return 'ok:'+enc(r['mediators'])
    return 'ok'
class CategoryTests(unittest.TestCase):
    def test_refs(self):
        for line in (Path(__file__).parent/'fixtures/finite-category.txt').read_text().splitlines():
            a=line.split('|');c=cat(a[1])
            if a[0]=='C':r=check_finite_category(c)
            elif a[0]=='F':r=check_finite_functor(c,cat(a[2]),fm(a[3]))
            elif a[0]=='N':r=check_finite_naturality(c,cat(a[2]),fm(a[3]),fm(a[4]),li(a[5]))
            elif a[0]=='P':r=check_parallel_paths(c,int(a[2]),li(a[3]),li(a[4]))
            else:r=check_finite_product_cone(c,*li(a[2]))
            self.assertEqual(sig(r),a[-1],line[:100])
    def test_guards(self):
        c=cat('2~0,0;1,1;0,1~0,1~0,-,-;-,1,2;2,-,-');e=cat('0~E~E~E');f=dict(objects=[0,1],arrows=[0,1,2])
        self.assertEqual(sig(check_finite_category(e)),'ok')
        self.assertEqual(sig(check_finite_naturality(e,e,dict(objects=[],arrows=[]),dict(objects=[],arrows=[]),[])),'ok:1:E')
        self.assertEqual(sig(check_parallel_paths(c,0,[],[0])),'ok:0')
        maximum=dict(objectCount=1,arrows=[[0,0]]*32,identities=[0],composition=[[(g+h)%32 for h in range(32)] for g in range(32)]);self.assertTrue(check_finite_category(maximum)['valid'])
        for func,args in [(check_finite_category,(None,)),(check_finite_category,({**c,'objectCount':9},)),(check_finite_category,({**c,'identities':[0,3]},)),(check_finite_functor,(c,c,dict(objects=[0,2],arrows=[0,1,2]))),(check_parallel_paths,(c,0,[0]*65,[])),(check_finite_product_cone,(c,0,1,0,0,3))]:
            with self.assertRaises(ValueError):func(*args)
