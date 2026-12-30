import unittest
from pathlib import Path
from python.finite_logic import analyse_finite_statement,check_finite_certificate
class FiniteLogicTest(unittest.TestCase):
    def test_golden(self):
        for line in Path(__file__).with_name('logic-fixtures.tsv').read_text().splitlines():
            status,source,*r=line.split('\t')
            with self.subTest(source=source):
                if status=='invalid':
                    with self.assertRaises(ValueError):analyse_finite_statement(source)
                    continue
                a=analyse_finite_statement(source)
                self.assertEqual(a['certificate']['truth'],status=='true')
                self.assertEqual([a['notation'],a['lean']],r)
                self.assertEqual(analyse_finite_statement(a['english'])['ast'],a['ast'])
                self.assertTrue(check_finite_certificate(source,a['certificate']))
    def test_forged(self):
        s='there exists x in {1,2}: x equals 2'
        c=analyse_finite_statement(s)['certificate']
        c['cases'][1]['value']=3
        self.assertFalse(check_finite_certificate(s,c))
        c=analyse_finite_statement(s)['certificate'];c['truth']=1
        self.assertFalse(check_finite_certificate(s,c))
    def test_bounds(self):
        for s in [' '*2049+'1 equals 1','1 equals 1\u00a0','not ('*13+'1 equals 1'+')'*13,'',None,12,'1 equals 1\v']:
            with self.assertRaises(ValueError):analyse_finite_statement(s)
    def test_oracle_trace(self):
        def signature(c):
            t=str(int(c['truth']))
            if 'operands' in c:return 'A'+t+':'+','.join(map(str,c['operands']))
            if 'cases' in c:return 'Q'+t+':'+c['variable']+'['+','.join(str(z['value'])+':'+signature(z['proof']) for z in c['cases'])+']'
            return 'C'+t+'['+','.join(signature(z) for z in c['children'])+']' 
        for line in Path(__file__).with_name('logic-oracle.tsv').read_text().splitlines():
            t,s,sig=line.split('\t')
            c=analyse_finite_statement(s)['certificate']
            self.assertEqual(c['truth'],t=='true');self.assertEqual(signature(c),sig)
