from pathlib import Path
from fractions import Fraction
from math import sqrt
import unittest
from python.complex_qubit_channel import qubit_channel_exact as channel
def parse(x):return [[tuple(map(int,z.split(':'))) for z in r.split(',')] for r in x.split(';')]
def row(r):return ','.join(':'.join(map(str,z)) for z in r)
def mat(a):return ';'.join(map(row,a))
def mats(a):return '!'.join(map(mat,a))
def par(x):return '-' if x is None else '1' if x else '0'
def state(q):
    if q is None:return ['-']
    return [mat(q['inputNumerator']),str(q['inputDenominator']),mats(q['krausFactors']),mat(q['outputNumerator']),str(q['outputDenominator']),mat(q['choiActionNumerator']),par(q['realParentParity'])]
def fid(q):return [q['overlap'],q['determinantProduct'],par(q['exactZero']),par(q['exactOne'])]
def encode(q):
    f=q['fidelity']
    return '|'.join([mat(q['completeness']),mat(q['choiColumns']),mat(q['choiNumerator']),str(q['choiDenominator']),mat(q['choiTraceOutNumerator']),*state(q['first']),*state(q['second']),*(['-'] if f is None else fid(f['input'])+fid(f['output']))])
class ChannelTest(unittest.TestCase):
    def test_fixtures(self):
        lines=(Path(__file__).parent/'fixtures/complex-qubit-channel.tsv').read_text().splitlines();self.assertEqual(len(lines),98)
        for l in lines:
            d,a,k,b,e=l.split('\t');q=channel(parse(a),[parse(x) for x in k.split('!')],int(d),None if b=='-' else parse(b));self.assertEqual(encode(q),e)
            if q['fidelity']:
                for v in q['fidelity'].values():
                    self.assertAlmostEqual(v['squaredFidelity'],float(Fraction(v['overlap']))+2*sqrt(float(Fraction(v['determinantProduct']))),places=14)
    def test_guards(self):
        p=parse('1:0;0:0');i=parse('1:0,0:0;0:0,1:0')
        for args in [([],[i],1),(parse('0:0;0:0'),[i],1),(p,[],1),(p,[i],2),(p,[i],0),(p,[i],401),(p,[i],1,[]),(p,[i],1,parse('0:0;0:0')),([[(True,0)],[(0,0)]],[i],1),([[(6,0)],[(0,0)]],[i],1),(p,[i]*5,5)]:
            with self.assertRaises(ValueError):channel(*args)
        q=channel(p,[i],1,p);self.assertTrue(q['fidelity']['input']['exactOne'])
