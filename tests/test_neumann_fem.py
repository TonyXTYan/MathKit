from pathlib import Path
import unittest
from python.neumann_fem import neumann_fem1d as solve
def csv(a):return ','.join(a)
def rows(a):return ';'.join(map(csv,a))
def encode(q):
    a=[rows(q['elementLoads']),*[csv(q[k]) for k in ('stiffnessDiagonal','stiffnessOffDiagonal','sourceLoads','boundaryLoads','loads')],q['sourceIntegral'],q['compatibilityResidual'] or '-',str(int(q['constantNullspace'])),str(int(q['compatible']))]
    s=q['solution']
    if not s:return '|'.join(a+['-'])
    a.extend([*[csv(s[k]) for k in ('values','slopes','weakResidual')],*[s[k] for k in ('mean','strainEnergy','work','energy')],rows(s['referenceCells']),csv(s['referenceDerivatives']),s['referenceMean'],s['meanZeroReferenceShift'] or '-',s['derivativeErrorSquared'],s['referenceEnergyPrediction']])
    t=s['trial'];a.extend([*[t[k] for k in ('energy','energyGap','variationEnergy','mean')],csv(t['weakResidual'])] if t else ['-'])
    return '|'.join(a)
class FemTest(unittest.TestCase):
    def test_fixtures(self):
        for line in (Path(__file__).parent/'fixtures/neumann-fem.tsv').read_text().splitlines():
            mode,l,r,f,t,expected=line.split('\t');self.assertEqual(encode(solve(list(map(int,f.split(','))),mode,int(l),int(r),None if t=='-' else list(map(int,t.split(','))))),expected)
    def test_guards(self):
        x=solve([0,0],'NN',0,0,[1000,1000]);self.assertEqual(x['solution']['trial']['energyGap'],'0')
        self.assertIsNone(solve([1,1],'NN',0,0)['solution'])
        for args in [([],'NN',0,0),([1,True],'NN',0,0),([1,1001],'NN',0,0),([1,1],'DD',0,0),([1,1],'DN',0,0,[1,2]),([1,1],'ND',0,0,[0,1])]:
            with self.assertRaises(ValueError):solve(*args)
