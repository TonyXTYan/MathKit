import unittest
from pathlib import Path
def sig(out):
    return ";".join(",".join(map(str,[z["dimension"],z["birthIndex"],z["birthLevel"],z["deathIndex"] if z["deathIndex"] is not None else -1,z["deathLevel"] if z["deathLevel"] is not None else -1001]))+":"+','.join(map(str,z["representative"]))+":"+(','.join(map(str,z["boundingWitness"])) if z["boundingWitness"] is not None else "-") for z in out["intervals"]) or "-"
from python.persistent_homology import persistent_simplicial_homology as run
class PersistenceTests(unittest.TestCase):
    def test_fixtures(self):
        for line in (Path(__file__).parent/'fixtures/persistent-homology.txt').read_text().splitlines():
            inp,expected=line.split('|')
            f=[] if inp=='-' else [(list(map(int,s.split(':')[0].split(','))),int(s.split(':')[1])) for s in inp.split(';')]
            self.assertEqual(sig(run(f)),expected)
            self.assertEqual(run(f),run(f[::-1]))
    def test_guards(self):
        for bad in (None,[None],[[[],0]],[[[1,1],0]],[[[0],True]],[[[0],1001]],[[[32],0]]):
            with self.assertRaises(ValueError):run(bad)
        with self.assertRaisesRegex(ValueError,"global simplex cap"):
            run([([i,(i+1)%32,(i+4)%32],0) for i in range(32)])
