from pathlib import Path
import unittest
from python.delaunay_voronoi import delaunay_voronoi as d
def csv(xs):return ','.join(map(str,xs))
def encode(r):
    if not r['valid']:return r['witness']['kind']+':'+csv(r['witness']['indices'])
    t=';'.join(csv(t['sites'])+'@'+csv('/'.join(x) for x in (t['center']['x'],t['center']['y'],t['radiusSquared'])) for t in r['triangles'])
    e=';'.join(csv(e['sites'])+'@'+csv(e['triangles']) for e in r['edges'])
    v=';'.join(csv(v['sites'])+'@'+('s:'+csv(v['vertices']) if v['type']=='segment' else 'r:'+csv([v['vertex']]+v['direction'])) for v in r['voronoiEdges'])
    return '|'.join([t,e,csv(r['hull']),v])
class GeometryTest(unittest.TestCase):
    def test_fixtures(self):
        for l in (Path(__file__).parent/'fixtures/delaunay-voronoi.tsv').read_text().splitlines():
            p,e=l.split('\t');self.assertEqual(encode(d([tuple(map(int,v.split(','))) for v in p.split(';')])),e)
    def test_guards(self):
        for p in [None,[],[[0,0],[1,1],[True,2]],[[0,0],[1,1],[100001,2]],[[0,0],[1,1],[1.2,2]]]:
            with self.assertRaises(ValueError):d(p)
