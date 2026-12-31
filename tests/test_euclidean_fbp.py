import unittest,math
from pathlib import Path
from python.euclidean_fbp import disk_parallel_sinogram,ramp_filtered_projection,parallel_filtered_backprojection
def vals(s):return list(map(float,s.split(',')))
def matrix(a,n):return [a[i:i+n] for i in range(0,len(a),n)]
def flat(a):return [v for row in a for v in row]
class FBPTest(unittest.TestCase):
    def compare(self,a,b,label,indicator=math.inf):
        self.assertEqual(len(a),len(b));scale=max(map(abs,b))
        for x,y in zip(a,b):self.assertLessEqual(abs(x-y),2e-12*scale,label);self.assertLessEqual(abs(x-y),indicator,label)
    def test_fixtures(self):
        for l in (Path(__file__).parent/'fixtures/euclidean-fbp.tsv').read_text().splitlines():
            f=l.split('|')
            if f[0]=='d':
                v=disk_parallel_sinogram([vals(q) for q in f[5].split(';')],int(f[1]),int(f[2]),float(f[3]),float(f[4]));self.compare(flat(v['projections']),vals(f[6]),'disk')
            elif f[0]=='f':
                v=ramp_filtered_projection(vals(f[1]),float(f[2]),f[3],int(f[4]));self.compare(v['filtered'],vals(f[5]),'filter',v['roundoffIndicator']);self.compare(v['frequencyWeights'],vals(f[6]),'weights');self.assertLessEqual(v['maxImaginary'],v['roundoffIndicator'])
            else:
                v=parallel_filtered_backprojection(matrix(vals(f[9]),int(f[1])),float(f[3]),int(f[4]),float(f[5]),float(f[6]),f[7],int(f[8]));self.compare(flat(v['filteredProjections']),vals(f[10]),'filtered');self.compare(flat(v['image']),vals(f[11]),'fbp',v['roundoffIndicator']);self.assertEqual(v['relativeResolved'],[[abs(x)>1024*v['roundoffIndicator'] for x in row]for row in v['image']]);self.assertEqual(v['fullAngle'],float(f[6])==math.pi)
    def test_guards(self):
        v=disk_parallel_sinogram([[0,0,.125,1]],8,3,1);self.assertTrue(all(x==0 for x in flat(v['projections'])));self.assertEqual(v['nearTangentCount'],6)
        q=disk_parallel_sinogram([[0,0,.4,1e50],[0,0,.4,-1e50],[0,0,.4,1e-50]],16,4,1);r=disk_parallel_sinogram([[0,0,.4,1e-50]],16,4,1);self.assertEqual(q['projections'],r['projections'])
        z=parallel_filtered_backprojection([[0]*8]*3,1,8,.4);self.assertTrue(all(x==0 for x in flat(z['image'])));self.assertEqual(z['roundoffIndicator'],0)
        for f,args in [(disk_parallel_sinogram,([[.8,0,.2,1]],8,3,1)),(disk_parallel_sinogram,([],7,3,1)),(ramp_filtered_projection,([1e-101]+[0]*7,1)),(ramp_filtered_projection,([True]+[0]*7,1)),(ramp_filtered_projection,([0]*8,1,'bad')),(parallel_filtered_backprojection,([[0]*8,[0]*16],1,8,.4)),(parallel_filtered_backprojection,([[0]*8]*2,1,128,1))]:
            with self.assertRaises(ValueError):f(*args)
