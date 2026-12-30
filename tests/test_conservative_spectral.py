import unittest,math
from pathlib import Path
from python.conservative_spectral import burgers_rusanov_step,spectral_product_alias,boundary_layer_profile
def nums(s):return list(map(int,s.split(',')))
def pairs(s):
 a=nums(s);return [a[i:i+2] for i in range(0,len(a),2)]
def csv(a):return ','.join(map(str,a))
def flat(a):return [x for z in a for x in z]
def burg(r):return [r["maxSpeed"],r["courant"],csv(r["fluxes"]),csv(r["next"]),r["massBefore"],r["massAfter"],r["entropyBefore"],r["entropyAfter"],r["totalVariationBefore"],r["totalVariationAfter"]]
def alias(r):return [str(r["band"]),str(r["grid"]),csv(flat(r["full"])),csv(flat(r["retained"])),csv(flat(r["aliased"])),csv(flat(r["difference"])),str(r["collisionCount"]),str(int(r["safePadding"])),str(int(r["aliasFree"]))]
def close(x,y):return math.isfinite(x) and abs(x-y)<=(3e-12*abs(y) if abs(y)>=2**-1022 else 2e-320)
class TestConservativeSpectral(unittest.TestCase):
 def test_fixtures(self):
  for line in (Path(__file__).parent/'fixtures/conservative-spectral.txt').read_text().splitlines():
   f=line.split('|')
   if f[0]=="B":self.assertEqual(burg(burgers_rusanov_step(nums(f[1]),*map(int,f[2:5]))),f[5:])
   elif f[0]=="A":self.assertEqual(alias(spectral_product_alias(pairs(f[1]),pairs(f[2]),int(f[3]))),f[4:])
   else:
    r=boundary_layer_profile(*map(int,f[1:4]));self.assertEqual([r["epsilon"],r["layerStart"],r["cellsPerLayer"],str(r["fullCells"])],f[4:8])
    self.assertTrue(all(close(r["samples"][i],v) for i,v in zip(nums(f[8]),map(float,f[9].split(',')))))
    a=r["samples"];self.assertEqual(len(a),int(f[3])+1);self.assertEqual((a[0],a[-1]),(0,1))
    self.assertTrue(all(math.isfinite(v) and 0<=v<=1 for v in a) and all(x<=y for x,y in zip(a,a[1:])))
 def test_bounds(self):
  for fn,args in [(burgers_rusanov_step,([-8,8],1,2,8)),(burgers_rusanov_step,([0,9],1,0,1)),(burgers_rusanov_step,([0,True],1,0,1)),(burgers_rusanov_step,([0,1],0,0,1)),(spectral_product_alias,([[17,0]],[[1,0]],1)),(spectral_product_alias,([[1,0],[1,0]],[[1,0],[1,0]],3)),(boundary_layer_profile,(0,1,2)),(boundary_layer_profile,(2,1,2)),(boundary_layer_profile,(1,1,4097))]:
   with self.assertRaises(ValueError):fn(*args)
  a=[[0,0],[0,0],[1,0]];self.assertEqual(spectral_product_alias(a,a,3)["aliased"],[[1,0],[0,0],[0,0]])
  self.assertTrue(spectral_product_alias(a,a,4)["aliasFree"])
