import unittest,math
from pathlib import Path
from python.burgers_spectral import spectral_burgers_rhs as rhs,spectral_burgers_solve as solve
def arr(s):return list(map(float,s.split(',')))
def pairs(s):
 a=arr(s);return [a[i:i+2] for i in range(0,len(a),2)]
def flat(a):return [v for p in a for v in p]
def norm(a):return max(map(abs,a),default=0.)
class BurgersTests(unittest.TestCase):
 def near(self,a,b,scale,tol=5e-10):
  self.assertEqual(len(a),len(b));self.assertLessEqual(norm([v-w for v,w in zip(a,b)]),tol*max(scale,1e-300))
 def test_refs(self):
  count=0
  for f in sorted(Path('tests/fixtures').glob('burgers-spectral-*.tsv')):
   for l in f.read_text().splitlines():
    q=l.split('|');m=float(q[1]);n=int(q[2]);nu=float(q[3]);count+=1
    if q[0]=='R':
     c=pairs(q[4]);conv=arr(q[5]);r=arr(q[6]);E=arr(q[7]);z=rhs(m,c,n,nu);self.near(flat(z['convolution']),conv,max(norm(conv),norm(flat(c))**2));self.near(flat(z['derivative']),r,max(norm(r),norm(flat(c))**2));self.near([z['fluctuationEnergy'],z['dissipation']],E[:2],norm(E[:2]));self.near([z['tailFraction']],[E[2]],1);mass=2*sum(abs(x*a)+abs(y*b) for (x,y),(a,b) in zip(c,z['derivative']));self.assertLessEqual(abs(z['energyBalanceResidual']),5e-10*max(mass,z['dissipation'],1e-300))
    else:
     dt=float(q[4]);steps=int(q[5]);record=int(q[6]);c=pairs(q[7]);expected=arr(q[8]);E=arr(q[9]);z=solve(m,c,n,nu,dt,steps,record);self.assertTrue(z['resolved'],z['reason']);self.assertEqual(z['acceptedSteps'],steps);self.assertEqual(z['mean'],m);self.near(flat(z['modes']),expected,norm(expected));self.near([z['fluctuationEnergy'],z['dissipation']],E[:2],norm(E[:2]));self.near([z['tailFraction']],[E[2]],1);self.assertEqual(z['frames'][-1]['step'],steps)
  self.assertEqual(count,96)
 def test_characteristic(self):
  K=16;N=64;m=.2;A=.8;dt=.005;steps=50;t=dt*steps;c=[[0,-A/2]]+[[0,0]]*(K-1);z=solve(m,c,N,0,dt,steps,10);self.assertTrue(z['resolved']);self.assertEqual(z['mean'],m);expected=[]
  for i in range(N):
   x=2*math.pi*i/N;y=x-m*t
   for j in range(12):y-=(y+t*A*math.sin(y)-x+m*t)/(1+t*A*math.cos(y))
   expected.append(m+A*math.sin(y))
  self.near(z['values'],expected,1,2e-7)
  p=[[0,0]]*7+[[.1,-.2]];v=solve(.5,p,32,.2,.005,20,5);phase=-8*.5*.1;decay=math.exp(-.2*64*.1);self.assertTrue(v['resolved']);self.near(v['modes'][7],[decay*(.1*math.cos(phase)+.2*math.sin(phase)),decay*(.1*math.sin(phase)-.2*math.cos(phase))],.2,5e-7)
 def test_guards(self):
  z=solve(4,[[0,0]],8,0,.0625,3,2);self.assertTrue(z['resolved']);self.assertEqual(z['fftCalls'],0);self.assertEqual(z['directComponentsTotal'],0);self.assertEqual(z['values'],[4]*8);self.assertEqual(solve(4,[[0,0]],8,0,.06250000000000001,1)['acceptedSteps'],0)
  c=[[0,.125],[.11366217835321021,.06753778823351747],[-.09460031191349103,-.0520183545683928],[-.03492693727486573,-.12374906207505568]];dt=.09597407264994287;z=solve(0,c,16,0,dt,5,5);p=solve(0,c,16,0,dt,2,5);self.assertFalse(z['resolved']);self.assertEqual(z['acceptedSteps'],2);self.assertEqual(z['modes'],p['modes']);self.assertEqual(z['frames'][-1]['step'],2)
  hi=[[0,0]]*127+[[.1,0]]
  for m,nu in [(5e-324,0),(0,5e-324),(2**-1022,0),(0,2**-1022)]:
   with self.assertRaises(ValueError):rhs(m,hi,512,nu)
  self.near(rhs(1e-100,hi,512,1e-100)['derivative'][-1],[-1.6384e-97,-1.28e-99],1.6384e-97,2e-15)
  for c,n in [([[1e-101,0]],8),([[0,0]]*3,8),([[0,0]],8.)]:
   with self.assertRaises(ValueError):rhs(0,c,n,0)
  tiny=solve(1,[[1e-100,0]],8,0,.001,1);self.assertTrue(tiny['resolved']);self.assertEqual(tiny['sampleVisibility'],1);self.assertEqual(tiny['values'],[1]*8)
 def test_decayed_mode(self):
  c=[[0,0]]*15+[[1e-100,0]];z=solve(0,c,64,1,.001953125,286,286)
  self.assertTrue(z['resolved']);self.assertEqual(z['fluctuationEnergy'],0);self.assertTrue(z['energyUnderflow']);self.assertEqual(z['tailFraction'],1);self.assertEqual(z['dissipation'],3.95e-322);self.assertEqual(z['energyDerivative'],-z['dissipation']);self.assertEqual(z['energyBalanceResidual'],0);self.assertTrue(z['frames'][-1]['energyUnderflow']);self.near(z['modes'][-1],[8.811771854856349e-163,0],8.811771854856349e-163,2e-12)
if __name__=='__main__':unittest.main()
