import unittest,math,pathlib
from python.biquad import *
class BiquadTests(unittest.TestCase):
 def test_fixture(self):
    for row in (pathlib.Path(__file__).parent/'fixtures-biquad.txt').read_text().splitlines():
      k,f0,q,f,re,im,gd=row.split();f0,q,f,re,im=map(float,(f0,q,f,re,im));r=biquad_response(k,f0,q,f)
      self.assertLessEqual(abs(complex(r['re']-re,r['im']-im)),1e-10*max(1e-290,abs(complex(re,im))),row)
      if gd=='null': self.assertIsNone(r['phase']);self.assertIsNone(r['groupDelay'])
      else:self.assertLessEqual(abs(r['groupDelay']-float(gd)),1e-9*max(1,abs(float(gd))))
 def test_metrics_calibration(self):
    s=('lowpass',.025,.707);m=biquad_metrics(*s,2048);self.assertTrue(m['settled']);self.assertAlmostEqual(m['noiseGain'],sum(x*x for x in m['impulse']))
    self.assertAlmostEqual(filter_cascade([1]*2048,[s,s])[-1],1)
    r=biquad_response(*s,.1);c=cascade_response([s,s],.1);self.assertAlmostEqual(c['groupDelay'],2*r['groupDelay'])
    x=[2*math.cos(2*math.pi*.125*j+.3) for j in range(2048)];l=filtered_lock_in(x,.125,0,[s,s]);self.assertAlmostEqual(l['coherent']['x'],2*math.cos(.3));self.assertAlmostEqual(l['coherent']['y'],2*math.sin(.3));self.assertLess(abs(l['filtered'][-1]['amplitude']-2),2e-4)
    x=[math.cos(2*math.pi*(.125+1/256)*j) for j in range(2048)];l=filtered_lock_in(x,.125,0,[s,s]);self.assertAlmostEqual(math.cos(l['filtered'][1600]['phase']-l['filtered'][1536]['phase']),0,places=3)
    self.assertGreater(biquad_response('notch',.1,16,math.nextafter(.1,1))['magnitude'],0)
    for fn in (lambda:biquad('x',.1,1),lambda:biquad('lowpass',.001,1),lambda:biquad('lowpass',.1,True),lambda:filter_cascade([1],[]),lambda:biquad_metrics(*s,True),lambda:filtered_lock_in([1],0,0,[s])):
      with self.assertRaises(ValueError):fn()
