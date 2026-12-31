import unittest,math,pathlib
from python.time_frequency import stft,inverse_stft,frame_window,linear_convolution,circular_convolution
def arr(s):return list(map(float,s.split(',')))
def flat(a):return [v for r in a for v in r]
def sc(v):return max(map(abs,v)) or 1.
class TimeFrequencyTest(unittest.TestCase):
    def close(self,a,b,s,tol=3e-10):
        self.assertEqual(len(a),len(b))
        for u,v in zip(a,b):self.assertLessEqual(abs(u-v),tol*s+5e-324)
    def test_fixtures(self):
        for f in pathlib.Path('tests/fixtures').glob('time-frequency-*.txt'):
            for l in f.read_text().splitlines():
                x=l.split('|')
                if x[0]=='C':
                    a,b=arr(x[2]),arr(x[3]);g=(circular_convolution if x[1]=='1' else linear_convolution)(a,b);self.close(g['samples'],arr(x[4]),sc(a)*sc(b));continue
                a=arr(x[1]);L,H,F=int(x[2]),int(x[3]),int(x[4]);fs=float(x[5]);kind,boundary=x[6],x[7];center=x[8]=='1';ok=x[9]=='1'
                g=stft(a,L,H,F,fs,kind,boundary,center);self.assertEqual(g['starts'],arr(x[10]));self.close(flat(flat(g['frames'])),arr(x[11]),sc(a));power,density=arr(x[12]),arr(x[13]);self.close(flat(g['power']),power,sc(power));self.close(flat(g['density']),density,sc(density))
                for f in g['frames']:
                    for k in range(F):self.assertEqual(f[k],[f[-k%F][0],-f[-k%F][1]])
                if ok:
                    inv=inverse_stft(g['frames'],len(a),L,H,F,fs,kind,boundary,center);self.close(inv['samples'],a,sc(a));self.close(inv['coverage'],arr(x[14]),sc(arr(x[14])))
                else:
                    with self.assertRaisesRegex(ValueError,'coverage'):inverse_stft(g['frames'],len(a),L,H,F,fs,kind,boundary,center)
    def test_guards_and_units(self):
        tm=stft([1,2,3,4,5],4,2,8,10);self.assertEqual(tm['starts'],[-2,0,2]);self.close(tm['times'],[-.05,.15,.35],1);self.close(tm['frequencyHz'],[0,1.25,2.5,3.75,5],5)
        s=stft([1,-1,1,-1],4,4,4,16,'rectangular','valid',False);self.assertEqual(s['frames'][0],[[0.,0.],[0.,0.],[1.,0.],[0.,0.]]);self.close(s['power'][0],[0,0,1],1);self.close(s['density'][0],[0,0,.25],1);self.assertEqual(s['frequencyHz'],[0,4,8])
        one=stft([1e-150],1,1,4096,1e-12,'rectangular');self.close([one['density'][0][0]],[1e-288],1e-288);self.close(inverse_stft(one['frames'],1,1,1,4096,1e-12,'rectangular')['samples'],[1e-150],1e-150)
        x=[math.cos(2*math.pi*2*j/8+.3) for j in range(8)];a=stft(x,8,8,8,8,'rectangular','valid',False);b=stft(x,8,8,16,8,'rectangular','valid',False);self.close([v*8 for v in flat(a['frames'][0])],[v*16 for v in flat(b['frames'][0][::2])],8);self.close([sum(a['power'][0]),sum(b['power'][0])],[.5,.5],1)
        dc=stft([1e100,1,-1e100],3,3,3,1,'rectangular','valid',False);self.assertEqual(dc['frames'][0][0][0],1/3)
        aa=[math.cos(2*math.pi*3*j/16+.2) for j in range(16)];bb=[math.cos(2*math.pi*19*j/16+.2) for j in range(16)];self.close(flat(stft(aa,8,4,8,16)['power']),flat(stft(bb,8,4,8,16)['power']),1)
        c=linear_convolution([1e100,1,-1e100],[1,1,1]);self.assertEqual(c['samples'][2],1);self.assertTrue(c['directReference']);self.assertGreater(c['corrections'],0)
        big=linear_convolution([1]*300,[1]*300);self.assertFalse(big['directReference']);self.assertIsNone(big['referenceResidual']);self.close([big['samples'][299]],[300],300)
        self.assertEqual(frame_window(1),[1.])
        cases=[(stft,([],1,1)),(stft,([math.nan],1,1)),(stft,([True],1,1)),(stft,([1e-151],1,1)),(stft,([1],0,1)),(stft,([1],1,0)),(stft,([1],2,1,1)),(stft,([1],1,1,257)),(stft,([1],1,1,1,math.inf)),(stft,([1],1,1,1,1,'bad')),(stft,([1],1,1,1,1,'hann','valid',True)),(stft,([1]*1000,2048,1,4096)),(circular_convolution,([1],[1,2])),(circular_convolution,([1]*257,[1]*257)),(inverse_stft,([],2,2,1)),(inverse_stft,([[[1,1]]],1,1,1))]
        for f,args in cases:
            with self.assertRaises(ValueError):f(*args)
        g=stft([1,2,3],3,1,4,1,'rectangular');g['frames'][0][1][0]+=1e-14
        with self.assertRaisesRegex(ValueError,'Hermitian'):inverse_stft(g['frames'],3,3,1,4,1,'rectangular')
