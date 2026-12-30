import sys,unittest,math
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"python"))
from signals import window_weights,real_spectrum,alias_frequency,low_pass,high_pass,filter_response,lock_in

def quad(v):return [v["x"],v["y"],v["amplitude"]]
def evaluate(kind,args):
    if kind=="spectrum":
        window,fs,l,*x=args;s=real_spectrum(list(map(float,x)),float(fs),window,int(l))
        return [s["coherentGain"],s["meanSquare"]]+[b[k] for b in s["bins"] for k in ["frequency","x","y","amplitude","power"]]
    a=list(map(float,args))
    if kind=="filter":return low_pass(a[2:],a[0],a[1])+high_pass(a[2:],a[0])
    if kind=="alias":return [alias_frequency(*a)]
    if kind=="response":
        r=filter_response(*a);return [r["low"]["x"],r["low"]["y"],r["high"]["x"],r["high"]["y"],r["noiseGain"]]
    if kind=="lockin":
        r=lock_in(a[3:],*a[:3]);return r["mixedX"]+r["mixedY"]+[x for q in r["filtered"] for x in quad(q)]+quad(r["coherent"])
    raise ValueError(kind)

class SignalsTests(unittest.TestCase):
    def near(self,a,b):
        self.assertLessEqual(abs(a-b),3e-12*max(1,abs(b)),(a,b))
    def test_fixtures(self):
        path=Path(__file__).parent/"analysis/signal-fixtures.txt"
        for line in path.read_text().splitlines():
            kind,args,expected=line.split("|");got=evaluate(kind,args.split(","));want=list(map(float,expected.split(",")))
            self.assertEqual(len(got),len(want))
            for a,b in zip(got,want):self.near(a,b)
    def test_calibration(self):
        f=3/32;phase=.42;ref=-.30;x=[2.5*math.cos(math.tau*f*j+phase+ref) for j in range(32)]
        r=lock_in(x,f,ref,.2);self.near(r["coherent"]["amplitude"],2.5);self.near(r["coherent"]["phase"],phase)
        self.near(lock_in(x,4/32,ref,.2)["coherent"]["amplitude"],0)
        s=real_spectrum(x,32,"hann");z=real_spectrum(x,32,"hann",64)
        self.near(s["bins"][3]["amplitude"],2.5);self.near(z["bins"][6]["amplitude"],2.5)
        self.near(z["meanSquare"],s["meanSquare"]);self.near(sum(b["power"] for b in z["bins"]),z["meanSquare"])
    def test_response(self):
        a=.2;f=.125;r=filter_response(a,f);x=[math.cos(math.tau*f*j) for j in range(512)]
        y=low_pass(x,a);t=math.tau*f*(len(x)-1)
        self.near(y[-1],r["low"]["x"]*math.cos(t)-r["low"]["y"]*math.sin(t))
        self.near(sum(v*v for v in low_pass([1]+[0]*511,a)),r["noiseGain"])
        self.near(low_pass([2,2,2],.25)[2],2*(1-.75**3))
        self.assertEqual(alias_frequency(-1e-100,1),-1e-100)
        self.assertEqual(alias_frequency(-4,8),4)
        for fun,args in [(window_weights,(0,)),(window_weights,(2,"other")),(real_spectrum,([1,2],8,"hann",1)),
                         (real_spectrum,([1],0)),(low_pass,([1],0)),(lock_in,([1],.6,0,.2)),
                         (lock_in,([1],.2,4,.2)),(alias_frequency,(2**31,1)),(filter_response,(1e-13,0)),
                         (real_spectrum,([True],8)),(low_pass,([float("nan")],.2))]:
            with self.assertRaises(ValueError):fun(*args)
    def test_white_noise_ensemble(self):
        n=10;a=.25
        y=[low_pass([1 if mask>>j&1 else -1 for j in range(n)],a)[-1] for mask in range(2**n)]
        self.near(sum(y)/len(y),0)
        self.near(sum(v*v for v in y)/len(y),filter_response(a,0)["noiseGain"]*(1-(1-a)**(2*n)))
    def test_adverse_residuals(self):
        x=1e100;a=1-2**-53;p=1-a
        def relative(v,w):self.assertLess(abs(v/w-1),3e-12,(v,w))
        relative(high_pass([x],a)[0],p*x)
        relative(high_pass([x]*128,.5)[-1],x*2**-128)
        relative(high_pass([x,0],1e-12)[1],-(1-1e-12)*1e-12*x)
        relative(high_pass([x,0],a)[1],-p*a*x)
        r=filter_response(a,.5);relative(r["high"]["x"],2*p/(1+p));self.assertEqual(r["high"]["y"],0)
        relative(filter_response(a,.125)["high"]["x"],3.25176795283269e-17)
        tiny=filter_response(1e-12,1e-162)
        t=(1-1e-12)*2*math.pi*1e-162/1e-12
        relative(tiny["high"]["x"],t*t+(2*(1-1e-12)*math.pi*1e-162/1e-12)*(math.pi*1e-162))
        relative(tiny["high"]["y"],t);relative(filter_response(1e-12,-1e-162)["high"]["y"],-t)
        relative(tiny["low"]["y"],-t);relative(filter_response(1e-12,-1e-162)["low"]["y"],t)
        ny=.5-2**-54;ny_imag=.2*.8*2*math.pi*2**-54/1.8**2
        relative(filter_response(.2,ny)["high"]["y"],ny_imag);relative(filter_response(.2,-ny)["high"]["y"],-ny_imag)
        relative(filter_response(.2,ny)["low"]["y"],-ny_imag);relative(filter_response(.2,-ny)["low"]["y"],ny_imag)
        relative(lock_in([0,1],.25+2**-54,0,.5)["mixedX"][1],-4*math.pi*2**-54)
        # Use the exact stored frequency 1/12 - 2^-56/3 and compare
        # the small components to the independent cardinal-offset formulas.
        f=1/12;step=2**-56
        def sample(freq,j):return lock_in([0]*j+[x],freq,0,.5)
        for sign in (-1,1):
            relative(sample(sign*f,3)["mixedX"][3],2*x*math.sin(2*math.pi*step))
            relative(sample(sign*f,6)["mixedY"][6],-sign*2*x*math.sin(2*math.pi*2*step))
            relative(sample(sign*f,9)["mixedX"][9],-2*x*math.sin(2*math.pi*3*step))
            relative(sample(sign*f,12)["mixedY"][12],sign*2*x*math.sin(2*math.pi*4*step))
            relative(sample(sign*(f+step),3)["mixedX"][3],-2*x*math.sin(2*math.pi*2*step))
            self.assertEqual(sample(sign*.25,3)["mixedX"][3],0)
            self.assertEqual(sample(sign*.25,4)["mixedY"][4],0)
            relative(sample(sign*.125,1)["mixedX"][1],math.sqrt(2)*x)
        for l in (3,8):
            b=real_spectrum([x,1,-x],1,"rectangular",l)["bins"][0]
            relative(b["x"],1/l);relative(b["amplitude"],1/3);relative(b["power"],1/(3*l))
        s=real_spectrum([1e-150,-1e-150],2)
        relative(s["meanSquare"],1e-300);relative(s["bins"][1]["power"],1e-300)
        relative(s["bins"][1]["amplitude"],1e-150);self.assertEqual(s["bins"][1]["y"],0)
        relative(lock_in([x,1,-x],0,0,.5)["coherent"]["x"],2/3)
        q=lock_in([x,0,-1,0,-x,0,0,0],.25,0,.5)["coherent"]
        relative(q["x"],.25);self.assertEqual(q["y"],0)
        relative(lock_in([1e-200],0,0,.5)["coherent"]["amplitude"],2e-200)
        self.assertEqual(alias_frequency(.5+2**-53,1),-.5+2**-53)
        self.assertEqual(alias_frequency(-.5+2**-54,1),-.5+2**-54)
        self.assertEqual(alias_frequency(-.5-2**-53,1),.5-2**-53)
if __name__=="__main__":unittest.main()
