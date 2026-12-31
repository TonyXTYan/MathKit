import unittest, math
from pathlib import Path
from python import digits as D
ROOT=Path(__file__).parent.parent
ROWS=[l.split("\t") for p in sorted((ROOT/"tests").glob("digit-depth-fixtures-*.tsv")) for l in p.read_text().splitlines() if not l.startswith("#")]
MODELS={k:D.parse_digit_model((ROOT/"data"/"digits"/(k+".tsv")).read_text()) for k in ("mlp","linear")}
def ns(s):return list(map(float,s.split(',')))
def unpack(dims,v):
    out=[];j=0
    for d,n in zip(dims,dims[1:]):
        w=[];b=[]
        for _ in range(n):b.append(v[j]);w.append(v[j+1:j+1+d]);j+=1+d
        out.append(dict(weights=w,bias=b))
    assert j==len(v);return out
def flatten(m):return [v for l in m for r,b in zip(l["weights"],l["bias"]) for v in [b,*r]]
class DigitDepth(unittest.TestCase):
    def near(self,x,y,tiny=False):self.assertLessEqual(abs(x-y),max(5e-323 if tiny else 2e-12,1e-10*abs(y)),(x,y))
    def compare(self,x,y,tiny=False):
        self.assertEqual(len(x),len(y))
        for a,b in zip(x,y):self.near(a,b,tiny)
    def test_oracle(self):
        for t,*a in ROWS:
            if t=="F":
                ov=None if a[2]=="-" else [int(a[2].split(",")[0]),float(a[2].split(",")[1])]
                f=D.digit_forward(MODELS[a[0]],ns(a[1]),ov)
                for k,v in zip(("preActivation","activation","usedActivation"),a[3:6]):self.compare([x for l in f["layers"] for x in l[k]],ns(v))
                self.compare(f["logits"],ns(a[6]));self.compare(f["probabilities"],ns(a[7]),True);self.compare(f["logProbabilities"],ns(a[8]));self.assertEqual(f["prediction"],int(a[9]))
            else:
                m=unpack(list(map(int,a[0].split(","))),ns(a[1]));x=[ns(s) for s in a[2].split(";")];y=list(map(int,a[3].split(",")));g=D.digit_batch_gradient(m,x,y);tiny=0<float(a[5])<1e-15
                self.compare(flatten(g["gradients"]),ns(a[4]),tiny);self.near(g["meanLoss"],float(a[5]),tiny);self.assertEqual(g["correct"],int(a[6]));self.assertEqual(g["kinks"],int(a[7]));self.assertEqual(g["count"],len(x))
    def test_gradient(self):
        m=[dict(weights=[[.5,.25],[-.1,.4]],bias=[.25,-.7]),dict(weights=[[.3,-.4],[-.5,.1]],bias=[.2,.1])];x=[[.5,.75],[.125,1.]];y=[0,1];g=D.digit_batch_gradient(m,x,y);self.assertEqual(g["kinks"],0)
        loss=lambda q:D.digit_batch_gradient(q,x,y)["meanLoss"]
        for l in range(len(m)):
            for i in range(len(m[l]["weights"])):
                for j in range(-1,len(m[l]["weights"][i])):
                    p,q=D.digit_model(m),D.digit_model(m);eps=1e-5
                    if j==-1:p[l]["bias"][i]+=eps;q[l]["bias"][i]-=eps;a=g["gradients"][l]["bias"][i]
                    else:p[l]["weights"][i][j]+=eps;q[l]["weights"][i][j]-=eps;a=g["gradients"][l]["weights"][i][j]
                    self.assertLess(abs((loss(p)-loss(q))/(2*eps)-a),2e-9)
        self.assertLess(loss(D.digit_gradient_step(m,x,y,.02)["model"]),g["meanLoss"])
        m=MODELS["mlp"];x=[i%17/16 for i in range(64)];a=D.digit_forward(m,x);b=D.digit_forward(m,x,[19,2.25]);self.assertEqual(b["layers"][0]["usedActivation"][19],2.25);self.assertEqual(a["layers"][0]["activation"],b["layers"][0]["activation"]);self.assertNotEqual(a["logits"],b["logits"])
        c=D.digit_contributions(m,x,1,0,[19,2.25]);self.assertEqual(c["preActivation"],b["logits"][0]);self.near(math.fsum(c["products"])+c["bias"],c["preActivation"])
        self.assertEqual(D.digit_forward([dict(weights=[[1.,2**-54,-1.],[0.,0.,0.]],bias=[0.,0.])],[1.,1.,1.])["logits"][0],2**-54)
    def test_editor_guards(self):
        m=MODELS["mlp"];e=D.DigitEditor(m);x=e.model;x[0]["weights"][0][0]=20;self.assertEqual(e.model,m);e.edit(0,19,63,2);e.edit(1,9,None,-2);edited=e.model;e.reset_layer(0);self.assertEqual(e.model[0],m[0]);self.assertNotEqual(e.model[1],m[1]);self.assertTrue(e.undo());self.assertEqual(e.model,edited);self.assertTrue(e.redo());self.assertTrue(e.reset_all());self.assertEqual(e.model,m);self.assertTrue(e.undo());self.assertTrue(e.edit(0,0,0,5));self.assertFalse(e.can_redo);self.assertFalse(e.edit(0,0,0,5))
        cap=D.DigitEditor(m)
        for i in range(40):cap.edit(0,0,0,1 if i%2 else 2)
        n=0
        while cap.undo():n+=1
        self.assertEqual(n,32);self.assertEqual(D.normalize_digit_pixels([16]*64),[1.]*64)
        for func,args in [(D.digit_model,([None],)),(D.digit_model,([dict(weights=[[0],[0,1]],bias=[0,0])],)),(D.digit_model,([dict(weights=[[float('nan')],[0]],bias=[0,0])],)),(D.digit_forward,(m,[1]*64,[20,0])),(D.digit_forward,(MODELS["linear"],[1]*64,[0,1])),(D.normalize_digit_pixels,([1.5]*64,)),(e.edit,(0,0,0,21)),(D.digit_batch_gradient,(m,[None],[0])),(D.parse_digit_model,("2\t2\n0.000000000000\tbad",))]:
            with self.assertRaises(ValueError):func(*args)
