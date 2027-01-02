"""Inspectable bounded digit-classifier references; reuse parent affine/softmax."""
import math,re
from .inference_softmax import dense_layer,stable_softmax,softmax_cross_entropy
LIMIT=20;HISTORY=32

def _real(x,lo,hi):
    if type(x) not in (int,float) or not lo<=x<=hi or not math.isfinite(x):raise ValueError("numeric bound")
    return float(x)
def _count(x,lo,hi):
    if type(x) is not int or not lo<=x<=hi:raise ValueError("integer bound")
    return x
def _vec(v,n,lo,hi):
    if not isinstance(v,(list,tuple)) or len(v)!=n:raise ValueError("vector shape")
    return [_real(x,lo,hi) for x in v]
def digit_model(layers):
    if not isinstance(layers,(list,tuple)) or len(layers) not in (1,2):raise ValueError("one or two layers")
    d=0;out=[]
    for i,l in enumerate(layers):
        if not isinstance(l,dict) or not isinstance(l.get("weights"),(list,tuple)) or not l["weights"] or not isinstance(l["weights"][0],(list,tuple)):raise ValueError("matrix shape")
        w=l["weights"];n=_count(len(w),2 if i==len(layers)-1 else 1,10 if i==len(layers)-1 else 20)
        if i==0:d=_count(len(w[0]),1,64)
        out.append(dict(weights=[_vec(r,d,-LIMIT,LIMIT) for r in w],bias=_vec(l.get("bias"),n,-LIMIT,LIMIT)));d=n
    return out
def parse_digit_model(text):
    if not isinstance(text,str) or len(text)>40000:raise ValueError("model text size")
    lines=text.rstrip().splitlines()
    if not lines:raise ValueError("missing dimensions")
    tok=lines[0].split("\t")
    if not all(re.fullmatch(r"[0-9]{1,2}",s) for s in tok):raise ValueError("dimension token")
    dims=list(map(int,tok))
    if len(dims) not in (2,3) or not 1<=dims[0]<=64 or not 2<=dims[-1]<=10 or (len(dims)==3 and not 1<=dims[1]<=20):raise ValueError("dimension bound")
    if len(lines)!=1+sum(dims[1:]):raise ValueError("row count")
    row=1;out=[]
    for d,n in zip(dims,dims[1:]):
        w=[];b=[]
        for _ in range(n):
            t=lines[row].split("\t");row+=1
            if len(t)!=d+1 or not all(re.fullmatch(r"-?[0-9]{1,2}\.[0-9]{12}",s) for s in t):raise ValueError("weight token")
            v=list(map(float,t));b.append(v[0]);w.append(v[1:])
        out.append(dict(weights=w,bias=b))
    return digit_model(out)
def normalize_digit_pixels(pixels):
    if not isinstance(pixels,(list,tuple)) or len(pixels)!=64:raise ValueError("pixel shape")
    return [_count(x,0,16)/16 for x in pixels]
def _block_dense(w,b,x,activation="linear"):
    pre=[];act=[]
    for r in range(0,len(w),16):
        a=dense_layer(w[r:r+16],b[r:r+16],x,activation);pre.extend(a["preActivation"]);act.extend(a["activation"])
    return dict(input=list(x),preActivation=pre,activation=act)
def _transpose(a):return [list(v) for v in zip(*a)]
def _forward(m,x,override=None):
    x=_vec(x,len(m[0]["weights"][0]),0,1);traces=[];a=x
    for i,l in enumerate(m):
        hidden=i<len(m)-1;r=_block_dense(l["weights"],l["bias"],a,"relu" if hidden else "linear")
        r["usedActivation"]=r["activation"][:]
        if hidden and override is not None:
            if not isinstance(override,(list,tuple)) or len(override)!=2:raise ValueError("override [index,value]")
            r["usedActivation"][_count(override[0],0,len(l["weights"])-1)]=_real(override[1],0,1300)
        traces.append(r);a=r["usedActivation"]
    if len(m)==1 and override is not None:raise ValueError("linear model has no hidden activation")
    return dict(input=x,layers=traces,logits=a[:],override=None if override is None else list(override),**stable_softmax(a))
def digit_forward(layers,x,override=None):return _forward(digit_model(layers),x,override)
def digit_contributions(layers,x,layer,row,override=None):
    m=digit_model(layers);f=_forward(m,x,override);i=_count(layer,0,len(m)-1);j=_count(row,0,len(m[i]["weights"])-1);r=f["layers"][i]
    return dict(products=[w*v for w,v in zip(m[i]["weights"][j],r["input"])],bias=m[i]["bias"][j],preActivation=r["preActivation"][j])
def _mean_outer(ds,xs):
    d=_transpose(ds);x=_transpose(xs);n=len(ds);b=[0.]*len(d)
    cols=[[v/n for v in _block_dense(d,b,c)["preActivation"]] for c in x]
    return dict(weights=_transpose(cols),bias=[v/n for v in _block_dense(d,b,[1.]*n)["preActivation"]])
def digit_batch_gradient(layers,features,labels):
    m=digit_model(layers)
    if not isinstance(features,(list,tuple)) or not isinstance(labels,(list,tuple)) or len(features)!=len(labels):raise ValueError("batch shape")
    n=_count(len(features),1,64);k=len(m[-1]["weights"]);ys=[_count(y,0,k-1) for y in labels]
    fs=[_forward(m,x) for x in features];last=[softmax_cross_entropy(f["logits"],y) for f,y in zip(fs,ys)];dl=[s["gradient"] for s in last]
    grad=[_mean_outer(dl,[f["layers"][-1]["input"] for f in fs])];kinks=0
    if len(m)==2:
        vt=_transpose(m[1]["weights"]);b=[0.]*len(vt);dh=[]
        for d,f in zip(dl,fs):
            z=f["layers"][0]["preActivation"];kinks+=sum(v==0 for v in z);dh.append([v if a>0 else 0. for v,a in zip(_block_dense(vt,b,d)["preActivation"],z)])
        grad.insert(0,_mean_outer(dh,[f["input"] for f in fs]))
    return dict(gradients=grad,meanLoss=math.fsum(s["loss"] for s in last)/n,correct=sum(s["prediction"]==y for s,y in zip(last,ys)),count=n,kinks=kinks)
def digit_gradient_step(layers,features,labels,rate):
    rate=_real(rate,math.ulp(0.),1);m=digit_model(layers);before=digit_batch_gradient(m,features,labels)
    next_model=[dict(weights=[[w-rate*g for w,g in zip(row,gr)] for row,gr in zip(l["weights"],d["weights"])],bias=[b-rate*g for b,g in zip(l["bias"],d["bias"])]) for l,d in zip(m,before["gradients"])]
    return dict(model=digit_model(next_model),before=before)
class DigitEditor:
    def __init__(self,model):
        self.__base=digit_model(model);self.__current=digit_model(model);self.__past=[];self.__future=[]
    @property
    def model(self):return digit_model(self.__current)
    @property
    def baseline(self):return digit_model(self.__base)
    @property
    def can_undo(self):return bool(self.__past)
    @property
    def can_redo(self):return bool(self.__future)
    def _commit(self,model):
        m=digit_model(model)
        if m==self.__current:return False
        self.__past.append(self.__current);self.__past=self.__past[-HISTORY:];self.__current=m;self.__future=[];return True
    def edit(self,layer,row,column,value):
        m=self.model;i=_count(layer,0,len(m)-1);j=_count(row,0,len(m[i]["weights"])-1);v=_real(value,-LIMIT,LIMIT)
        if column is None:m[i]["bias"][j]=v
        else:m[i]["weights"][j][_count(column,0,len(m[i]["weights"][j])-1)]=v
        return self._commit(m)
    def reset_layer(self,layer):
        m=self.model;i=_count(layer,0,len(m)-1);m[i]=self.baseline[i];return self._commit(m)
    def reset_all(self):return self._commit(self.baseline)
    def undo(self):
        if not self.can_undo:return False
        self.__future.append(self.__current);self.__current=self.__past.pop();return True
    def redo(self):
        if not self.can_redo:return False
        self.__past.append(self.__current);self.__current=self.__future.pop();return True
