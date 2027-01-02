"""Reproducible fixed UCI Optdigits references. Writes no rows of the scans.
Default checks immutable derived files; --write explicitly regenerates them.
OPENBLAS_NUM_THREADS=1 python tools/train_digit_models.py /path/to/uci-optdigits.zip
Alpaydin & Kaynak (1998), DOI 10.24432/C50P49, CC BY 4.0.
"""
import argparse, hashlib, io, json, zipfile
from pathlib import Path
import numpy as np

SOURCE="https://archive.ics.uci.edu/dataset/80/optical+recognition+of+handwritten+digits"
ATTRIBUTION="Alpaydin, E. & Kaynak, C. (1998). Optical Recognition of Handwritten Digits [Dataset]. UCI Machine Learning Repository."
SHA={"archive":"0d7b054fea010270e9b3f06411c654c5e59547732ad626381980baffe0a23fb0","train":"e1b683cc211604fe8fd8c4417e6a69f31380e0c61d4af22e93cc21e9257ffedd","test":"6ebb3d2fee246a4e99363262ddf8a00a3c41bee6014c373ed9d9216ba7f651b8"}
SEED=43291; EPOCHS=100; BATCH=64; ETA=.005; SPLIT_SEED=120987

def sha(b):return hashlib.sha256(b).hexdigest()
def read(path):
    assert sha(path.read_bytes())==SHA["archive"],"archive hash mismatch"
    with zipfile.ZipFile(path) as z:raw=[z.read(n) for n in ("optdigits.tra","optdigits.tes")]
    assert [sha(b) for b in raw]==[SHA["train"],SHA["test"]]
    data=[np.loadtxt(io.BytesIO(x),delimiter=",",dtype=np.int64) for x in raw]
    assert [m.shape for m in data]==[(3823,65),(1797,65)]
    for a in data:
        assert np.all((0<=a[:,:64])&(a[:,:64]<=16)) and np.all((0<=a[:,64])&(a[:,64]<=9))
    train_set=set(map(tuple,data[0][:,:64]));test_set=set(map(tuple,data[1][:,:64]))
    assert len(train_set)==3823 and len(test_set)==1797 and not train_set&test_set
    return [(a[:,:64]/16.,a[:,64]) for a in data]

def forward(params,x):
    if len(params)==4:
        W,b,V,c=params;a=x@W.T+b;h=np.maximum(a,0.);l=h@V.T+c
    else:
        W,b=params;a=None;h=x;l=x@W.T+b
    e=np.exp(l-l.max(axis=1,keepdims=True));q=e/e.sum(axis=1,keepdims=True)
    return a,h,l,q

def metrics(params,x,y):
    a,h,l,q=forward(params,x);pred=q.argmax(axis=1)
    correct=int((pred==y).sum());n=len(y);cm=np.zeros((10,10),dtype=int);np.add.at(cm,(y,pred),1)
    loss=float(-np.log(q[np.arange(n),y]).mean())
    brier=float(np.square(q-np.eye(10)[y]).sum(axis=1).mean())
    conf=q.max(axis=1);bins=np.minimum(9,np.floor(conf*10).astype(int));reliability=[];ece=0.
    for i in range(10):
        sel=bins==i;count=int(sel.sum());hits=int((pred[sel]==y[sel]).sum());c=float(conf[sel].mean()) if count else None
        reliability.append({"bin":i,"count":count,"correct":hits,"meanConfidence":c})
        if count:ece+=count/n*abs(hits/count-c)
    return {"count":n,"correct":correct,"accuracy":correct/n,"nll":loss,"brier":brier,"ece10":float(ece),"confusion":cm.tolist(),"reliability":reliability}

def train(kind,X,y):
    rng=np.random.default_rng(SEED if kind=="mlp" else SEED+1)
    if kind=="mlp":
        W=rng.normal(0,np.sqrt(2/64),(20,64));b=np.zeros(20);V=rng.normal(0,np.sqrt(2/20),(10,20));c=np.zeros(10);params=[W,b,V,c]
    else:params=[np.zeros((10,64)),np.zeros(10)]
    m=[np.zeros_like(a) for a in params];v=[np.zeros_like(a) for a in params];step=0;trace=[]
    for epoch in range(EPOCHS):
        order=rng.permutation(len(X))
        for start in range(0,len(order),BATCH):
            ix=order[start:start+BATCH];x=X[ix];label=y[ix]
            a,h,l,q=forward(params,x);dl=q.copy();dl[np.arange(len(ix)),label]-=1;dl/=len(ix)
            if kind=="mlp":
                dh=(dl@params[2])*(a>0);g=[dh.T@x,dh.sum(axis=0),dl.T@h,dl.sum(axis=0)]
            else:g=[dl.T@x,dl.sum(axis=0)]
            step+=1
            for i,(param,grad) in enumerate(zip(params,g)):
                m[i]=.9*m[i]+.1*grad;v[i]=.999*v[i]+.001*grad*grad
                param-=ETA*(m[i]/(1-.9**step))/(np.sqrt(v[i]/(1-.999**step))+1e-8)
        if epoch==0 or (epoch+1)%10==0:
            q=forward(params,X)[3];loss=float(-np.log(q[np.arange(len(y)),y]).mean());right=int((q.argmax(axis=1)==y).sum())
            trace.append({"epoch":epoch+1,"loss":loss,"correct":right})
    for p in params:p[:]=np.round(p,12)
    return params,trace

def tsv(params):
    dims=[params[0].shape[1]]+[params[i].shape[0] for i in range(0,len(params),2)]
    rows=["\t".join(map(str,dims))]
    for i in range(0,len(params),2):
        W,b=params[i:i+2]
        for row,bias in zip(W,b):rows.append("\t".join(f"{float(x):.12f}" for x in [bias,*row]))
    return "\n".join(rows)+"\n"

def main():
    ap=argparse.ArgumentParser();ap.add_argument("archive",type=Path);ap.add_argument("--write",action="store_true");args=ap.parse_args()
    (X,y),(T,t)=read(args.archive)
    idx=np.random.default_rng(SPLIT_SEED).permutation(len(X));val=idx[:764];fit=idx[764:]
    assert len(fit)==3059 and len(set(fit)&set(val))==0
    out=Path(__file__).resolve().parents[1]/"data"/"digits";artifacts={}
    metadata={"attribution":ATTRIBUTION,"source":SOURCE,"doi":"https://doi.org/10.24432/C50P49","license":"CC BY 4.0","licenseUrl":"https://creativecommons.org/licenses/by/4.0/","inputHashes":SHA,"preprocessing":"Original UCI 8x8 block intensities divided by 16; derived weights rounded to 12 decimal places. The training rows are not included. The test rows are in scans.txt beside this file, as the numbers 0 to 16 that they came in.","officialSplit":{"train":3823,"test":1797,"writers":"30 training writers; 13 different test writers"},"validation":{"seed":SPLIT_SEED,"fit":len(fit),"holdout":len(val),"indicesSha256":sha(np.asarray(idx,dtype="<i8").tobytes()),"scope":"Train-only row split; writer IDs unavailable in processed rows, not writer-independent. Separate fixed-schedule validation models never evaluated on test. No tuning, calibration fitting or checkpoint selection."},"schedule":{"epochs":EPOCHS,"batch":BATCH,"learningRate":ETA,"optimizer":"Adam beta1=.9 beta2=.999 eps=1e-8; ReLU derivative zero at zero","numpy":np.__version__,"blasThreadsRequired":1},"models":{}}
    for kind in ("mlp","linear"):
        params,trace=train(kind,X,y)
        validation_params,validation_trace=train(kind,X[fit],y[fit])
        content=tsv(params);artifacts[kind+".tsv"]=content
        metadata["models"][kind]={"architecture":[64,20,10] if kind=="mlp" else [64,10],"seed":SEED if kind=="mlp" else SEED+1,"fileSha256":sha(content.encode()),"trainTrace":trace,"train":metrics(params,X,y),"test":metrics(params,T,t),"trainOnlyValidation":metrics(validation_params,X[val],y[val]),"validationTrace":validation_trace}
        if kind=="mlp":
            # Recreate original fixed-schedule public-data model artifact in memory.
            a,h,l,q=forward(params,(np.arange(64)%17/16)[None,:]);m=metadata["models"][kind]["test"];probe=np.arange(64)%17/16
            legacy={"source":ATTRIBUTION,"url":SOURCE,"doi":"https://doi.org/10.24432/C50P49","license":"CC BY 4.0","licenseUrl":"https://creativecommons.org/licenses/by/4.0/","archiveSha256":SHA["archive"],"trainSha256":SHA["train"],"testSha256":SHA["test"],"trainSize":len(y),"testSize":len(t),"correct":m["correct"],"testLoss":m["nll"],"accuracy":m["accuracy"],"confusion":m["confusion"],"seed":SEED,"epochs":EPOCHS,"batch":BATCH,"learningRate":ETA,"architecture":[64,20,10],"normalization":"cell intensity divided by 16","trainTrace":trace,"numpy":np.__version__}
            obj={"weights":{k:p.tolist() for k,p in zip(["W","b","V","c"],params)},"meta":legacy,"fixture":{"input":probe.tolist(),"z":a[0].tolist(),"h":h[0].tolist(),"logits":l[0].tolist(),"prob":q[0].tolist()}}
            generated="// Generated by training/train_digits.py; CC BY 4.0 attribution below. No raw UCI examples in this artifact.\nexport const trained="+json.dumps(obj,separators=(",",":"))+";\n"
            assert sha(generated.encode())=="b4f99d6bf1951077f4178ccb0021e36f5b7f1501ff98048edad13a44c46fea73","prior MLP snapshot not reproduced"
            metadata["models"][kind]["priorArtifactSha256"]=sha(generated.encode())
    artifacts["metadata.json"]=json.dumps(metadata,indent=2,sort_keys=True)+"\n"
    for name,content in artifacts.items():
        if args.write:(out/name).write_text(content)
        else:assert (out/name).read_text()==content,name+" differs"
    for name,m in metadata["models"].items():
        print(name,"test",m["test"]["correct"],m["test"]["nll"],"Brier",m["test"]["brier"],"ECE",m["test"]["ece10"],"train-only validation",m["trainOnlyValidation"]["correct"],m["trainOnlyValidation"]["nll"],"model SHA256",m["fileSha256"])
    print("Verified prior MLP exact artifact hash",metadata["models"]["mlp"]["priorArtifactSha256"])
if __name__=="__main__":main()
