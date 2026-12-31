"""Independent all-row held-out parity; raw input piped, never committed.
OPENBLAS_NUM_THREADS=1 python tools/verify_digit_models.py <archive> --rust <binary> --julia <julia> [--bench]
"""
import argparse,io,json,platform,subprocess,sys,zipfile
from pathlib import Path
import numpy as np
from train_digit_models import read,forward,metrics
ROOT=Path(__file__).resolve().parents[1]
def params(path):
    lines=path.read_text().splitlines();dims=list(map(int,lines[0].split()));out=[];i=1
    for k in dims[1:]:
        a=np.array([list(map(float,r.split())) for r in lines[i:i+k]]);i+=k;out.extend([a[:,1:],a[:,0]])
    return out
def main():
    ap=argparse.ArgumentParser();ap.add_argument("archive",type=Path);ap.add_argument("--rust",required=True);ap.add_argument("--julia",required=True);ap.add_argument("--bench",action="store_true");a=ap.parse_args()
    _,(X,Y)=read(a.archive)
    with zipfile.ZipFile(a.archive) as z:raw=z.read("optdigits.tes")
    meta=json.loads((ROOT/"data/digits/metadata.json").read_text())
    commands={"JS":["node",str(ROOT/"tools/digit-eval.mjs")],"Python":[sys.executable,str(ROOT/"tools/digit_eval.py")],"Rust":[a.rust],"Julia":[a.julia,"--startup-file=no",str(ROOT/"tools/digit_eval.jl")]}
    print("platform",platform.platform(),"NumPy",np.__version__,flush=True)
    for kind in ("linear","mlp"):
        path=ROOT/"data"/"digits"/(kind+".tsv");ps=params(path);_,_,z,q=forward(ps,X);pred=q.argmax(axis=1);loss=-np.log(q[np.arange(len(Y)),Y]);reference=metrics(ps,X,Y)
        assert reference==meta["models"][kind]["test"],"metadata mismatch"
        for language,command in commands.items():
            r=subprocess.run(command+[str(path)]+(["--bench"] if a.bench else []),input=raw,capture_output=True,check=True)
            got=np.loadtxt(io.BytesIO(r.stdout),delimiter="\t")
            assert got.shape==(1797,12) and np.array_equal(got[:,0],pred)
            d=float(np.max(np.abs(got[:,2:]-q)));ld=float(np.max(np.abs(got[:,1]-loss)))
            assert d<2e-12 and ld<2e-11,(language,kind,d,ld)
            cm=np.zeros((10,10),int);np.add.at(cm,(Y,got[:,0].astype(int)),1);assert cm.tolist()==reference["confusion"]
            probs=got[:,2:];conf=probs.max(axis=1);bins=np.minimum(9,np.floor(conf*10).astype(int));ece=0.
            for j in range(10):
                sel=bins==j
                assert int(sel.sum())==reference["reliability"][j]["count"]
                if sel.any():ece+=sel.mean()*abs((pred[sel]==Y[sel]).mean()-conf[sel].mean())
            assert abs(ece-reference["ece10"])<2e-12
            brier=float(np.square(probs-np.eye(10)[Y]).sum(axis=1).mean());assert abs(brier-reference["brier"])<2e-12
            print(language,kind,"1797 exact predictions/confusion; max p",d,"max NLL",ld,"ECE",ece,"Brier",brier,r.stderr.decode().strip(),flush=True)
if __name__=="__main__":main()
