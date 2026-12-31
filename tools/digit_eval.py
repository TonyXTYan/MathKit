import sys,time,statistics
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from python.digits import parse_digit_model,normalize_digit_pixels,digit_forward
m=parse_digit_model(Path(sys.argv[1]).read_text())
data=[]
for line in sys.stdin:
    a=line.strip().split(",")
    if len(a)!=65 or not all(s.isascii() and s.isdigit() and 1<=len(s)<=2 for s in a):raise ValueError("row")
    v=list(map(int,a))
    if not 0<=v[-1]<=9:raise ValueError("label")
    data.append((normalize_digit_pixels(v[:64]),v[-1]))
def run():
    out=[]
    for x,y in data:
        f=digit_forward(m,x);out.append([f["prediction"],-f["logProbabilities"][y],*f["probabilities"]])
    return out
if "--bench" in sys.argv:
    baseline=run();times=[]
    for _ in range(3):
        t=time.perf_counter();result=run();times.append((time.perf_counter()-t)*1000);assert result==baseline
    print("median_ms="+str(statistics.median(times)),file=sys.stderr)
else:result=run()
for a in result:print("\t".join(map(str,a)))
