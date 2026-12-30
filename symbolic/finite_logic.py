"""Independent finite-model oracle: construct symbolic relations and expand
   explicit quantifiers; no parser implementation or numerical sampling."""
from pathlib import Path
import sys
import sympy as sp
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from python.finite_logic import analyse_finite_statement
from itertools import product
def term(t,env):
    return sp.Integer(t) if isinstance(t,int) else env[t]
def oracle(a,env):
    op,*args=a
    if op in ('all','any'):
        v,d,b=args
        cs=[oracle(b,{**env,v:sp.Integer(n)}) for n in d]
        t=(sp.And if op=='all' else sp.Or)(*(x[0] for x in cs))
        return t,('Q'+str(int(bool(t)))+':'+v+'['+','.join(str(n)+':'+c[1] for n,c in zip(d,cs))+']')
    if op=='not':
        b=oracle(args[0],env);t=sp.Not(b[0]);return t,'C'+str(int(bool(t)))+'['+b[1]+']'
    if op in ('and','or','implies'):
        x,y=(oracle(z,env) for z in args)
        t={'and':sp.And,'or':sp.Or,'implies':sp.Implies}[op](x[0],y[0])
        return t,'C'+str(int(bool(t)))+'['+x[1]+','+y[1]+']'
    x,y=(term(t,env) for t in args)
    t={'eq':sp.Eq,'lt':sp.Lt,'le':sp.Le}[op](x,y)
    return t,'A'+str(int(bool(t)))+':'+str(x)+','+str(y)
def english(a):
    op,*args=a
    if op in ('all','any'):
        v,d,b=args
        return ('for every ' if op=='all' else 'there exists ')+v+' in {'+', '.join(map(str,d))+'}: '+english(b)
    if op=='not':return 'not ('+english(args[0])+')'
    if op in ('and','or','implies'):return '('+english(args[0])+' '+op+' '+english(args[1])+')'
    return str(args[0])+' '+{'eq':'equals','lt':'is less than','le':'is at most'}[op]+' '+str(args[1])
def signature(c):
    t=str(int(c['truth']))
    if 'operands' in c:return 'A'+t+':'+','.join(map(str,c['operands']))
    if 'cases' in c:return 'Q'+t+':'+c['variable']+'['+','.join(str(z['value'])+':'+signature(z['proof']) for z in c['cases'])+']'
    return 'C'+t+'['+','.join(signature(z) for z in c['children'])+']'
def corpus():
    domains=[[],[-2,1],[-1,0,1],[0,2]]
    for q,r,c in product(('all','any'),('all','any'),('eq','lt','le')):
        for i in range(4):
            p=(q,'x',domains[i],(r,'y',domains[(i+1)%4],(c,'x','y')))
            yield p
            yield ('not',p)
    for op in ('and','or','implies'):
        yield ('all','x',[-1,0,1],(op,('lt','x',0),('le','x',0)))
    yield ('all','x',list(range(8)),('all','y',list(range(8)),('all','z',list(range(8)),('any','w',list(range(8)),('eq','z','w')))))
def main():
    lines=[]
    for a in corpus():
        s=english(a);truth,sig=oracle(a,{})
        computed=analyse_finite_statement(s)
        assert computed['certificate']['truth']==bool(truth)
        assert signature(computed['certificate'])==sig
        lines.append(f'{str(bool(truth)).lower()}\t{s}\t{sig}')
    expected='\n'.join(lines)+'\n'
    path=ROOT/'tests/logic-oracle.tsv'
    if sys.argv[1:]==['--write-fixtures']:path.write_text(expected)
    else:assert path.read_text()==expected
    print(len(lines),'SymPy exact truth/certificate cases')
if __name__=='__main__':main()
