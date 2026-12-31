"""Read-only exact SymPy oracle. Input columns fixed; --write explicitly regenerates expectations."""
from pathlib import Path
import sys
import sympy as sp
def parse(x):
    return sp.Matrix([[sp.Integer(z.split(':')[0])+sp.I*sp.Integer(z.split(':')[1]) for z in r.split(',')] for r in x.split(';')])
def row(r):return ','.join(f'{sp.re(z)}:{sp.im(z)}' for z in r)
def mat(a):return ';'.join(row(a.row(i)) for i in range(a.rows))
def mats(a):return '!'.join(map(mat,a))
def b(x):return '-' if x is None else '1' if x else '0'
def rational(x):return str(sp.cancel(x))
def canon(a):return a.applyfunc(sp.expand)
def reference(A,K,D,B):
    complete=canon(sum((k.H*k for k in K),sp.zeros(2)));assert complete==D*sp.eye(2)
    cols=[sp.Matrix([k[o,i] for i in range(2) for o in range(2)]) for k in K]
    J=canon(sum((c*c.H for c in cols),sp.zeros(4)));ptr=sp.Matrix(2,2,lambda i,j:sum(J[2*i+o,2*j+o] for o in range(2)))
    assert ptr==D*sp.eye(2) and sp.trace(J)==2*D
    def state(a):
        g=canon(a*a.H);t=sp.trace(g);assert t>0
        factors=[canon(k*a) for k in K];h=canon(sum((k*g*k.H for k in K),sp.zeros(2)));u=D*t
        action=canon(sp.Matrix(2,2,lambda o,p:sum(g[i,j]*J[2*i+o,2*j+p] for i in range(2) for j in range(2))))
        assert h==action and sp.trace(h)==u and g.det()>=0 and h.det()>=0
        parity=True if all(sp.im(x)==0 for x in a) and all(sp.im(x)==0 for k in K for x in k) else None
        return [mat(g),str(t),mats(factors),mat(h),str(u),mat(action),b(parity)],g,t,h,u
    def fidelity(g,t,h,u):
        rho,sigma=g/t,h/u;over=sp.simplify(sp.trace(rho*sigma));rad=sp.simplify(rho.det()*sigma.det())
        assert 0<=over<=1 and rad>=0 and (1-over)**2>=4*rad
        return [rational(over),rational(rad),b(over==0 and rad==0),b((1-over)**2==4*rad)]
    f=state(A);result=[mat(complete),';'.join(row(c) for c in cols),mat(J),str(D),mat(ptr),*f[0]]
    if B is None:return '|'.join(result+['-','-'])
    q=state(B);return '|'.join(result+q[0]+fidelity(f[1],f[2],q[1],q[2])+fidelity(f[3],f[4],q[3],q[4]))
if __name__=='__main__':
    p=Path(__file__).resolve().parents[1]/'tests/fixtures/complex-qubit-channel.tsv'
    original=p.read_text();lines=[]
    for l in original.splitlines():
        d,a,k,other,_=l.split('\t');e=reference(parse(a),[parse(x) for x in k.split('!')],int(d),None if other=='-' else parse(other))
        lines.append('\t'.join([d,a,k,other,e]))
    result='\n'.join(lines)+'\n';assert len(lines)==98
    if '--write' in sys.argv:p.write_text(result)
    else:assert result==original
    print(len(lines),'independent exact complex density/Choi and fidelity radical references')
