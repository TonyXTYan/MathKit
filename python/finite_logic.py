"""Exact bounded finite logic; source is data, never Python code."""
import re
OPS = {'and', 'or', 'implies'}
VARS = {'x', 'y', 'z', 'w'}
SYMBOL = {'eq':'=', 'lt':'<','le':'≤','and':'∧','or':'∨','implies':'→'}
EN = {'eq':'equals','lt':'is less than','le':'is at most'}
def parse(source):
    if not isinstance(source,str) or len(source)>2048 or re.search(r'[^\x09\x0a\x0d\x20-\x7e]',source):
        raise ValueError('controlled English requires bounded ASCII')
    ts=re.sub(r'[(){},:]',r' \g<0> ',source).split()
    if len(ts)>256: raise ValueError('token bound')
    i=0
    def peek(): return ts[i] if i<len(ts) else None
    def take():
        nonlocal i
        if i==len(ts): raise ValueError('unexpected end')
        t=ts[i];i+=1;return t
    def expect(t):
        if take()!=t: raise ValueError('expected '+t)
    def integer(t):
        if not re.fullmatch(r'0|-?[1-9][0-9]{0,5}',t):raise ValueError('canonical bounded integer')
        return int(t)
    def term(scope):
        t=take()
        if t in VARS:
            if t not in scope:raise ValueError('unbound variable')
            return ['var',t]
        return ['int',integer(t)]
    def formula(scope,depth):
        if depth>12:raise ValueError('nesting bound')
        t=peek()
        if t in ('for','there'):
            take();expect('every' if t=='for' else 'exists');v=take()
            if v not in VARS or v in scope:raise ValueError('fresh variable required')
            expect('in');expect('{');d=[]
            if peek()!='}':
                while True:
                    n=integer(take())
                    if n in d or len(d)>=8:raise ValueError('domain bound or duplicate')
                    d.append(n)
                    if peek()!=',':break
                    take()
            expect('}');expect(':');return ['all' if t=='for' else 'any',v,d,formula((*scope,v),depth+1)]
        if t=='not':
            take();expect('(');a=formula(scope,depth+1);expect(')');return ['not',a]
        if t=='(':
            take();a=formula(scope,depth+1);op=take()
            if op not in OPS:raise ValueError('binary connective required')
            b=formula(scope,depth+1);expect(')');return [op,a,b]
        a=term(scope)
        if peek()=='equals':take();op='eq'
        else:
            expect('is')
            if peek()=='less':take();expect('than');op='lt'
            else:expect('at');expect('most');op='le'
        return [op,a,term(scope)]
    a=formula((),0)
    if i!=len(ts):raise ValueError('trailing text')
    def cost(a):
        op=a[0]
        if op in ('all','any'):return 1+len(a[2])*cost(a[3])
        if op=='not':return 1+cost(a[1])
        if op in OPS:return 1+cost(a[1])+cost(a[2])
        return 1
    if cost(a)>8192:raise ValueError('finite evaluation exceeds node bound')
    return a

def _render(ast,mode):
    def term(t):
        return ('('+str(t[1])+' : Int)' if mode=='lean' else str(t[1])) if t[0]=='int' else ('v_' if mode=='lean' else '')+t[1]
    op,*args=ast
    if op in ('all','any'):
        a,b,c=args;d='{'+', '.join(map(str,b))+'}'
        if mode=='english':return ('for every ' if op=='all' else 'there exists ')+a+' in '+d+': '+_render(c,mode)
        if mode=='lean':return '((['+', '.join('('+str(n)+' : Int)' for n in b)+'] : List Int).'+op+' (fun v_'+a+' => '+_render(c,mode)+'))'
        return ('∀ ' if op=='all' else '∃ ')+a+' ∈ '+d+', ('+_render(c,mode)+')'
    if op=='not':return ('not (' if mode=='english' else '(!' if mode=='lean' else '¬(')+_render(args[0],mode)+')'
    a,b=args
    if op in OPS:
        x,y=_render(a,mode),_render(b,mode)
        if mode=='lean':return '((!'+x+') || '+y+')' if op=='implies' else '('+x+(' && ' if op=='and' else ' || ')+y+')'
        def scoped(child,text):return '('+text+')' if mode=='notation' and child[0] in ('all','any') else text
        return '('+scoped(a,x)+' '+(op if mode=='english' else SYMBOL[op])+' '+scoped(b,y)+')'
    return '(decide ('+term(a)+' '+SYMBOL[op]+' '+term(b)+'))' if mode=='lean' else term(a)+' '+(EN[op] if mode=='english' else SYMBOL[op])+' '+term(b)

def _evaluate(ast,env):
    op,*args=ast
    if op in ('all','any'):
        v,d,body=args;cases=[{'value':n,'proof':_evaluate(body,{**env,v:n})} for n in d]
        return {'truth':(all if op=='all' else any)(x['proof']['truth'] for x in cases),'variable':v,'cases':cases}
    if op=='not':
        c=_evaluate(args[0],env);return {'truth':not c['truth'],'children':[c]}
    if op in OPS:
        a,b=(_evaluate(x,env) for x in args);x,y=a['truth'],b['truth']
        return {'truth':x and y if op=='and' else x or y if op=='or' else not x or y,'children':[a,b]}
    x,y=(t[1] if t[0]=='int' else env[t[1]] for t in args)
    return {'truth':x==y if op=='eq' else x<y if op=='lt' else x<=y,'operands':[x,y]}

def analyse_finite_statement(source):
    a=parse(source)
    return {'ast':a,'english':_render(a,'english'),'notation':_render(a,'notation'),'lean':_render(a,'lean'),'certificate':_evaluate(a,{}),'evidence':'exact finite model only'}

def _same(a,b):
    if type(a)!=type(b):return False
    if isinstance(a,list):return len(a)==len(b) and all(_same(x,y) for x,y in zip(a,b))
    if isinstance(a,dict):return a.keys()==b.keys() and all(_same(v,b[k]) for k,v in a.items())
    return a==b
def check_finite_certificate(source,certificate):
    return _same(analyse_finite_statement(source)['certificate'],certificate)
