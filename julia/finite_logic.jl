module FiniteLogic
export analyse_finite_statement, check_finite_certificate
const OPS = ("and","or","implies")
const VARS = ("x","y","z","w")
const SYM = Dict("eq"=>"=","lt"=>"<","le"=>"≤","and"=>"∧","or"=>"∨","implies"=>"→")
const EN = Dict("eq"=>"equals","lt"=>"is less than","le"=>"is at most")
fail(msg)=throw(ArgumentError(msg))
function parse_statement(source)
    source isa AbstractString && ncodeunits(source)<=2048 && all(b->b in (0x09,0x0a,0x0d)||0x20<=b<=0x7e,codeunits(source)) || fail("bounded ASCII")
    ts=split(replace(source,r"[(){},:]"=>s" \g<0> "))
    length(ts)<=256 || fail("token bound")
    i=1
    peek()=i<=length(ts) ? ts[i] : ""
    function take()
        i<=length(ts)||fail("unexpected end")
        t=String(ts[i]);i+=1;t
    end
    expect(t)=take()==t||fail("unexpected token")
    function integer(t)
        occursin(r"^(0|-?[1-9][0-9]{0,5})$",t)||fail("canonical bounded integer")
        parse(Int,t)
    end
    function term(scope)
        t=take()
        if t in VARS
            t in scope||fail("unbound variable")
            return ("var",t)
        end
        ("int",integer(t))
    end
    function formula(scope,depth)
        depth<=12||fail("nesting bound")
        t=peek()
        if t in ("for","there")
            take();expect(t=="for" ? "every" : "exists");v=take()
            v in VARS && !(v in scope)||fail("fresh variable")
            expect("in");expect("{");d=Int[]
            if peek()!="}"
                while true
                    n=integer(take());length(d)<8&&!(n in d)||fail("domain bound or duplicate")
                    push!(d,n);peek()!=","&&break;take()
                end
            end
            expect("}");expect(":")
            return (t=="for" ? "all" : "any",v,d,formula((scope...,v),depth+1))
        elseif t=="not"
            take();expect("(");a=formula(scope,depth+1);expect(")");return ("not",a)
        elseif t=="("
            take();a=formula(scope,depth+1);op=take();op in OPS||fail("expected connective")
            b=formula(scope,depth+1);expect(")");return (op,a,b)
        end
        a=term(scope)
        if peek()=="equals"
            take();op="eq"
        else
            expect("is")
            if peek()=="less"
                take();expect("than");op="lt"
            else
                expect("at");expect("most");op="le"
            end
        end
        (op,a,term(scope))
    end
    ast=formula((),0);i==length(ts)+1||fail("trailing text")
    function cost(a)
        op=a[1]
        op in ("all","any") && return 1+length(a[3])*cost(a[4])
        op=="not" && return 1+cost(a[2])
        op in OPS && return 1+cost(a[2])+cost(a[3])
        1
    end
    cost(ast)<=8192||fail("node bound");ast
end
function render(ast,mode)
    op=ast[1]
    term(t)=t[1]=="int" ? (mode=="lean" ? "($(t[2]) : Int)" : string(t[2])) : (mode=="lean" ? "v_" : "")*t[2]
    if op in ("all","any")
        v,d,b=ast[2:4];f=render(b,mode);ds="{"*join(d,", ")*"}"
        mode=="english"&&return (op=="all" ? "for every " : "there exists ")*v*" in "*ds*": "*f
        mode=="lean"&&return "((["*join(["($n : Int)" for n in d],", ")*"] : List Int)."*op*" (fun v_"*v*" => "*f*"))"
        return (op=="all" ? "∀ " : "∃ ")*v*" ∈ "*ds*", ("*f*")"
    elseif op=="not"
        return (mode=="english" ? "not (" : mode=="lean" ? "(!" : "¬(")*render(ast[2],mode)*")"
    elseif op in OPS
        x,y=render(ast[2],mode),render(ast[3],mode)
        if mode=="lean"
            return op=="implies" ? "((!"*x*") || "*y*")" : "("*x*(op=="and" ? " && " : " || ")*y*")"
        end
        scoped(a,t)=mode=="notation" && a[1] in ("all","any") ? "("*t*")" : t
        return "("*scoped(ast[2],x)*" "*(mode=="english" ? op : SYM[op])*" "*scoped(ast[3],y)*")"
    end
    r=term(ast[2])*" "*(mode=="english" ? EN[op] : SYM[op])*" "*term(ast[3])
    mode=="lean" ? "(decide ("*r*"))" : r
end
function evaluate(ast,env)
    op=ast[1]
    if op in ("all","any")
        v,d,b=ast[2:4];cases=[(value=n,proof=evaluate(b,merge(env,Dict(v=>n)))) for n in d]
        return (truth=(op=="all" ? all : any)(c->c.proof.truth,cases),variable=v,cases=cases)
    elseif op=="not"
        c=evaluate(ast[2],env);return (truth=!c.truth,children=[c])
    elseif op in OPS
        x,y=evaluate(ast[2],env),evaluate(ast[3],env)
        return (truth=op=="and" ? x.truth&&y.truth : op=="or" ? x.truth||y.truth : !x.truth||y.truth,children=[x,y])
    end
    val(t)=t[1]=="int" ? t[2] : env[t[2]]
    x,y=val(ast[2]),val(ast[3])
    (truth=op=="eq" ? x==y : op=="lt" ? x<y : x<=y,operands=[x,y])
end
function analyse_finite_statement(source)
    a=parse_statement(source)
    (ast=a,english=render(a,"english"),notation=render(a,"notation"),lean=render(a,"lean"),certificate=evaluate(a,Dict{String,Int}()),evidence="exact finite model only")
end
function same_certificate(a,b)
    typeof(a)===typeof(b)||return false
    a isa NamedTuple&&return all(same_certificate(x,y) for (x,y) in zip(values(a),values(b)))
    a isa AbstractVector&&return length(a)==length(b)&&all(same_certificate(x,y) for (x,y) in zip(a,b))
    isequal(a,b)
end
check_finite_certificate(source,cert)=same_certificate(analyse_finite_statement(source).certificate,cert)
end
