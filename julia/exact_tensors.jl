module ExactTensors
export exact_tensor_contract, exact_tensor_kronecker, exact_operator_commutator, exact_bipartite_reduction, exact_real_kraus_channel
function checked(a)
    a isa AbstractVector && 1<=length(a)<=8 && a[1] isa AbstractVector && 1<=length(a[1])<=8 || throw(ArgumentError("Matrix size"))
    n=length(a[1])
    all(r->r isa AbstractVector && length(r)==n && all(x->x isa Integer && !(x isa Bool) && -16<=x<=16,r),a) || throw(ArgumentError("Matrix entries"))
    [[Int(x) for x in r] for r in a]
end
build(m,n,f)=[[f(i,j) for j in 1:n] for i in 1:m]
tr(a)=build(length(a[1]),length(a),(i,j)->a[j][i])
mul(a,b)=build(length(a),length(b[1]),(i,j)->sum(a[i][k]*b[k][j] for k in eachindex(b)))
trace(a)=sum(a[i][i] for i in eachindex(a))
function exact_tensor_contract(a,b)
    a,b=checked(a),checked(b)
    length(a[1])==length(b)||throw(ArgumentError("Contracted dimensions"))
    mul(a,b)
end
function exact_tensor_kronecker(a,b)
    a,b=checked(a),checked(b)
    m,n=length(b),length(b[1])
    build(length(a)*m,length(a[1])*n,(i,j)->a[(i-1)÷m+1][(j-1)÷n+1]*b[(i-1)%m+1][(j-1)%n+1])
end
function exact_operator_commutator(a,b)
    a,b=checked(a),checked(b);n=length(a)
    length(a[1])==length(b)==length(b[1])==n || throw(ArgumentError("Square operators"))
    ab,ba=mul(a,b),mul(b,a)
    (matrix=build(n,n,(i,j)->ab[i][j]-ba[i][j]),traceA=trace(a),traceB=trace(b))
end
function exact_bipartite_reduction(a)
    a=checked(a);left,right=mul(a,tr(a)),mul(tr(a),a)
    denominator=trace(left);denominator>0||throw(ArgumentError("Zero state"))
    (left=left,right=right,denominator=denominator,purityNumerator=sum(v*v for r in left for v in r),purityDenominator=denominator^2)
end
function exact_real_kraus_channel(a,ks,scale)
    a=checked(a)
    ks isa AbstractVector && 1<=length(ks)<=8 && scale isa Integer && !(scale isa Bool) && 1<=scale<=16384 || throw(ArgumentError("Kraus count/scale"))
    ks=map(checked,ks);scale=Int(scale);n=length(a)
    all(k->length(k)==length(ks[1]) && length(k[1])==n,ks)||throw(ArgumentError("Kraus shapes"))
    products=[mul(tr(k),k) for k in ks]
    completeness=build(n,n,(i,j)->sum(p[i][j] for p in products))
    all(completeness[i][j]==(i==j ? scale : 0) for i in 1:n,j in 1:n)||throw(ArgumentError("Kraus completeness"))
    original=exact_bipartite_reduction(a);factors=[mul(k,a) for k in ks];grams=[mul(f,tr(f)) for f in factors]
    out=build(length(ks[1]),length(ks[1]),(i,j)->sum(g[i][j] for g in grams))
    (completeness=completeness,factors=factors,out=out,denominator=scale*original.denominator)
end
end
