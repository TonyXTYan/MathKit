module ComplexQubitChannel
include("exact_tensors.jl")
using .ExactTensors: exact_real_kraus_channel
export qubit_channel_exact
const C=Complex{Int64}
seq(a)=a isa AbstractVector || a isa Tuple
integer(x,l,h)=(x isa Integer && !(x isa Bool) && l<=x<=h) ? Int64(x) : throw(ArgumentError("bounded integer required"))
function matrix(a,lo,hi)
    seq(a)&&length(a)==2&&seq(a[1])&&lo<=length(a[1])<=hi||throw(ArgumentError("bounded 2-row matrix"))
    n=length(a[1])
    all(r->seq(r)&&length(r)==n,a)||throw(ArgumentError("rectangular factor"))
    [[begin
        seq(z)&&length(z)==2||throw(ArgumentError("Gaussian integer pair"))
        C(integer(z[1],-5,5),integer(z[2],-5,5))
    end for z in r] for r in a]
end
make(m,n,f)=[[f(i,j) for j in 1:n] for i in 1:m]
dag(a)=make(length(a[1]),length(a),(i,j)->conj(a[j][i]))
product(a,b)=make(length(a),length(b[1]),(i,j)->sum(a[i][k]*b[k][j] for k in eachindex(a[i])))
gram(a)=product(a,dag(a))
trace(a)=sum(a[i][i] for i in eachindex(a))
reals(a)=[[real(z) for z in r] for r in a]
allreal(a)=all(isreal(z) for r in a for z in r)
ck(x)=x||error("internal exact channel certificate failure")
pair(z)=(real(z),imag(z))
pairs(a)=[[pair(z) for z in r] for r in a]
function determinant(a)
    x,y=a[1][1],a[2][2]
    ck(isreal(x)&&isreal(y)&&a[1][2]==conj(a[2][1]))
    Int128(real(x))*Int128(real(y))-Int128(abs2(a[1][2]))
end
function rat(n,d)
    g=gcd(n,d);a=div(n,g);b=div(d,g);b==1 ? string(a) : string(a,"/",b)
end
function fidelity(a,t,b,u)
    den=Int128(t)*Int128(u);tr=trace(product(a,b));overlap=Int128(real(tr));da,db=determinant(a),determinant(b);rad=da*db
    ck(isreal(tr)&&da>=0&&db>=0&&0<=overlap<=den&&(den-overlap)^2>=4rad)
    one=(den-overlap)^2==4rad;zero=overlap==0&&rad==0
    val=one ? 1.0 : zero ? 0.0 : Float64(overlap)/Float64(den)+2sqrt(Float64(rad))/Float64(den)
    (overlap=rat(overlap,den),determinantProduct=rat(rad,den^2),squaredFidelity=val,exactZero=zero,exactOne=one)
end
function qubit_channel_exact(factor,ks,scale,other=nothing)
    A=matrix(factor,1,4);B=other===nothing ? nothing : matrix(other,1,4);scale=integer(scale,1,400)
    seq(ks)&&1<=length(ks)<=4||throw(ArgumentError("1..4 Kraus matrices required"))
    K=[matrix(k,2,2) for k in ks];complete=[product(dag(k),k) for k in K]
    completeness=make(2,2,(i,j)->sum(k[i][j] for k in complete))
    completeness==make(2,2,(i,j)->C(i==j ? scale : 0))||throw(ArgumentError("Kraus completeness failed"))
    columns=[[k[mod(i,2)+1][div(i,2)+1] for i in 0:3] for k in K]
    choi=make(4,4,(i,j)->sum(c[i]*conj(c[j]) for c in columns))
    ptr=make(2,2,(i,j)->sum(choi[2(i-1)+o][2(j-1)+o] for o in 1:2))
    ck(ptr==make(2,2,(i,j)->conj(completeness[i][j]))&&trace(choi)==2scale)
    function state(a)
        g=gram(a);tr=trace(g);t=real(tr);t!=0||throw(ArgumentError("zero state cannot be normalized"))
        ck(isreal(tr)&&determinant(g)>=0)
        factors=[product(k,a) for k in K];grams=[gram(f) for f in factors]
        h=make(2,2,(i,j)->sum(v[i][j] for v in grams));u=scale*t
        action=make(2,2,(o,p)->sum(g[i][j]*choi[2(i-1)+o][2(j-1)+p] for i in 1:2,j in 1:2))
        ck(h==action&&trace(h)==u&&determinant(h)>=0)
        parity=nothing
        if all(allreal,K)&&allreal(a)
            p=exact_real_kraus_channel(reals(a),reals.(K),scale)
            ck(p.denominator==u&&p.out==reals(h)&&p.completeness==reals(completeness)&&p.factors==reals.(factors));parity=true
        end
        record=(inputNumerator=pairs(g),inputDenominator=t,krausFactors=pairs.(factors),outputNumerator=pairs(h),outputDenominator=u,choiActionNumerator=pairs(action),realParentParity=parity)
        (record,g,t,h,u)
    end
    f=state(A);s=B===nothing ? nothing : state(B)
    fid=s===nothing ? nothing : (input=fidelity(f[2],f[3],s[2],s[3]),output=fidelity(f[4],f[5],s[4],s[5]))
    (completeness=pairs(completeness),choiColumns=[[pair(v) for v in c] for c in columns],choiNumerator=pairs(choi),choiDenominator=scale,choiTraceOutNumerator=pairs(ptr),first=f[1],second=s===nothing ? nothing : s[1],fidelity=fid)
end
end
