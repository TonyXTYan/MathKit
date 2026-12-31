module IntegralHomologySmith
export smith_normal_form,integral_chain_homology
const CAP=Int128(2)^20;const FUEL=512
bounded(x,a,b)=x isa Integer&&!(x isa Bool)&&a<=x<=b ? Int128(x) : throw(ArgumentError("bounded integer"))
dim(x)=Int(bounded(x,0,5))
mat(r,c,data)=(;rows=r,cols=c,data=Int128[x for x in data])
function input(r,c,data)
    r,c=dim(r),dim(c);(data isa Tuple||data isa AbstractVector)&&length(data)==r*c||throw(ArgumentError("flat row-major shape"))
    mat(r,c,[bounded(x,-32,32) for x in data])
end
getm(a,i,j)=a.data[i*a.cols+j+1]
setm(a,i,j,x)=(a.data[i*a.cols+j+1]=x)
copym(a)=mat(a.rows,a.cols,a.data)
eye(n)=mat(n,n,[i==j ? 1 : 0 for i in 0:n-1 for j in 0:n-1])
function bound(a)
    any(x->abs(x)>CAP,a.data)&&throw(ArgumentError("Smith intermediate cap exceeded"));a
end
function mm(a,b)
    a.cols==b.rows||error("matrix shape invariant")
    mat(a.rows,b.cols,[sum((getm(a,i,k)*getm(b,k,j) for k in 0:a.cols-1);init=Int128(0)) for i in 0:a.rows-1 for j in 0:b.cols-1])
end
function rs!(a,i,j)
    for k in 0:a.cols-1;x,y=getm(a,i,k),getm(a,j,k);setm(a,i,k,y);setm(a,j,k,x);end
end
function cs!(a,i,j)
    for k in 0:a.rows-1;x,y=getm(a,k,i),getm(a,k,j);setm(a,k,i,y);setm(a,k,j,x);end
end
function ra!(a,i,j,q)
    for k in 0:a.cols-1;setm(a,i,k,getm(a,i,k)+q*getm(a,j,k));end
end
function ca!(a,i,j,q)
    for k in 0:a.rows-1;setm(a,k,i,getm(a,k,i)+q*getm(a,k,j));end
end
function rn!(a,i)
    for k in 0:a.cols-1;setm(a,i,k,-getm(a,i,k));end
end
function cn!(a,j)
    for k in 0:a.rows-1;setm(a,k,j,-getm(a,k,j));end
end
function smith(original)
    bound(original);a=copym(original);u=eye(a.rows);ui=eye(a.rows);v=eye(a.cols);vi=eye(a.cols);ops=NamedTuple[]
    function record(kind,target,source,multiple,ms...)
        length(ops)<FUEL||throw(ArgumentError("Smith operation fuel exceeded"))
        foreach(bound,ms);push!(ops,(;kind,target,source,multiple=Int128(multiple)))
    end
    function rs(i,j)
        i==j&&return;rs!(a,i,j);rs!(u,i,j);cs!(ui,i,j);record("row-swap",i,j,0,a,u,ui)
    end
    function cs(i,j)
        i==j&&return;cs!(a,i,j);cs!(v,i,j);rs!(vi,i,j);record("column-swap",i,j,0,a,v,vi)
    end
    function ra(i,j,q)
        q==0&&return;ra!(a,i,j,q);ra!(u,i,j,q);ca!(ui,j,i,-q);record("row-add",i,j,q,a,u,ui)
    end
    function ca(i,j,q)
        q==0&&return;ca!(a,i,j,q);ca!(v,i,j,q);ra!(vi,j,i,-q);record("column-add",i,j,q,a,v,vi)
    end
    function rn(i)
        rn!(a,i);rn!(u,i);cn!(ui,i);record("row-negate",i,i,-1,a,u,ui)
    end
    limit=min(a.rows,a.cols);rank=0
    for k in 0:limit-1
        pivot=nothing
        for i in k:a.rows-1,j in k:a.cols-1
            x=getm(a,i,j);if x!=0&&(pivot===nothing||abs(x)<pivot[1]);pivot=(abs(x),i,j);end
        end
        pivot===nothing&&break
        _,i,j=pivot;rs(k,i);cs(k,j)
        while true
            p=getm(a,k,k);p!=0||error("zero pivot invariant")
            i=k+1;while i<a.rows&&getm(a,i,k)==0;i+=1;end
            if i<a.rows;ra(i,k,-(getm(a,i,k)÷p));getm(a,i,k)!=0&&rs(i,k);continue;end
            j=k+1;while j<a.cols&&getm(a,k,j)==0;j+=1;end
            if j<a.cols;ca(j,k,-(getm(a,k,j)÷p));getm(a,k,j)!=0&&cs(j,k);continue;end
            bad=-1
            for r in k+1:a.rows-1
                if any(c->rem(getm(a,r,c),p)!=0,k+1:a.cols-1);bad=r;break;end
            end
            if bad>=0;ra(k,bad,1);continue;end
            p<0&&rn(k);rank+=1;break
        end
    end
    diagonal=[getm(a,i,i) for i in 0:limit-1]
    mm(mm(u,original),v)==a&&mm(u,ui)==eye(a.rows)&&mm(ui,u)==eye(a.rows)&&mm(v,vi)==eye(a.cols)&&mm(vi,v)==eye(a.cols)||error("unimodular transform certificate")
    all((i==j||getm(a,i,j)==0 for i in 0:a.rows-1 for j in 0:a.cols-1))||error("non diagonal result")
    for i in eachindex(diagonal)
        x=diagonal[i]
        (i<=rank ? x>0&&(i==1||rem(x,diagonal[i-1])==0) : x==0)||error("Smith divisibility certificate")
    end
    (;diagonalMatrix=a,diagonal,rank,rowTransform=u,rowInverse=ui,columnTransform=v,columnInverse=vi,operations=ops,certificateValid=true)
end
smith_normal_form(rows,cols,data)=smith(input(rows,cols,data))
submat(a,r0,r1,c0,c1)=mat(r1-r0,c1-c0,[getm(a,i,j) for i in r0:r1-1 for j in c0:c1-1])
col(a,j)=submat(a,0,a.rows,j,j+1)
function integral_chain_homology(p,n,q,lower_data,upper_data)
    p,n,q=dim(p),dim(n),dim(q);lower=input(p,n,lower_data);upper=input(n,q,upper_data)
    all(iszero,mm(lower,upper).data)||throw(ArgumentError("not a chain complex"))
    s=smith(lower);r=s.rank;k=n-r;K=submat(s.columnTransform,0,n,r,n);coordinates=bound(mm(s.columnInverse,upper))
    all(iszero,submat(coordinates,0,r,0,q).data)||error("image outside kernel")
    C=bound(submat(coordinates,r,n,0,q));z=smith(C);G=bound(mm(K,z.rowInverse))
    all(iszero,mm(lower,G).data)||error("generator cycle certificate")
    relations=NamedTuple[]
    for j in 0:z.rank-1
        order=z.diagonal[j+1];generator=col(G,j);witness=col(z.columnTransform,j)
        mat(n,1,generator.data.*order)==mm(upper,witness)||error("torsion relation certificate")
        push!(relations,(;index=j,order,generator=generator.data,witness=witness.data))
    end
    torsionGenerators=filter(x->x.order>1,relations);freeGenerators=[col(G,j).data for j in z.rank:k-1]
    (;lowerSmith=s,quotientSmith=z,kernelBasis=K,imageCoordinates=C,coordinateImage=coordinates,quotientGenerators=G,rankLower=r,rankUpper=z.rank,freeRank=k-z.rank,torsion=[x.order for x in torsionGenerators],relations,torsionGenerators,freeGenerators,certificateValid=true)
end
end
