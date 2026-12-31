module TiledMatrix
export tiled_matmul,deterministic_reduction,deterministic_scan
const MIN=2.0^-450;const MAX=2.0^450
function scalar(x)
    x isa Real&&!(x isa Bool)&&-MAX<=x<=MAX||throw(ArgumentError("Outside safe product domain"))
    v=Float64(x);isfinite(v)&&(x==0||v!=0&&abs(v)>=MIN)||throw(ArgumentError("Outside safe product domain"));iszero(v) ? 0. : v
end
function count(x,l,h)
    x isa Integer&&!(x isa Bool)&&l<=x<=h||throw(ArgumentError("Invalid bounded dimension"));Int(x)
end
function vector(x,n)
    x isa AbstractVector&&length(x)==n||throw(ArgumentError("Invalid vector shape"));Float64[scalar(v) for v in x]
end
@inline pair(a,b)=(p=a*b;(p,fma(a,b,-p)))
@inline function accum(s,c,i,v)
    t=s[i]+v;c[i]+=abs(s[i])>=abs(v) ? (s[i]-t)+v : (v-t)+s[i];s[i]=t
end
function add_expansion!(xs,v)
    j=1
    for y0 in xs
        y=y0;if abs(v)<abs(y);v,y=y,v;end;h=v+y;l=y-(h-v)
        if l!=0;xs[j]=l;j+=1;end;v=h
    end
    resize!(xs,j-1);push!(xs,v)
end
function expansion_value(xs)
    s=c=0.
    for x in xs;t=s+x;c+=abs(s)>=abs(x) ? (s-t)+x : (x-t)+s;s=t;end
    v=s+c;iszero(v) ? 0. : v
end
function exact_dot(a,b,k,n,i,j)
    e=Float64[]
    for h=0:k-1;p,q=pair(a[i*k+h+1],b[h*n+j+1]);add_expansion!(e,p);add_expansion!(e,q);end
    expansion_value(e)
end
function tiled_matmul(a,b,m,k,n,tile=32)
    m=count(m,1,512);k=count(k,1,512);n=count(n,1,512);tile=count(tile,1,64)
    A=vector(a,m*k);B=vector(b,k*n);s=zeros(m*n);c=zeros(m*n);mass=zeros(m*n)
    for ii=0:tile:m-1,jj=0:tile:n-1,kk=0:tile:k-1,i=ii:min(ii+tile,m)-1,h=kk:min(kk+tile,k)-1
        av=A[i*k+h+1]
        for j=jj:min(jj+tile,n)-1
            o=i*n+j+1;p,e=pair(av,B[h*n+j+1]);accum(s,c,o,p);accum(s,c,o,e);mass[o]+=abs(p)
        end
    end
    recovered=0
    for o in eachindex(s)
        x=s[o]+c[o];if mass[o]>0&&abs(x)<=mass[o]*1e-8;x=exact_dot(A,B,k,n,(o-1)÷n,(o-1)%n);recovered+=1;end;s[o]=iszero(x) ? 0. : x
    end
    (values=s,rows=m,cols=n,products=m*k*n,recovered=recovered,mode="scalar",workers=1)
end
function input_vector(x)
    x isa AbstractVector||throw(ArgumentError("Expected vector"));count(length(x),1,1048576);vector(x,length(x))
end
function tree(x)
    len=nextpow(2,length(x));v=zeros(len);v[1:length(x)]=x;step=1
    while step<len
        for j=2*step:2*step:len;v[j]=v[j-step]+v[j];end;step*=2
    end;v
end
function deterministic_reduction(values)
    x=input_vector(values);v=tree(x);e=Float64[];sequential=0.
    for t in x;sequential+=t;add_expansion!(e,t);end
    (sequential=iszero(sequential) ? 0. : sequential,tree=iszero(v[end]) ? 0. : v[end],accurate=expansion_value(e),treeAdds=length(v)-1)
end
function deterministic_scan(values)
    x=input_vector(values);v=tree(x);len=length(v);v[end]=0.;step=len÷2
    while step>=1
        for j=2*step:2*step:len;t=v[j-step];v[j-step]=v[j];v[j]+=t;end;step÷=2
    end
    e=Float64[];accurate=Float64[];result=Float64[]
    for (i,t) in enumerate(x);z=v[i]+t;push!(result,iszero(z) ? 0. : z);add_expansion!(e,t);push!(accurate,expansion_value(e));end
    (tree=result,accurate=accurate,treeAdds=2*(len-1)+length(x))
end
end
