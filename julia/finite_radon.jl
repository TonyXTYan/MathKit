module FiniteRadon
export radon_forward,radon_adjoint,radon_slice,radon_reconstruct,radon_disk
intok(x,lo,hi)=x isa Integer && !(x isa Bool) && lo<=x<=hi
prime(p)=intok(p,2,7) && p in (2,3,5,7)
vecok(a,n,cap)=a isa Union{AbstractVector,Tuple} && length(a)==n && all(x->intok(x,-cap,cap),a)
function dirs(p,d)
    prime(p) && d isa Union{AbstractVector,Tuple} && 1<=length(d)<=Int(p)+1 && all(x->intok(x,0,Int(p)),d) && length(unique(d))==length(d) || throw(ArgumentError("bad finite Radon directions"))
    Int(p),Int[x for x in d]
end
bin(p,d,x,y)=d==p ? x : mod(y-d*x,p)
function radon_forward(p,image,directions)
    p,directions=dirs(p,directions)
    vecok(image,p*p,10000) || throw(ArgumentError("bad finite image"))
    image=Int64[x for x in image];out=Vector{Int64}[]
    for d in directions
        row=zeros(Int64,p)
        for i in 0:p*p-1;row[bin(p,d,i%p,i÷p)+1]+=image[i+1];end
        push!(out,row)
    end
    out
end
function radon_adjoint(p,rays,directions)
    p,directions=dirs(p,directions)
    rays isa Union{AbstractVector,Tuple} && length(rays)==length(directions) && all(r->vecok(r,p,1000000),rays) || throw(ArgumentError("bad finite projections"))
    rays=[Int64[x for x in r] for r in rays]
    [sum(rays[j][bin(p,d,i%p,i÷p)+1] for (j,d) in enumerate(directions)) for i in 0:p*p-1]
end
function radon_slice(p,image,direction,k)
    p,ds=dirs(p,(direction,));direction=ds[1]
    intok(k,0,p-1) || throw(ArgumentError("bad slice frequency"))
    k=Int(k);projection=radon_forward(p,image,[direction])[1];frequency=direction==p ? [k,0] : [mod(-k*direction,p),k]
    image=Int64[x for x in image];projectionBuckets=zeros(Int64,p);imageBuckets=zeros(Int64,p)
    for b in 0:p-1;projectionBuckets[mod(k*b,p)+1]+=projection[b+1];end
    for i in 0:p*p-1;imageBuckets[mod(frequency[1]*(i%p)+frequency[2]*(i÷p),p)+1]+=image[i+1];end
    (;frequency,projectionBuckets,imageBuckets)
end
function radon_reconstruct(p,rays,ridge=0)
    prime(p) && intok(ridge,0,100) || throw(ArgumentError("bad finite reconstruction"))
    p,ridge=Int(p),Int64(ridge);backprojection=radon_adjoint(p,rays,collect(0:p));a=p+ridge;n=p*p;total=sum(backprojection);denominator=a*(a+n)
    numerators=[(a+n)*v-total for v in backprojection];totalN=sum(numerators)
    normalResidual=[a*v+totalN-denominator*b for (v,b) in zip(numerators,backprojection)]
    (;numerators,denominator,normalResidual,backprojection)
end
function radon_disk(radius,offset,scale)
    intok(radius,1,10000) && intok(offset,-10000,10000) && intok(scale,1,10000) || throw(ArgumentError("bad uniform disk"))
    radius,offset,scale=Int64(radius),Int64(offset),Int64(scale);s=abs(offset);product=s>=radius ? 0 : (radius-s)*(radius+s)
    (;chordSquared=[4*product,scale*scale],chord=2*sqrt(Float64(product))/scale)
end
end
