module HamiltonianMaps
export planar_poisson_bracket, canonical_shear_orbit, harmonic_step_certificate
function integer(x,lo,hi)
    x isa Integer && !(x isa Bool) && lo<=x<=hi || throw(ArgumentError("bounded integer"))
    Int64(x)
end
function poly(x)
    x isa AbstractVector && length(x)<=15 || throw(ArgumentError("polynomial size"))
    r=Dict{Tuple{Int64,Int64},Int64}()
    for t in x
        (t isa AbstractVector || t isa Tuple) && length(t)==3 || throw(ArgumentError("shape"))
        q=integer(t[1],0,4);p=integer(t[2],0,4);c=integer(t[3],-16,16)
        q+p<=4 || throw(ArgumentError("degree"))
        r[(q,p)]=get(r,(q,p),0)+c
    end
    r
end
function planar_poisson_bracket(f,g)
    a=poly(f);b=poly(g);h=Dict{Tuple{Int64,Int64},Int64}()
    for ((q,p),c) in a, ((u,v),d) in b
        z=c*d*(q*v-p*u)
        if z!=0
            key=(q+u-1,p+v-1);h[key]=get(h,key,0)+z
        end
    end
    [[q,p,h[(q,p)]] for (q,p) in sort(collect(keys(h));rev=true) if h[(q,p)]!=0]
end
function canonical_shear_orbit(q,p,k,steps)
    q=integer(q,-4,4);p=integer(p,-4,4);k=integer(k,-2,2);steps=integer(steps,0,8)
    bounded(x)=integer(x,-1000000,1000000)
    a,b,c,d=1,0,0,1;rows=[[q,p,a,b,c,d,2,1]]
    for _ in 1:steps
        t=2*k*q;oq,op=q,p
        p=bounded(p+k*q*q);q=bounded(q+p)
        a,b,c,d=map(bounded,((1+t)*a+c,(1+t)*b+d,t*a+c,t*b+d))
        det=a*d-b*c;tr=a*a+b*b+c*c+d*d
        det==1 && q-p==oq && p-k*(q-p)^2==op || error("canonical certificate")
        push!(rows,[q,p,a,b,c,d,tr,det])
    end
    tr=Float64(rows[end][7]);sigma=sqrt((tr+sqrt((tr-2)*(tr+2)))/2)
    (rows=rows,finiteTimeLogStretch=steps==0 ? nothing : log(sigma)/steps)
end
function harmonic_step_certificate(q,p,steps)
    q=integer(q,-4,4);p=integer(p,-4,4);steps=integer(steps,0,4)
    vq,vp,vd,eq,ep,ed=q,p,1,q,p,1;shadow=15*q*q+16*p*p;energy=q*q+p*p
    row(q,p,d)=[q,p,d,q*q+p*p,2*d*d,15*q*q+16*p*p]
    verlet=[row(q,p,1)];euler=[row(q,p,1)]
    for i in 1:steps
        vq,vp=28*vq+16*vp,-15*vq+28*vp;vd*=32
        eq,ep=2*eq+ep,-eq+2*ep;ed*=2
        v=row(vq,vp,vd);e=row(eq,ep,ed)
        v[6]==shadow*vd*vd && e[4]==energy*5^i || error("energy certificate")
        push!(verlet,v);push!(euler,e)
    end
    (verlet=verlet,euler=euler)
end
end
