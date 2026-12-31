module EuclideanFBP
include("radix2_fft.jl")
using .Radix2FFT
export disk_parallel_sinogram,ramp_filtered_projection,parallel_filtered_backprojection
const PI=Float64(pi);const EPS=eps(Float64)
seq(x)=x isa AbstractVector || x isa Tuple
function bounded(x,a,b)
    x isa Integer&&!(x isa Bool)&&a<=x<=b||throw(ArgumentError("bounded integer"))
    Int(x)
end
function finite_real(x,a,b)
    (x isa Integer||x isa Union{Float16,Float32,Float64})&&!(x isa Bool)&&a<=x<=b||throw(ArgumentError("bounded finite real"))
    y=Float64(x);isfinite(y)&&a<=y<=b||throw(ArgumentError("bounded finite real"));y
end
function detector_count(n)
    n=bounded(n,8,256);ispow2(n)||throw(ArgumentError("detector power of two"));n
end
function sample(x)
    x=finite_real(x,-1e60,1e60);x!=0&&abs(x)<1e-100&&throw(ArgumentError("sample under-resolution"));x
end
function csum(xs)
    s=0.;c=0.
    for v in xs;t=s+v;c+=abs(s)>=abs(v) ? (s-t)+v : (v-t)+s;s=t;end
    s+c
end
function geometry(n,m,h,span)
    n=detector_count(n);m=bounded(m,2,128);h=finite_real(h,1e-3,1e3);span=finite_real(span,PI/16,PI)
    spacing=2h/n;step=span/m;detectors=[(j-(n-1)/2)*spacing for j in 0:n-1];angles=[(j+.5)*step for j in 0:m-1]
    cs=[span==PI&&2j+1==m ? 0. : cos(angles[j+1]) for j in 0:m-1];ss=[span==PI&&2j+1==m ? 1. : sin(angles[j+1]) for j in 0:m-1]
    (;n,m,h,span,spacing,step,detectors,angles,cs,ss)
end
function checked_disks(ds,h)
    seq(ds)&&length(ds)<=16||throw(ArgumentError("at most 16 disks"))
    out=NTuple{4,Float64}[]
    for q in ds
        seq(q)&&length(q)==4||throw(ArgumentError("disk quadruple"))
        x,y,r,a=finite_real(q[1],-h,h),finite_real(q[2],-h,h),finite_real(q[3],h/1024,h),finite_real(q[4],-1e50,1e50)
        hypot(x,y)+r<=0.8*h||throw(ArgumentError("disk outside bounded field"))
        a!=0&&abs(a)<1e-50&&throw(ArgumentError("disk amplitude under-resolution"))
        push!(out,(x,y,r,a))
    end
    out
end
function disk_parallel_sinogram(disks,detectors,angles,half_range,angle_span=PI)
    g=geometry(detectors,angles,half_range,angle_span);ds=checked_disks(disks,g.h);near=0;projections=Vector{Float64}[]
    for (c,s) in zip(g.cs,g.ss)
        row=Float64[]
        for t in g.detectors
            terms=Float64[]
            for (x,y,r,a) in ds
                d=abs(csum((t,-x*c,-y*s)));gap=r-d;abs(gap)<=64EPS*g.h&&(near+=1)
                push!(terms,gap<=0 ? 0. : 2a*sqrt(gap*(r+d)))
            end
            push!(row,sample(csum(terms)))
        end
        push!(projections,row)
    end
    (;projections,detectors=g.detectors,angles=g.angles,detectorSpacing=g.spacing,angleStep=g.step,angleSpan=g.span,fullAngle=g.span==PI,nearTangentCount=near)
end
function filter_args(h,filter,padding)
    h=finite_real(h,1e-3,1e3);filter in ("ramp","hann")||throw(ArgumentError("ramp or hann"));padding=bounded(padding,2,4);padding in (2,4)||throw(ArgumentError("padding 2 or 4"));h,padding
end
function ramp_filtered_projection(row,half_range,filter="ramp",padding=2)
    seq(row)||throw(ArgumentError("projection row"));n=detector_count(length(row));h,padding=filter_args(half_range,filter,padding);r=[sample(x) for x in row];p=n*padding;spacing=2h/n;maxFrequency=1/(2spacing)
    padded=[(i<=n ? r[i] : 0.,0.) for i in 1:p];spectrum=radix2_fft(padded)
    frequencyWeights=[let b=min(k,p-k);ramp=b/(p*spacing);filter=="hann" ? ramp*(b==p÷2 ? 0. : 0.5*(1+cos(2PI*b/p))) : ramp end for k in 0:p-1]
    inverse=radix2_fft([(v[1]*w,v[2]*w) for (v,w) in zip(spectrum,frequencyWeights)],true)
    filtered=[v[1] for v in inverse[1:n]];maxImaginary=maximum(v->abs(v[2]),inverse);roundoffIndicator=128EPS*(1+log2(p))*maximum(abs,r)*maxFrequency*sqrt(p)
    isfinite(maxImaginary)&&maxImaginary<=roundoffIndicator&&all(isfinite,filtered)||throw(ArgumentError("filter residue unresolved"))
    (;filtered,fftLength=p,detectorSpacing=spacing,maxFrequency,frequencyWeights,maxImaginary,roundoffIndicator)
end
function interp(r,u)
    n=length(r);0<=u<=n-1||throw(ArgumentError("pixel outside sampled detector interval"));u==n-1&&return last(r)
    j=floor(Int,u);f=u-j;(1-f)*r[j+1]+f*r[j+2]
end
function parallel_filtered_backprojection(projections,half_range,image_size,image_half_extent,angle_span=PI,filter="ramp",padding=2)
    seq(projections)&&!isempty(projections)&&seq(first(projections))||throw(ArgumentError("sinogram shape"))
    g=geometry(length(first(projections)),length(projections),half_range,angle_span);n=bounded(image_size,8,128);extent=finite_real(image_half_extent,g.h/1024,g.h)
    extent*(1-1/n)*sqrt(2)<=last(g.detectors)*(1-64EPS)||throw(ArgumentError("image grid outside sampled field"))
    rs=map(projections) do row
        seq(row)&&length(row)==g.n||throw(ArgumentError("rectangular sinogram"));ramp_filtered_projection(row,g.h,filter,padding)
    end
    grid=[(j-(n-1)/2)*(2extent/n) for j in 0:n-1]
    image=[[g.step*csum(interp(r.filtered,csum((x*c,y*s))/g.spacing+(g.n-1)/2) for (r,c,s) in zip(rs,g.cs,g.ss)) for x in grid] for y in grid]
    roundoffIndicator=g.step*csum(r.roundoffIndicator+128EPS*g.n*maximum(abs,r.filtered) for r in rs);maxImaginary=maximum(r->r.maxImaginary,rs)
    isfinite(roundoffIndicator)&&all(row->all(isfinite,row),image)||throw(ArgumentError("reconstruction unresolved"))
    (;image,grid,filteredProjections=[r.filtered for r in rs],detectors=g.detectors,angles=g.angles,angleSpan=g.span,angleStep=g.step,fullAngle=g.span==PI,detectorSpacing=g.spacing,fftLength=first(rs).fftLength,filter,padding=Int(padding),maxImaginary,roundoffIndicator,relativeResolved=[[abs(v)>1024roundoffIndicator for v in row] for row in image])
end
end
