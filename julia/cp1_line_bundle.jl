module CP1LineBundle
export cp1_chart_certificate,cp1_clutching_certificate
function integer(x,lo,hi)
    x isa Integer && !(x isa Bool) && lo<=x<=hi || throw(ArgumentError("bounded integer"))
    Int64(x)
end
function cp1_chart_certificate(a,b,d,k)
    a=integer(a,-8,8);b=integer(b,-8,8);d=integer(d,1,8);k=integer(k,-4,4)
    N=a*a+b*b;Q=d*d;D=N+Q;D2=D*D;Q2=Q*Q
    metric=[Q2,D2];connection=[-k*b*d,k*a*d,D];curvature=[2*k*Q2,D2];cap=[k*N,D];complement=[k*Q,D]
    cap[1]+complement[1]==k*D||error("flux certificate")
    overlap=nothing
    if N!=0
        N2=N*N;A=Q*(b*b-a*a);B=2*Q*a*b
        point=[d*a,-d*b,N];derivative=[A,B,N2];jac=[Q2,N2];gm=[N2,D2]
        A*A+B*B==Q2*N2 && gm[1]*jac[1]*metric[2]==metric[1]*gm[2]*jac[2]||error("metric covariance certificate")
        P=point[1]^2+point[2]^2
        point[1]*N*d==a*P && -point[2]*N*d==b*P||error("chart inverse certificate")
        cm=[k*b*d,k*a*d,D];pull=[cm[1]*A+cm[2]*B,-cm[1]*B+cm[2]*A,D*N2];gauge=[-k*b*d,k*a*d,N];fm=[2*k*N2,D2]
        for i in 1:2
            (connection[i]*N2-pull[i])*N==gauge[i]*pull[3]||error("connection covariance certificate")
        end
        fm[1]*jac[1]*curvature[2]==curvature[1]*fm[2]*jac[2]||error("curvature covariance certificate")
        overlap=(point=point,derivative=derivative,jacobianDet=jac,metric=gm,connection=cm,pulledConnection=pull,gaugeDifference=gauge,curvature=fm)
    end
    (metric=metric,connection=connection,curvature=curvature,capFlux=cap,complementFlux=complement,chernNumber=k,gaussianCurvature=4,overlap=overlap)
end
function cp1_clutching_certificate(k,samples,orientation)
    k=integer(k,-4,4);samples=integer(samples,3,32);orientation=integer(orientation,-1,1)
    orientation!=0&&2*abs(k)<samples||throw(ArgumentError("orientation or aliased clutching sampling"))
    phases=[mod(orientation*k*j,samples) for j in 0:samples];increments=Int64[]
    for j in 1:samples
        raw=phases[j+1]-phases[j];delta=2*raw>samples ? raw-samples : 2*raw < -samples ? raw+samples : raw
        delta==orientation*k||error("clutching lift certificate");push!(increments,delta)
    end
    net=sum(increments)
    phases[1]==phases[end]&&net==orientation*k*samples||error("clutching closure")
    (phases=phases,increments=increments,denominator=samples,degree=div(net,samples))
end
end
