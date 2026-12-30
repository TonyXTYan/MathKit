"""Exact bounded CP1 chart and explicit line-bundle certificates."""
def integer(x,lo,hi):
    if type(x) is not int or not lo<=x<=hi:raise ValueError("bounded integer")
    return x
def cp1_chart_certificate(a,b,d,k):
    a=integer(a,-8,8);b=integer(b,-8,8);d=integer(d,1,8);k=integer(k,-4,4)
    N=a*a+b*b;Q=d*d;D=N+Q;D2=D*D;Q2=Q*Q
    metric=[Q2,D2];connection=[-k*b*d,k*a*d,D];curvature=[2*k*Q2,D2];cap=[k*N,D];complement=[k*Q,D]
    if cap[0]+complement[0]!=k*D:raise ArithmeticError("flux certificate")
    overlap=None
    if N:
        N2=N*N;A=Q*(b*b-a*a);B=2*Q*a*b
        point=[d*a,-d*b,N];derivative=[A,B,N2];jac=[Q2,N2];gm=[N2,D2]
        if A*A+B*B!=Q2*N2 or gm[0]*jac[0]*metric[1]!=metric[0]*gm[1]*jac[1]:raise ArithmeticError("metric covariance certificate")
        P=point[0]**2+point[1]**2
        if point[0]*N*d!=a*P or -point[1]*N*d!=b*P:raise ArithmeticError("chart inverse certificate")
        cm=[k*b*d,k*a*d,D];pull=[cm[0]*A+cm[1]*B,-cm[0]*B+cm[1]*A,D*N2]
        gauge=[-k*b*d,k*a*d,N];fm=[2*k*N2,D2]
        for i in range(2):
            if (connection[i]*N2-pull[i])*N!=gauge[i]*pull[2]:raise ArithmeticError("connection covariance certificate")
        if fm[0]*jac[0]*curvature[1]!=curvature[0]*fm[1]*jac[1]:raise ArithmeticError("curvature covariance certificate")
        overlap=dict(point=point,derivative=derivative,jacobianDet=jac,metric=gm,connection=cm,pulledConnection=pull,gaugeDifference=gauge,curvature=fm)
    return dict(metric=metric,connection=connection,curvature=curvature,capFlux=cap,complementFlux=complement,chernNumber=k,gaussianCurvature=4,overlap=overlap)
def cp1_clutching_certificate(k,samples,orientation):
    k=integer(k,-4,4);samples=integer(samples,3,32);orientation=integer(orientation,-1,1)
    if not orientation or 2*abs(k)>=samples:raise ValueError("orientation or aliased clutching sampling")
    phases=[orientation*k*j%samples for j in range(samples+1)];increments=[]
    for j in range(samples):
        raw=phases[j+1]-phases[j];delta=raw-samples if 2*raw>samples else raw+samples if 2*raw< -samples else raw
        if delta!=orientation*k:raise ArithmeticError("clutching lift certificate")
        increments.append(delta)
    net=sum(increments)
    if phases[0]!=phases[-1] or net!=orientation*k*samples:raise ArithmeticError("clutching closure")
    return dict(phases=phases,increments=increments,denominator=samples,degree=net//samples)
