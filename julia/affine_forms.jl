module AffineForms
export affine_chart_geometry, affine_chart_transition, affine_exterior_forms
function checked(a,n)
    a isa AbstractVector && length(a)==n || throw(ArgumentError("shape"))
    all(x->x isa Integer && !(x isa Bool) && -16<=x<=16,a) || throw(ArgumentError("bounded integer"))
    Int64[x for x in a]
end
det2(j)=j[1]*j[4]-j[2]*j[3]
adj(j)=[j[4],-j[2],-j[3],j[1]]
tr(j)=j[[1,3,2,4]]
dot2(a,b)=sum(a.*b)
mv(j,v)=[dot2(j[1:2],v),dot2(j[3:4],v)]
function mm(j,k)
    a,b=mv(j,k[[1,3]]);c,d=mv(j,k[[2,4]]);[a,c,b,d]
end
function chart(a)
    j=checked(a,4); det2(j)!=0 || throw(ArgumentError("singular chart"));j
end
rat(n,d=1)=begin v=n//d;denominator(v)==1 ? string(numerator(v)) : string(numerator(v),"/",denominator(v)) end
function affine_chart_geometry(matrix,offset,point,vector,covector)
    j=chart(matrix);b,t,v,c=(checked(x,2) for x in (offset,point,vector,covector));d=det2(j)
    x=mv(j,t)+b;V=mv(j,v);C=mv(tr(j),c);G=mm(tr(j),j)
    (;determinant=d,orientation=sign(d),image=x,inverse=rat.(adj(j),d),inverseOffset=rat.(-mv(adj(j),b),d),pushforward=V,pullback=C,metric=G,ambientPairing=dot2(c,V),chartPairing=dot2(C,v),ambientNormSquared=dot2(V,V),chartNormSquared=dot2(v,mv(G,v)),metricDeterminant=det2(G))
end
function affine_chart_transition(matrixA,offsetA,matrixB,offsetB)
    A=chart(matrixA);a=checked(offsetA,2);B=chart(matrixB);b=checked(offsetB,2);d=det2(B);L=adj(B)
    (;linear=rat.(mm(L,A),d),offset=rat.(mv(L,a-b),d),determinant=rat(det2(A),d))
end
polynomial(a,b)=[a[1]*b[1],a[1]*b[2]+a[2]*b[1],a[1]*b[3]+a[3]*b[1],a[2]*b[2],a[2]*b[3]+a[3]*b[2],a[3]*b[3]]
wedge(a,b)=polynomial(a[1:3],b[4:6])-polynomial(a[4:6],b[1:3])
derivative(a)=a[5]-a[3]
function pull(j,b,a)
    U=[a[1]+a[2]*b[1]+a[3]*b[2],a[2]*j[1]+a[3]*j[3],a[2]*j[2]+a[3]*j[4]]
    V=[a[4]+a[5]*b[1]+a[6]*b[2],a[5]*j[1]+a[6]*j[3],a[5]*j[2]+a[6]*j[4]]
    vcat(j[1]*U+j[3]*V,j[2]*U+j[4]*V)
end
function substitute(j,b,w)
    X=[b[1],j[1],j[2]];Y=[b[2],j[3],j[4]]
    terms=([1,0,0,0,0,0],vcat(X,[0,0,0]),vcat(Y,[0,0,0]),polynomial(X,X),polynomial(X,Y),polynomial(Y,Y))
    sum(w[i]*terms[i] for i in 1:6)
end
function boundary(j,b,a)
    vs=[mv(j,v)+b for v in ([0,0],[1,0],[1,1],[0,1])]
    sum(begin x=vs[i];y=vs[mod1(i+1,4)];delta=y-x;X=x+y
        delta[1]*(2*a[1]+a[2]*X[1]+a[3]*X[2])+delta[2]*(2*a[4]+a[5]*X[1]+a[6]*X[2])
    end for i in 1:4)
end
function affine_exterior_forms(matrix,offset,first,second)
    j=chart(matrix);b=checked(offset,2);a=checked(first,6);c=checked(second,6);d=det2(j)
    A=pull(j,b,a);C=pull(j,b,c);w=wedge(a,c)
    (;wedge=w,firstPullback=A,secondPullback=C,pullbackWedge=d*substitute(j,b,w),wedgeAfter=wedge(A,C),derivative=derivative(a),derivativeAfter=derivative(A),pullbackDerivative=d*derivative(a),boundaryIntegral=rat(boundary(j,b,a),2),areaIntegral=rat(d*derivative(a)))
end
end
