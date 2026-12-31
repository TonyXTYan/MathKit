module MorseHeight
export sphere_height,torus_height
const LIM=10000
function bounded(x,lo,hi)
    x isa Integer&&!(x isa Bool)&&lo<=x<=hi||throw(ArgumentError("bounded integer"))
    Int64(x)
end
function vector(a)
    (a isa AbstractVector||a isa Tuple)&&length(a)==3||throw(ArgumentError("three-coordinate direction required"))
    [bounded(x,-LIM,LIM) for x in a]
end
function point(id,p,h,signs,diag)
    index=count(<(0),signs)
    (id=id,position=p,height=h,hessianSigns=signs,hessianDiagonal=diag,index=index,localDegree=isodd(index) ? -1 : 1)
end
function isolated(surface,points,levels;extra=(;))
    merge((surface=surface,kind="isolated",morse=true,criticalPoints=points,criticalCircles=[],levels=levels,indexSignSum=sum(p.localDegree for p in points)),extra)
end
constant(surface)=(surface=surface,kind="constant",morse=false,criticalPoints=[],criticalCircles=[],levels=[],indexSignSum=nothing)
function sphere_height(direction)
    a,b,c=vector(direction);S2=a*a+b*b+c*c
    S2==0&&return constant("sphere")
    S=sqrt(Float64(S2));p=[a/S,b/S,c/S]
    isolated("sphere",[point("min",[x==0 ? 0.0 : -x for x in p],-S,[1,1],[S,S]),point("max",p,S,[-1,-1],[-S,-S])],[["min"],["max"]])
end
function torus_height(R,r,direction)
    R=bounded(R,2,LIM);r=bounded(r,1,R-1);a,b,c=vector(direction);A2=a*a+b*b;S2=A2+c*c
    S2==0&&return constant("torus")
    if A2==0
        z=r*sign(c);h=r*abs(c)
        return (surface="torus",kind="criticalCircles",morse=false,criticalPoints=[],criticalCircles=[
                (id="min-circle",center=[0,0,-z],radius=R,height=-h,transverseHessian=h,transverseIndex=0),
                (id="max-circle",center=[0,0,z],radius=R,height=h,transverseHessian=-h,transverseIndex=1)],levels=[["min-circle"],["max-circle"]],indexSignSum=nothing)
    end
    A=sqrt(Float64(A2));S=sqrt(Float64(S2));AR=R*A;rS=r*S;diff=Int128(R)^2*A2-Int128(r)^2*S2;saddle=Float64(diff)/(AR+rS)
    function make(side,alignment,id,height)
        cv=alignment*side*A/S;sv=alignment*c/S;rad=R+r*cv
        point(id,[side*rad*a/A,side*rad*b/A,r*sv],height,[-side,-alignment],[-side*A*rad,-alignment*rS])
    end
    pts=[make(-1,-1,"min",-(AR+rS)),make(1,-1,"saddle-plus",saddle),make(-1,1,"saddle-minus",saddle==0 ? 0.0 : -saddle),make(1,1,"max",AR+rS)]
    mid=diff==0 ? [["saddle-plus","saddle-minus"]] : diff>0 ? [["saddle-minus"],["saddle-plus"]] : [["saddle-plus"],["saddle-minus"]]
    isolated("torus",pts,vcat([["min"]],mid,[["max"]]);extra=(saddleSquaredDifference=string(diff),))
end
end
