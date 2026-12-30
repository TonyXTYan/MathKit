module DeltaScattering
export delta_pole, delta_scattering
valid(x)=x isa Integer && !(x isa Bool) && -10000<=x<=10000
function delta_pole(g,scale)
    valid(g) && valid(scale) && scale>0 || throw(ArgumentError("bad rational coupling"))
    g,scale=Int64(g),Int64(scale)
    g==0 && return nothing
    (;poleImag=[-g,2*scale],bound=g<0,boundEnergy=g<0 ? [-g*g,4*scale*scale] : nothing,boundNormSquared=g<0 ? [-g,2*scale] : nothing)
end
function delta_scattering(k,g,scale)
    all(valid,(k,g,scale)) && k>0 && scale>0 || throw(ArgumentError("bad rational scattering input"))
    k,g,scale=Int64(k),Int64(g),Int64(scale)
    h=2*k;d=h*h+g*g;r=[-g*g,-h*g,d];t=[h*h,-h*g,d]
    (;reflection=r,transmission=t,scattering=[[copy(r),copy(t)],[copy(t),copy(r)]],
      transfer=[[[h,-g,h],[0,-g,h]],[[0,g,h],[h,g,h]]],flux=[g*g,h*h,d],
      greenFree=[0,-scale,h],greenOrigin=[-g*scale,-h*scale,d],
      greenCorrection=[-h*g*scale,scale*g*g,h*d],pole=delta_pole(g,scale))
end
end
