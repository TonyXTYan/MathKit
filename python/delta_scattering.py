"""Exact bounded rational 1D delta interaction; complex triples (re,im,den)."""
def _valid(x): return type(x) is int and abs(x)<=10000

def delta_pole(g,scale):
    if not _valid(g) or not _valid(scale) or scale<=0: raise ValueError('bad rational coupling')
    if g==0: return None
    return dict(poleImag=[-g,2*scale],bound=g<0,boundEnergy=[-g*g,4*scale*scale] if g<0 else None,boundNormSquared=[-g,2*scale] if g<0 else None)

def delta_scattering(k,g,scale):
    if not all(_valid(x) for x in (k,g,scale)) or k<=0 or scale<=0: raise ValueError('bad rational scattering input')
    h=2*k;d=h*h+g*g;r=[-g*g,-h*g,d];t=[h*h,-h*g,d]
    return dict(reflection=r,transmission=t,scattering=[[r[:],t[:]],[t[:],r[:]]],
                transfer=[[[h,-g,h],[0,-g,h]],[[0,g,h],[h,g,h]]],
                flux=[g*g,h*h,d],greenFree=[0,-scale,h],greenOrigin=[-g*scale,-h*scale,d],
                greenCorrection=[-h*g*scale,scale*g*g,h*d],pole=delta_pole(g,scale))
