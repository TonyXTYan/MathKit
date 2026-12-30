//! Exact rational point-interaction amplitudes, bounded integer inputs.
pub type C=[i64;3];
#[derive(Debug,PartialEq,Eq)]
pub struct Pole{pub pole_imag:[i64;2],pub bound:bool,pub bound_energy:Option<[i64;2]>,pub bound_norm_squared:Option<[i64;2]>}
#[derive(Debug,PartialEq,Eq)]
pub struct Scattering{pub reflection:C,pub transmission:C,pub scattering:[[C;2];2],pub transfer:[[C;2];2],pub flux:[i64;3],pub green_free:C,pub green_origin:C,pub green_correction:C,pub pole:Option<Pole>}
fn valid(x:i64)->bool{(-10000..=10000).contains(&x)}
pub fn delta_pole(g:i64,scale:i64)->Result<Option<Pole>,&'static str>{
    if !valid(g)||!valid(scale)||scale<=0{return Err("bad rational coupling")}
    if g==0{return Ok(None)}
    Ok(Some(Pole{pole_imag:[-g,2*scale],bound:g<0,bound_energy:if g<0{Some([-g*g,4*scale*scale])}else{None},bound_norm_squared:if g<0{Some([-g,2*scale])}else{None}}))
}
pub fn delta_scattering(k:i64,g:i64,scale:i64)->Result<Scattering,&'static str>{
    if !valid(k)||k<=0||!valid(g)||!valid(scale)||scale<=0{return Err("bad rational scattering input")}
    let h=2*k;let d=h*h+g*g;let r=[-g*g,-h*g,d];let t=[h*h,-h*g,d];
    Ok(Scattering{reflection:r,transmission:t,scattering:[[r,t],[t,r]],transfer:[[[h,-g,h],[0,-g,h]],[[0,g,h],[h,g,h]]],
        flux:[g*g,h*h,d],green_free:[0,-scale,h],green_origin:[-g*scale,-h*scale,d],green_correction:[-h*g*scale,scale*g*g,h*d],pole:delta_pole(g,scale)?})
}
