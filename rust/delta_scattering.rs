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
#[cfg(test)] mod tests{
    use super::*;
    fn arr(s:&str)->Vec<i64>{s.split(',').map(|x|x.parse().unwrap()).collect()}
    fn triple(s:&str)->C{let a=arr(s);[a[0],a[1],a[2]]}
    fn pair(s:&str)->[i64;2]{let a=arr(s);[a[0],a[1]]}
    #[test]fn fixtures(){for line in include_str!("../tests/fixtures/delta-scattering.txt").lines(){
        let p=line.split('|').collect::<Vec<_>>();let r=triple(p[3]);let t=triple(p[4]);let m=arr(p[5]);let ps=p[10].split(';').collect::<Vec<_>>();
        let pole=if p[10]=="none"{None}else{Some(Pole{pole_imag:pair(ps[0]),bound:ps.len()==3,bound_energy:if ps.len()==3{Some(pair(ps[1]))}else{None},bound_norm_squared:if ps.len()==3{Some(pair(ps[2]))}else{None}})};
        assert_eq!(delta_scattering(p[0].parse().unwrap(),p[1].parse().unwrap(),p[2].parse().unwrap()).unwrap(),Scattering{reflection:r,transmission:t,scattering:[[r,t],[t,r]],transfer:[[[m[0],m[1],m[2]],[m[3],m[4],m[5]]],[[m[6],m[7],m[8]],[m[9],m[10],m[11]]]],flux:triple(p[6]),green_free:triple(p[7]),green_origin:triple(p[8]),green_correction:triple(p[9]),pole});
    }}
    #[test]fn guards(){
        for &(k,g,s) in &[(0,1,1),(-1,1,1),(1,0,0),(1,0,-1),(10001,0,1),(1,10001,1),(1,1,10001),(i64::MIN,1,1),(1,i64::MIN,1)]{assert!(delta_scattering(k,g,s).is_err());}
        assert!(delta_pole(i64::MIN,1).is_err());
        assert_eq!(delta_scattering(1,0,1).unwrap().green_correction,[0,0,8]);assert_eq!(delta_pole(0,1),Ok(None));
    }
}
