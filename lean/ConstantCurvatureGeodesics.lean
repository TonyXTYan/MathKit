import Std

namespace ConstantCurvatureGeodesics
/-- Exact rational embedding algebra; trigonometric identities are hypotheses. -/
structure Vec where
  x : Rat
  y : Rat
  z : Rat
  deriving DecidableEq, Repr

def lin (a : Rat) (u : Vec) (b : Rat) (v : Vec) : Vec :=
  ⟨a*u.x+b*v.x,a*u.y+b*v.y,a*u.z+b*v.z⟩

def dot (s : Rat) (u v : Vec) : Rat := s*u.x*v.x+u.y*v.y+u.z*v.z

theorem dot_symm (s : Rat) (u v : Vec) : dot s u v = dot s v u := by
  cases u;cases v;simp [dot];grind

theorem dot_lin_left (s a b : Rat) (u v w : Vec) :
    dot s (lin a u b v) w = a*dot s u w + b*dot s v w := by
  cases u;cases v;cases w;simp [dot,lin];grind

theorem dot_lin_right (s a b : Rat) (u v w : Vec) :
    dot s w (lin a u b v) = a*dot s w u + b*dot s w v := by
  rw [dot_symm s w _,dot_lin_left,dot_symm s u w,dot_symm s v w]

theorem lin_compose (a b c d : Rat) (u v : Vec) :
    lin a (lin c u d v) b (lin (-d) u c v) =
      lin (a*c-b*d) u (a*d+b*c) v := by
  cases u;cases v;simp [lin];constructor <;> grind

def position (p h : Vec) (c t : Rat) : Vec := lin c p t h
def tangent (s : Rat) (p h : Vec) (c t : Rat) : Vec := lin (-s*t) p c h
def parallel (h w : Vec) (cb sb : Rat) : Vec := lin cb h sb w

theorem position_norm (s c t : Rat) (p h : Vec)
    (hs : s*s=1) (hp : dot s p p=s) (hh : dot s h h=1)
    (hph : dot s p h=0) (id : c*c+s*t*t=1) :
    dot s (position p h c t) (position p h c t)=s := by
  have hhp : dot s h p=0 := by rw [dot_symm];exact hph
  simp only [position,dot_lin_left,dot_lin_right,hp,hh,hph,hhp]
  grind

theorem tangent_norm (s c t : Rat) (p h : Vec)
    (hs : s*s=1) (hp : dot s p p=s) (hh : dot s h h=1)
    (hph : dot s p h=0) (id : c*c+s*t*t=1) :
    dot s (tangent s p h c t) (tangent s p h c t)=1 := by
  have hhp : dot s h p=0 := by rw [dot_symm];exact hph
  simp only [tangent,dot_lin_left,dot_lin_right,hp,hh,hph,hhp]
  grind

theorem position_tangent (s c t : Rat) (p h : Vec)
    (hs : s*s=1) (hp : dot s p p=s) (hh : dot s h h=1) (hph : dot s p h=0) :
    dot s (position p h c t) (tangent s p h c t)=0 := by
  have hhp : dot s h p=0 := by rw [dot_symm];exact hph
  simp only [position,tangent,dot_lin_left,dot_lin_right,hp,hh,hph,hhp]
  grind

theorem position_transverse (s c t : Rat) (p h w : Vec)
    (hpw : dot s p w=0) (hhw : dot s h w=0) :
    dot s (position p h c t) w=0 := by
  simp [position,dot_lin_left,hpw,hhw];grind

theorem tangent_transverse (s c t : Rat) (p h w : Vec)
    (hpw : dot s p w=0) (hhw : dot s h w=0) :
    dot s (tangent s p h c t) w=0 := by
  simp [tangent,dot_lin_left,hpw,hhw];grind

theorem parallel_norm (s cb sb : Rat) (h w : Vec)
    (hh : dot s h h=1) (hw : dot s w w=1) (hhw : dot s h w=0)
    (id : cb*cb+sb*sb=1) :
    dot s (parallel h w cb sb) (parallel h w cb sb)=1 := by
  have hwh : dot s w h=0 := by rw [dot_symm];exact hhw
  simp only [parallel,dot_lin_left,dot_lin_right,hh,hw,hhw,hwh]
  grind

theorem parallel_along (s cb sb : Rat) (h w : Vec)
    (hh : dot s h h=1) (hhw : dot s h w=0) :
    dot s (parallel h w cb sb) h=cb := by
  have hwh : dot s w h=0 := by rw [dot_symm];exact hhw
  simp [parallel,dot_lin_left,hh,hwh];grind

theorem parallel_across (s cb sb : Rat) (h w : Vec)
    (hw : dot s w w=1) (hhw : dot s h w=0) :
    dot s (parallel h w cb sb) w=sb := by
  simp [parallel,dot_lin_left,hw,hhw];grind

theorem parallel_tangent (s cb sb : Rat) (p h w : Vec)
    (hph : dot s p h=0) (hpw : dot s p w=0) :
    dot s p (parallel h w cb sb)=0 := by
  simp [parallel,dot_lin_right,hph,hpw];grind

/-- A derivative is normal if it is a scalar multiple of the position;
    the smooth derivative assumptions are external to this algebra. -/
def normalDerivative (p derivative : Vec) (factor : Rat) : Prop :=
  derivative = lin factor p 0 p

theorem normalDerivative_no_tangent (s factor : Rat) (p derivative w : Vec)
    (hd : normalDerivative p derivative factor) (hpw : dot s p w=0) :
    dot s derivative w=0 := by
  rw [normalDerivative] at hd
  rw [hd,dot_lin_left,hpw]
  grind

/-- Tangent projected acceleration vanishes for the analytic normal derivative.
    Conditional on the path derivative h'=-s*p. -/
theorem geodesic_accel_tangential_zero (s : Rat) (p h w : Vec)
    (hph : dot s p h=0) (hpw : dot s p w=0) :
    dot s (lin (-s) p 0 p) h=0 ∧ dot s (lin (-s) p 0 p) w=0 := by
  constructor
  · exact normalDerivative_no_tangent s (-s) p _ h rfl hph
  · exact normalDerivative_no_tangent s (-s) p _ w rfl hpw

/-- Parallel derivative cb*h' with constant cb/sb and transverse w.
    No tangential derivative when h'=-s*p. -/
theorem transport_derivative_normal (s cb : Rat) (p : Vec) :
    normalDerivative p (lin (-s*cb) p 0 p) (-s*cb) := rfl

def sphereFrame (sl cl sp cp : Rat) : Vec × Vec × Vec :=
  (⟨cl*cp,cl*sp,sl⟩,⟨-sl*cp,-sl*sp,cl⟩,⟨-sp,cp,0⟩)

def hyperFrame (sr cr sp cp : Rat) : Vec × Vec × Vec :=
  (⟨cr,sr*cp,sr*sp⟩,⟨sr,cr*cp,cr*sp⟩,⟨0,-sp,cp⟩)

def frame (s : Rat) (f : Vec × Vec × Vec) : Prop :=
  dot s f.1 f.1 = s ∧ dot s f.2.1 f.2.1 = 1 ∧ dot s f.2.2 f.2.2 = 1 ∧
  dot s f.1 f.2.1 = 0 ∧ dot s f.1 f.2.2 = 0 ∧ dot s f.2.1 f.2.2 = 0

theorem sphereFrame_orthonormal (sl cl sp cp : Rat)
    (hl : sl*sl+cl*cl=1) (hp : sp*sp+cp*cp=1) :
    frame 1 (sphereFrame sl cl sp cp) := by
  simp [frame,sphereFrame,dot]
  grind

theorem hyperFrame_orthonormal (sr cr sp cp : Rat)
    (hr : cr*cr-sr*sr=1) (hp : sp*sp+cp*cp=1) :
    frame (-1) (hyperFrame sr cr sp cp) := by
  simp [frame,hyperFrame,dot]
  grind

theorem heading_frame (s sh ch : Rat) (p n e : Vec)
    (hf : frame s (p,n,e)) (hh : sh*sh+ch*ch=1) :
    frame s (p,lin ch n sh e,lin (-sh) n ch e) := by
  rcases hf with ⟨hp,hn,he,hpn,hpe,hne⟩
  have hen : dot s e n=0 := by rw [dot_symm];exact hne
  simp only [frame,dot_lin_left,dot_lin_right,hp,hn,he,hpn,hpe,hne,hen]
  grind

/-- Algebra of the stable rho±arc meridional formulas, conditional on the
    hyperbolic addition and half-angle identities. -/
theorem meridional_correction (sr cr sa ca sf delta ch cs ss : Rat)
    (hs : sf*sf=1) (hch : ch=sf*(1-delta))
    (hcs : cs=cr*ca+sf*sr*sa) (hss : ss=sr*ca+sf*cr*sa) :
    cs-sf*delta*sr*sa = cr*ca+ch*sr*sa ∧
    ss-sf*delta*cr*sa = sr*ca+ch*cr*sa ∧
    sf*ss-sf*delta*sr*ca = cr*sa+ch*sr*ca ∧
    sf*cs-sf*delta*cr*ca = sr*sa+ch*cr*ca := by
  grind

def curvature (s r : Rat) : Rat := s/(r*r)

theorem curvature_negate (s r : Rat) : curvature (-s) r = -curvature s r := by
  simp [curvature];grind

example : position ⟨1,0,0⟩ ⟨0,0,1⟩ 0 1 = ⟨0,0,1⟩ := by decide +kernel
example : tangent 1 ⟨1,0,0⟩ ⟨0,0,1⟩ 0 1 = ⟨-1,0,0⟩ := by decide +kernel
example : dot (-1) (position ⟨1,0,0⟩ ⟨0,1,0⟩ (5/3) (4/3))
    (position ⟨1,0,0⟩ ⟨0,1,0⟩ (5/3) (4/3)) = -1 := by decide +kernel
end ConstantCurvatureGeodesics
