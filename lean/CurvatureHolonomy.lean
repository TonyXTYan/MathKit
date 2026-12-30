import Std
namespace MathKit.CurvatureHolonomy
open Lean.Grind

/- Actual rational model for g=dx²+f² dy² with f>0. -/
structure Warp where
  a : Rat
  b : Rat
  c : Rat
  deriving DecidableEq, Repr
def value (f : Warp) (x : Rat) := f.a+f.b*x+f.c*x*x
def prime (f : Warp) (x : Rat) := f.b+2*f.c*x
def second (f : Warp) := 2*f.c
def scaledValue (f : Warp) (x s : Rat) := f.a*s*s+f.b*x*s+f.c*x*x
def scaledPrime (f : Warp) (x s : Rat) := f.b*s+2*f.c*x

theorem warp_scaled (f : Warp) (x s : Rat) (hs : s≠0) :
    value f (x/s)=scaledValue f x s/(s*s) := by
  cases f; simp [value,scaledValue];grind

theorem prime_scaled (f : Warp) (x s : Rat) (hs : s≠0) :
    prime f (x/s)=scaledPrime f x s/s := by
  cases f;simp [prime,scaledPrime];grind

/- Exact positivity guard across a closed x interval; no endpoint-only
   assumption for an upward parabola with internal vertex. -/
theorem convex_positive (f : Warp) (x : Rat) (hc : 0<f.c) (h : 0<4*f.c*f.a-f.b*f.b) : 0<value f x := by
  have hsq' : 0≤(2*f.c*x+f.b)*(2*f.c*x+f.b) := by
    by_cases hh : 0≤2*f.c*x+f.b
    · exact Rat.mul_nonneg hh hh
    · have hh' : 0≤ -(2*f.c*x+f.b) := by grind
      have hr := Rat.mul_nonneg hh' hh'
      grind
  by_cases hn : 0<value f x
  · exact hn
  · exfalso
    have h' : 0≤4*f.c := by grind
    have hr := Rat.mul_nonneg h' (show 0≤ -value f x by grind)
    unfold value at *
    grind
theorem positive_vertex_left (f : Warp) (lo x : Rat) (hc : 0≤f.c) (hlo : lo≤x)
    (hv : -f.b≤2*f.c*lo) (h : 0<value f lo) : 0<value f x := by
  have ha := Rat.mul_nonneg hc (show 0≤x-lo by grind)
  have hb := Rat.mul_nonneg (show 0≤x-lo by grind) (show 0≤f.b+f.c*(x+lo) by grind)
  unfold value at *;grind
theorem positive_vertex_right (f : Warp) (hi x : Rat) (hc : 0≤f.c) (hhi : x≤hi)
    (hv : 2*f.c*hi≤ -f.b) (h : 0<value f hi) : 0<value f x := by
  have ha := Rat.mul_nonneg hc (show 0≤hi-x by grind)
  have hb := Rat.mul_nonneg (show 0≤hi-x by grind) (show 0≤ -(f.b+f.c*(x+hi)) by grind)
  unfold value at *;grind
theorem concave_positive (f : Warp) (lo hi x : Rat) (hc : f.c≤0) (hl : lo≤x) (hh : x≤hi)
    (hla : 0<value f lo) (hha : 0<value f hi) : 0<value f x := by
  by_cases he : lo=hi
  · have he' : x=lo := by grind
    simpa only [he'] using hla
  · have hwidth : 0<hi-lo := by grind
    have hd := Rat.mul_nonneg (show 0≤x-lo by grind) (show 0≤hi-x by grind)
    have he2 := Rat.mul_nonneg (show 0≤ -f.c by grind) hd
    by_cases hn : 0<value f x
    · exact hn
    · exfalso
      have hz := Rat.mul_nonneg (show 0≤hi-lo by grind) (show 0≤ -value f x by grind)
      have h1 := Rat.mul_nonneg (show 0≤hi-x by grind) (show 0≤value f lo by grind)
      have h2 := Rat.mul_nonneg (show 0≤x-lo by grind) (show 0≤value f hi by grind)
      by_cases hx : x=lo
      · rw [hx] at hn;grind
      · have h3 := Rat.mul_pos (show 0<x-lo by grind) hha
        have h4 := Rat.mul_nonneg (show 0≤hi-lo by grind) he2
        unfold value at *
        grind

theorem warp_guard_sound (f : Warp) (lo hi x : Rat) (hl : lo≤x) (hh : x≤hi)
    (hla : 0<value f lo) (hha : 0<value f hi)
    (hv : 0<f.c → 2*f.c*lo≤ -f.b → -f.b≤2*f.c*hi → 0<4*f.c*f.a-f.b*f.b) :
    0<value f x := by
  by_cases hc : f.c≤0
  · exact concave_positive f lo hi x hc hl hh hla hha
  · have hc' : 0<f.c := by grind
    by_cases hL : -f.b≤2*f.c*lo
    · exact positive_vertex_left f lo x (by grind) hl hL hla
    · by_cases hR : 2*f.c*hi≤ -f.b
      · exact positive_vertex_right f hi x (by grind) hh hR hha
      · exact convex_positive f x hc' (hv hc' (by grind) (by grind))

/- The guard operates on integer numerator coordinates and exact s>0.
   Applying the unscaled guard to the scaled polynomial maps the tested
   inequalities to the physical warp at every intermediate point. -/
theorem scaled_guard_sound (f : Warp) (lo hi x s : Rat) (hs : 0<s)
    (hl : lo≤x) (hh : x≤hi) (hla : 0<scaledValue f lo s) (hha : 0<scaledValue f hi s)
    (hv : 0<f.c → 2*f.c*lo≤ -f.b*s → -f.b*s≤2*f.c*hi → 0<4*f.c*f.a-f.b*f.b) :
    0<value f (x/s) := by
  let ff : Warp := ⟨f.a*s*s,f.b*s,f.c⟩
  have he (t : Rat) : value ff t=scaledValue f t s := by
    simp [ff,value,scaledValue];grind
  have H : 0<value ff x := by
    apply warp_guard_sound ff lo hi x hl hh
    · rw [he];exact hla
    · rw [he];exact hha
    · intro hc hL hR
      dsimp [ff] at *
      have h0 := hv hc (by grind) (by grind)
      have hp := Rat.mul_pos (Rat.mul_pos hs hs) h0
      grind
  rw [he] at H
  rw [warp_scaled f x s (by grind)]
  exact Rat.mul_pos H (Rat.inv_pos.mpr (Rat.mul_pos hs hs))

def gammaXYY (w d : Rat) := -w*d
def gammaYXY (w d : Rat) := d/w
def gaussian (w e : Rat) := -e/w
def riemannXYXY (w e : Rat) := -e*w

theorem metric_compat_yy (w d : Rat) (hw : w≠0) :
    2*w*d=2*(w*w)*gammaYXY w d := by
  unfold gammaYXY;grind

theorem metric_compat_xy (w d : Rat) (hw : w≠0) :
    gammaXYY w d+w*w*gammaYXY w d=0 := by
  unfold gammaXYY gammaYXY;grind

/- The derivatives of the two nonzero connection coefficients computed
   from a scalar quadratic warp and its first/second derivatives. -/
def gammaXYYPrime (w d e : Rat) := -(d*d+w*e)
def gammaYXYPrime (w d e : Rat) := (e*w-d*d)/(w*w)
theorem curvature_from_connection (w d e : Rat) (hw : w≠0) :
    gammaXYYPrime w d e-gammaXYY w d*gammaYXY w d=riemannXYXY w e := by
  unfold gammaXYYPrime gammaXYY gammaYXY riemannXYXY;grind
theorem ricci_xx_from_connection (w d e : Rat) (hw : w≠0) :
    -gammaYXYPrime w d e-gammaYXY w d*gammaYXY w d=gaussian w e := by
  unfold gammaYXYPrime gammaYXY gaussian;grind
theorem sectional_curvature (w e : Rat) (hw : w≠0) :
    riemannXYXY w e/(w*w)=gaussian w e := by
  unfold riemannXYXY gaussian;grind
theorem scalar_trace (w e : Rat) (hw : w≠0) :
    gaussian w e+riemannXYXY w e/(w*w)=2*gaussian w e := by
  rw [sectional_curvature w e hw];grind

structure Point where
  x : Rat
  y : Rat
  deriving DecidableEq, Repr
structure Form where
  a0 : Rat
  ax : Rat
  ay : Rat
  b0 : Rat
  bx : Rat
  byy : Rat
  deriving DecidableEq, Repr
structure Gauge where
  c0 : Rat
  cx : Rat
  cy : Rat
  cxx : Rat
  cxy : Rat
  cyy : Rat
  deriving DecidableEq, Repr

def evalGauge (g : Gauge) (p : Point) :=
  g.c0+g.cx*p.x+g.cy*p.y+g.cxx*p.x*p.x+g.cxy*p.x*p.y+g.cyy*p.y*p.y
def gaugeTransform (a : Form) (g : Gauge) : Form :=
  ⟨a.a0+g.cx,a.ax+2*g.cxx,a.ay+g.cxy,a.b0+g.cy,a.bx+g.cxy,a.byy+2*g.cyy⟩
def curvature (a : Form) := a.bx-a.ay
def twicePhase (a : Form) (p q : Point) :=
  (2*a.a0+a.ax*(p.x+q.x)+a.ay*(p.y+q.y))*(q.x-p.x)+
  (2*a.b0+a.bx*(p.x+q.x)+a.byy*(p.y+q.y))*(q.y-p.y)
def twiceArea (p q : Point) := p.x*q.y-p.y*q.x

def scalePoint (p : Point) (s : Rat) : Point := ⟨p.x/s,p.y/s⟩
def rawPhase (a : Form) (p q : Point) (s : Rat) :=
  (2*a.a0*s+a.ax*(p.x+q.x)+a.ay*(p.y+q.y))*(q.x-p.x)+
  (2*a.b0*s+a.bx*(p.x+q.x)+a.byy*(p.y+q.y))*(q.y-p.y)
def rawGauge (g : Gauge) (p : Point) (s : Rat) :=
  g.c0*s*s+g.cx*p.x*s+g.cy*p.y*s+g.cxx*p.x*p.x+g.cxy*p.x*p.y+g.cyy*p.y*p.y

theorem phase_scaled (a : Form) (p q : Point) (s : Rat) (hs : s≠0) :
    twicePhase a (scalePoint p s) (scalePoint q s)=rawPhase a p q s/(s*s) := by
  cases a;cases p;cases q;simp [twicePhase,scalePoint,rawPhase];grind
theorem gauge_scaled (g : Gauge) (p : Point) (s : Rat) (hs : s≠0) :
    evalGauge g (scalePoint p s)=rawGauge g p s/(s*s) := by
  cases g;cases p;simp [evalGauge,scalePoint,rawGauge];grind
theorem area_scaled (p q : Point) (s : Rat) (hs : s≠0) :
    twiceArea (scalePoint p s) (scalePoint q s)=twiceArea p q/(s*s) := by
  cases p;cases q;simp [twiceArea,scalePoint];grind
theorem edge_reversal (a : Form) (p q : Point) : twicePhase a p q= -twicePhase a q p := by
  cases a;cases p;cases q;simp [twicePhase];grind
theorem curvature_gauge (a : Form) (g : Gauge) : curvature (gaugeTransform a g)=curvature a := by
  cases a;cases g;simp [curvature,gaugeTransform];grind
theorem gauge_covariance_edge (a : Form) (g : Gauge) (p q : Point) :
    twicePhase (gaugeTransform a g) p q=twicePhase a p q+2*(evalGauge g q-evalGauge g p) := by
  cases a;cases g;cases p;cases q
  simp [twicePhase,gaugeTransform,evalGauge];grind

def pathSum (edge : Point → Point → Rat) (p : Point) : List Point → Rat
  | [] => 0
  | q::qs => edge p q+pathSum edge q qs
def endpoint (p : Point) : List Point → Point
  | [] => p
  | q::qs => endpoint q qs

theorem gauge_path (a : Form) (g : Gauge) (p : Point) (ps : List Point) :
    pathSum (twicePhase (gaugeTransform a g)) p ps =
      pathSum (twicePhase a) p ps+2*(evalGauge g (endpoint p ps)-evalGauge g p) := by
  induction ps generalizing p with
  | nil => simp [pathSum,endpoint];grind
  | cons q qs ih =>
    simp only [pathSum,endpoint,gauge_covariance_edge,ih]
    grind
theorem loop_gauge (a : Form) (g : Gauge) (p : Point) (ps : List Point) (h : endpoint p ps=p) :
    pathSum (twicePhase (gaugeTransform a g)) p ps=pathSum (twicePhase a) p ps := by
  rw [gauge_path,h];grind
def potential (a : Form) : Gauge :=
  ⟨0,a.a0,a.b0,a.ax/2,(a.ay+a.bx)/2,a.byy/2⟩
theorem flux_edge (a : Form) (p q : Point) :
    twicePhase a p q=curvature a*twiceArea p q+2*(evalGauge (potential a) q-evalGauge (potential a) p) := by
  cases a;cases p;cases q;simp [twicePhase,curvature,twiceArea,evalGauge,potential];grind
theorem flux_path (a : Form) (p : Point) (ps : List Point) :
    pathSum (twicePhase a) p ps=curvature a*pathSum twiceArea p ps+
      2*(evalGauge (potential a) (endpoint p ps)-evalGauge (potential a) p) := by
  induction ps generalizing p with
  | nil => simp [pathSum,endpoint];grind
  | cons q qs ih =>
    simp only [pathSum,endpoint]
    rw [flux_edge a p q,ih q]
    grind
theorem loop_flux (a : Form) (p : Point) (ps : List Point) (h : endpoint p ps=p) :
    pathSum (twicePhase a) p ps=curvature a*pathSum twiceArea p ps := by
  rw [flux_path,h];grind

/- Transport angle in the positive orthonormal frame is the phase of
   -f'(x) dy. The signed curvature flux K dA is -f'' dx dy. -/
def transportForm (f : Warp) : Form := ⟨0,0,0,-f.b,-2*f.c,0⟩
theorem transport_edge (f : Warp) (p q : Point) :
    twicePhase (transportForm f) p q= -(prime f p.x+prime f q.x)*(q.y-p.y) := by
  cases p;cases q;simp [twicePhase,transportForm,prime];grind
theorem transport_flux_density (f : Warp) (x : Rat) (h : value f x≠0) :
    gaussian (value f x) (second f)*value f x=curvature (transportForm f) := by
  simp [gaussian,second,curvature,transportForm];grind
theorem transport_loop (f : Warp) (p : Point) (ps : List Point) (h : endpoint p ps=p) :
    pathSum (twicePhase (transportForm f)) p ps= -second f*pathSum twiceArea p ps := by
  rw [loop_flux _ p ps h];simp [curvature,transportForm,second];grind

end MathKit.CurvatureHolonomy
