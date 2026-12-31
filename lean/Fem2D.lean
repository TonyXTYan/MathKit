import Std
namespace MathKit.Fem2D
open Lean.Grind
/- Exact finite triangle reference and variational checker. Rational
   arithmetic is not a proof of the binary64 implementation. -/
abbrev V := Rat × Rat
abbrev Triple := Rat × Rat × Rat
abbrev Grad := V × V × V
def total (f : Nat → Rat) : Nat → Rat
 | 0 => 0
 | n+1 => total f n + f n
theorem total_congr (f g : Nat→Rat) (n:Nat) (h:∀ i,i<n→f i=g i):total f n=total g n := by
 induction n with
 | zero=>rfl
 | succ n ih=>rw [total,total,ih (by intro i hi;exact h i (by omega)),h n (by omega)]
theorem total_add (f g:Nat→Rat) (n:Nat):total (fun i=>f i+g i) n=total f n+total g n := by
 induction n with
 | zero=>simp [total];grind
 | succ n ih=>simp only [total,ih];grind
theorem total_scale (a:Rat) (f:Nat→Rat) (n:Nat):total (fun i=>a*f i) n=a*total f n := by
 induction n with
 | zero=>simp [total]
 | succ n ih=>simp only [total,ih];grind
theorem total_nonneg (f:Nat→Rat) (n:Nat) (h:∀ i,i<n→0≤f i):0≤total f n := by
 induction n with
 | zero=>simp [total]
 | succ n ih=>
   have a:=ih (by intro i hi;exact h i (by omega))
   have b:=h n (by omega)
   simp only [total];grind
theorem square_nonneg (x:Rat):0≤x*x := by
 by_cases hx : 0≤x
 · exact Rat.mul_nonneg hx hx
 · have h:=Rat.mul_nonneg (show 0≤ -x by grind) (show 0≤ -x by grind)
   grind
-- Four counterclockwise unit-cell triangle choices, gradient components
-- parameterized by inverse physical widths.
def gradients (ix iy:Rat) (kind:Nat):Grad :=
 if kind=0 then ((-ix,0),(ix,-iy),(0,iy))
 else if kind=1 then ((0,-iy),(ix,0),(-ix,iy))
 else if kind=2 then ((-ix,-iy),(ix,0),(0,iy))
 else ((0,-iy),(ix,iy),(-ix,0))
def vadd (x y:V):V := (x.1+y.1,x.2+y.2)
def vscale (a:Rat) (x:V):V := (a*x.1,a*x.2)
def vgrad (G:Grad) (u:Triple):V :=
 vadd (vscale u.1 G.1) (vadd (vscale u.2.1 G.2.1) (vscale u.2.2 G.2.2))
def add3 (u v:Triple):Triple := (u.1+v.1,u.2.1+v.2.1,u.2.2+v.2.2)
def bilinear (a b c:Rat) (x y:V):Rat :=
 a*x.1*y.1+b*x.1*y.2+b*x.2*y.1+c*x.2*y.2
def stiffness (area a b c:Rat) (x y:V):Rat:=area*bilinear a b c x y
def localWeak (area a b c:Rat) (G:Grad) (u v:Triple):Rat :=
 stiffness area a b c (vgrad G u) (vgrad G v)
def mass (area:Rat) (f:Triple):Triple :=
 (area*(2*f.1+f.2.1+f.2.2)/12,
  area*(f.1+2*f.2.1+f.2.2)/12,
  area*(f.1+f.2.1+2*f.2.2)/12)
def work (area:Rat) (f u:Triple):Rat :=
 let m:=mass area f
 m.1*u.1+m.2.1*u.2.1+m.2.2*u.2.2
theorem gradient_partition (ix iy:Rat) (kind:Nat):
 vgrad (gradients ix iy kind) (1,1,1)=(0,0) := by
 unfold gradients;split <;> (try split) <;> (try split) <;> simp [vgrad,vadd,vscale] <;> grind
theorem constant_gradient (ix iy k:Rat) (kind:Nat):
 vgrad (gradients ix iy kind) (k,k,k)=(0,0) := by
 unfold gradients;split <;> (try split) <;> (try split) <;> simp [vgrad,vadd,vscale] <;> grind
theorem gradient_add (G:Grad) (u v:Triple):
 vgrad G (add3 u v)=vadd (vgrad G u) (vgrad G v) := by
 simp [vgrad,add3,vadd,vscale];grind
theorem bilinear_symm (a b c:Rat) (x y:V):bilinear a b c x y=bilinear a b c y x := by
 simp [bilinear];grind
theorem bilinear_add (a b c:Rat) (x y z:V):
 bilinear a b c (vadd x y) z=bilinear a b c x z+bilinear a b c y z := by
 simp [bilinear,vadd];grind
theorem stiffness_symm (area a b c:Rat) (x y:V):stiffness area a b c x y=stiffness area a b c y x := by
 simp [stiffness,bilinear_symm]
theorem local_weak_add (area a b c:Rat) (G:Grad) (u v w:Triple):
 localWeak area a b c G (add3 u v) w=localWeak area a b c G u w+localWeak area a b c G v w := by
 simp [localWeak,stiffness,gradient_add,bilinear_add];grind
theorem local_weak_symm (area a b c:Rat) (G:Grad) (u v:Triple):
 localWeak area a b c G u v=localWeak area a b c G v u := by simp [localWeak,stiffness_symm]
theorem local_weak_constant (area a b c ix iy k:Rat) (kind:Nat) (v:Triple):
 localWeak area a b c (gradients ix iy kind) (k,k,k) v=0 := by
 simp [localWeak,constant_gradient,stiffness,bilinear];grind
theorem local_matrix_action (area a b c:Rat) (G:Grad) (u:Triple) (x:V):
 stiffness area a b c (vgrad G u) x=
 u.1*stiffness area a b c G.1 x+
 u.2.1*stiffness area a b c G.2.1 x+
 u.2.2*stiffness area a b c G.2.2 x := by
 simp [stiffness,bilinear,vgrad,vadd,vscale];grind
theorem complete_square (a b c:Rat) (x:V):
 a*bilinear a b c x x=(a*x.1+b*x.2)*(a*x.1+b*x.2)+(a*c-b*b)*(x.2*x.2) := by
 simp [bilinear];grind
theorem spd_nonnegative (a b c:Rat) (x:V) (ha:0<a) (hd:0<a*c-b*b):
 0≤bilinear a b c x x := by
 have h1:=square_nonneg (a*x.1+b*x.2)
 have h2:=Rat.mul_nonneg (show 0≤a*c-b*b by grind) (square_nonneg x.2)
 have h3:=complete_square a b c x
 by_cases hn : 0≤bilinear a b c x x
 · exact hn
 · have hp:=OrderedRing.mul_pos ha (show 0< -(bilinear a b c x x) by grind)
   grind
theorem square_positive (x:Rat) (h:x≠0):0<x*x := by
 by_cases hp : 0<x
 · exact OrderedRing.mul_pos hp hp
 · have hn:0< -x:=by grind
   have hm:=OrderedRing.mul_pos hn hn
   grind
theorem spd_positive (a b c:Rat) (x:V) (ha:0<a) (hd:0<a*c-b*b)
 (hn:x.1≠0 ∨ x.2≠0):0<bilinear a b c x x := by
 have he:=complete_square a b c x
 by_cases hy:x.2=0
 · have hx:x.1≠0:=by grind
   have h1:=square_positive (a*x.1) (by intro h;grind)
   have h2:=spd_nonnegative a b c x ha hd
   grind
 · have hp:=OrderedRing.mul_pos hd (square_positive x.2 hy)
   have hs:=square_nonneg (a*x.1+b*x.2)
   have h2:=spd_nonnegative a b c x ha hd
   grind
theorem local_nonnegative (area a b c:Rat) (G:Grad) (u:Triple)
 (harea:0≤area) (ha:0<a) (hd:0<a*c-b*b):
 0≤localWeak area a b c G u u := by
 exact Rat.mul_nonneg harea (spd_nonnegative a b c (vgrad G u) ha hd)
theorem local_row_sum (area a b c ix iy:Rat) (kind:Nat) (x:V):
 stiffness area a b c (gradients ix iy kind).1 x+
 stiffness area a b c (gradients ix iy kind).2.1 x+
 stiffness area a b c (gradients ix iy kind).2.2 x=0 := by
 have h:=local_matrix_action area a b c (gradients ix iy kind) (1,1,1) x
 rw [gradient_partition] at h
 simp [stiffness,bilinear] at *
 grind
theorem mass_total (area:Rat) (f:Triple):
 (mass area f).1+(mass area f).2.1+(mass area f).2.2=area*(f.1+f.2.1+f.2.2)/3 := by
 simp [mass];grind
theorem mass_symm (area:Rat) (f u:Triple):
 work area f u=work area u f := by simp [work,mass];grind
theorem work_add (area:Rat) (f u v:Triple):
 work area f (add3 u v)=work area f u+work area f v := by simp [work,add3,mass];grind
theorem constant_work (area k:Rat) (f:Triple):
 work area f (k,k,k)=k*area*(f.1+f.2.1+f.2.2)/3 := by simp [work,mass];grind
-- Finite scattered assembly reference: element node triples, and gather
-- exactly the runtime local nodal values. The element count is the loop bound.
def gather (T:Nat×Nat×Nat) (u:Nat→Rat):Triple := (u T.1,u T.2.1,u T.2.2)
def assembledWeak (area a b c:Rat) (G:Nat→Grad) (T:Nat→Nat×Nat×Nat)
 (u v:Nat→Rat) (n:Nat):Rat :=
 total (fun i=>localWeak area a b c (G i) (gather (T i) u) (gather (T i) v)) n
def assembledWork (area:Rat) (T:Nat→Nat×Nat×Nat) (f u:Nat→Rat) (n:Nat):Rat :=
 total (fun i=>work area (gather (T i) f) (gather (T i) u)) n
def energy (area a b c:Rat) (G:Nat→Grad) (T:Nat→Nat×Nat×Nat) (f u:Nat→Rat) (n:Nat):Rat :=
 assembledWeak area a b c G T u u n /2 - assembledWork area T f u n
theorem gather_add (T:Nat×Nat×Nat) (u v:Nat→Rat):
 gather T (fun i=>u i+v i)=add3 (gather T u) (gather T v) := rfl
theorem assembled_weak_symm (area a b c:Rat) (G:Nat→Grad) (T:Nat→Nat×Nat×Nat) (u v:Nat→Rat) (n:Nat):
 assembledWeak area a b c G T u v n=assembledWeak area a b c G T v u n := by
 unfold assembledWeak
 apply total_congr
 intro i _
 exact local_weak_symm _ _ _ _ _ _ _
theorem assembled_weak_add (area a b c:Rat) (G:Nat→Grad) (T:Nat→Nat×Nat×Nat) (u v w:Nat→Rat) (n:Nat):
 assembledWeak area a b c G T (fun i=>u i+v i) w n=
 assembledWeak area a b c G T u w n+assembledWeak area a b c G T v w n := by
 unfold assembledWeak
 rw [←total_add]
 apply total_congr
 intro i _
 rw [gather_add,local_weak_add]
theorem assembled_work_add (area:Rat) (T:Nat→Nat×Nat×Nat) (f u v:Nat→Rat) (n:Nat):
 assembledWork area T f (fun i=>u i+v i) n=assembledWork area T f u n+assembledWork area T f v n := by
 unfold assembledWork
 rw [←total_add]
 apply total_congr
 intro i _
 rw [gather_add,work_add]
theorem assembled_nonnegative (area a b c:Rat) (G:Nat→Grad) (T:Nat→Nat×Nat×Nat)
 (u:Nat→Rat) (n:Nat) (harea:0≤area) (ha:0<a) (hd:0<a*c-b*b):
 0≤assembledWeak area a b c G T u u n := by
 unfold assembledWeak
 apply total_nonneg
 intro i _
 exact local_nonnegative _ _ _ _ _ _ harea ha hd
theorem energy_expansion (area a b c:Rat) (G:Nat→Grad) (T:Nat→Nat×Nat×Nat)
 (f u v:Nat→Rat) (n:Nat):
 energy area a b c G T f (fun i=>u i+v i) n-energy area a b c G T f u n=
 assembledWeak area a b c G T u v n-assembledWork area T f v n+
 assembledWeak area a b c G T v v n/2 := by
 unfold energy
 rw [assembled_weak_add,assembled_weak_symm area a b c G T u (fun i=>u i+v i) n,
     assembled_weak_add,assembled_weak_symm area a b c G T v (fun i=>u i+v i) n,
     assembled_weak_add,assembled_weak_symm area a b c G T v u n,assembled_work_add]
 grind
theorem energy_minimum (area a b c:Rat) (G:Nat→Grad) (T:Nat→Nat×Nat×Nat)
 (f u v:Nat→Rat) (n:Nat) (harea:0≤area) (ha:0<a) (hd:0<a*c-b*b)
 (stationary:assembledWeak area a b c G T u v n=assembledWork area T f v n):
 energy area a b c G T f u n≤energy area a b c G T f (fun i=>u i+v i) n := by
 have h:=energy_expansion area a b c G T f u v n
 have hp:=assembled_nonnegative area a b c G T v n harea ha hd
 grind
-- Actual bounded nodal residual checker, one unit test function per free index.
def unit (i j:Nat):Rat := if i=j then 1 else 0
def weakCheck (area a b c:Rat) (G:Nat→Grad) (T:Nat→Nat×Nat×Nat)
 (f u:Nat→Rat) (free:Nat→Nat) (nf n:Nat):Bool :=
 decide (∀ i:Fin nf, assembledWeak area a b c G T u (unit (free i.val)) n=
 assembledWork area T f (unit (free i.val)) n)
theorem weak_checker_sound (area a b c:Rat) (G:Nat→Grad) (T:Nat→Nat×Nat×Nat)
 (f u:Nat→Rat) (free:Nat→Nat) (nf n:Nat):
 weakCheck area a b c G T f u free nf n=true ↔ ∀ i:Fin nf,
 assembledWeak area a b c G T u (unit (free i.val)) n=assembledWork area T f (unit (free i.val)) n := by
 simp [weakCheck]
def vscale3 (k:Rat) (u:Triple):Triple := (k*u.1,k*u.2.1,k*u.2.2)
theorem local_scale (area a b c k:Rat) (G:Grad) (u v:Triple):
 localWeak area a b c G u (vscale3 k v)=k*localWeak area a b c G u v := by
 simp [localWeak,stiffness,bilinear,vgrad,vadd,vscale,vscale3];grind
theorem work_scale (area k:Rat) (f v:Triple):
 work area f (vscale3 k v)=k*work area f v := by simp [work,mass,vscale3];grind
theorem assembled_right_add (area a b c:Rat) (G:Nat→Grad) (T:Nat→Nat×Nat×Nat)
 (u v w:Nat→Rat) (n:Nat):
 assembledWeak area a b c G T u (fun i=>v i+w i) n=
 assembledWeak area a b c G T u v n+assembledWeak area a b c G T u w n := by
 rw [assembled_weak_symm area a b c G T u (fun i=>v i+w i) n,assembled_weak_add,
     assembled_weak_symm area a b c G T v u n,assembled_weak_symm area a b c G T w u n]
theorem assembled_right_scale (area a b c k:Rat) (G:Nat→Grad) (T:Nat→Nat×Nat×Nat)
 (u v:Nat→Rat) (n:Nat):
 assembledWeak area a b c G T u (fun i=>k*v i) n=k*assembledWeak area a b c G T u v n := by
 unfold assembledWeak
 rw [←total_scale]
 apply total_congr
 intro i _
 change localWeak area a b c (G i) (gather (T i) u) (vscale3 k (gather (T i) v))= _
 exact local_scale _ _ _ _ _ _ _ _
theorem assembled_work_scale (area k:Rat) (T:Nat→Nat×Nat×Nat) (f v:Nat→Rat) (n:Nat):
 assembledWork area T f (fun i=>k*v i) n=k*assembledWork area T f v n := by
 unfold assembledWork
 rw [←total_scale]
 apply total_congr
 intro i _
 change work area (gather (T i) f) (vscale3 k (gather (T i) v))= _
 exact work_scale _ _ _ _
-- Every finite free-node variation is represented by a linear combination
-- of the nodal tests checked by weakCheck (zero outside the free set).
def freeVariation (free:Nat→Nat) (weights:Nat→Rat) : Nat→Nat→Rat
 | 0,_=>0
 | n+1,j=>freeVariation free weights n j+weights n*unit (free n) j
theorem weak_checker_variation (area a b c:Rat) (G:Nat→Grad) (T:Nat→Nat×Nat×Nat)
 (f u:Nat→Rat) (free:Nat→Nat) (weights:Nat→Rat) (nf n:Nat)
 (h:∀ i<nf, assembledWeak area a b c G T u (unit (free i)) n=
 assembledWork area T f (unit (free i)) n):
 assembledWeak area a b c G T u (freeVariation free weights nf) n=
 assembledWork area T f (freeVariation free weights nf) n := by
 induction nf with
 | zero=>
   have h0:=assembled_right_scale area a b c 0 G T u (fun _=>0) n
   have h1:=assembled_work_scale area 0 T f (fun _=>0) n
   simp [freeVariation] at *
   rw [h0,h1]
 | succ k ih=>
   have he:=ih (by intro i hi;exact h i (by omega))
   have hk:=h k (by omega)
   simp only [freeVariation]
   rw [assembled_right_add,assembled_work_add,assembled_right_scale,assembled_work_scale,he,hk]
theorem checker_minimizer (area a b c:Rat) (G:Nat→Grad) (T:Nat→Nat×Nat×Nat)
 (f u:Nat→Rat) (free:Nat→Nat) (weights:Nat→Rat) (nf n:Nat)
 (harea:0≤area) (ha:0<a) (hd:0<a*c-b*b)
 (h:weakCheck area a b c G T f u free nf n=true):
 energy area a b c G T f u n≤energy area a b c G T f (fun i=>u i+freeVariation free weights nf i) n := by
 apply energy_minimum _ _ _ _ _ _ _ _ _ _ harea ha hd
 apply weak_checker_variation
 intro i hi
 exact (weak_checker_sound _ _ _ _ _ _ _ _ _ _ _).mp h ⟨i,hi⟩
def affineValues (p dx dy:Rat) (kind:Nat):Triple :=
 if kind=0 then (p,p+dx,p+dx+dy)
 else if kind=1 then (p,p+dx+dy,p+dy)
 else if kind=2 then (p,p+dx,p+dy)
 else (p+dx,p+dx+dy,p+dy)
theorem affine_patch (ix iy p dx dy:Rat) (kind:Nat):
 vgrad (gradients ix iy kind) (affineValues p dx dy kind)=(ix*dx,iy*dy) := by
 unfold gradients affineValues
 split <;> (try split) <;> (try split) <;> simp_all [vgrad,vadd,vscale] <;> grind
-- Actual grid index and diagonal selection; two CCW triangles per cell.
def cell (nx i j:Nat) (flip second:Bool):Nat×Nat×Nat :=
 let p:=j*(nx+1)+i
 let q:=p+1
 let r:=p+nx+1
 let s:=r+1
 if flip then if second then (q,s,r) else (p,q,r)
 else if second then (p,s,r) else (p,q,s)
def flip (orientation i j:Nat):Bool := orientation==1 || (orientation==2 && (i+j)%2==1)
def triangles (nx ny:Nat):Nat:=2*nx*ny
theorem triangle_count (nx ny:Nat):triangles nx ny=2*nx*ny := rfl
example:cell 2 0 0 false false=(0,1,4) := by decide
example:cell 2 0 0 false true=(0,4,3) := by decide
example:cell 2 0 0 true false=(0,1,3) := by decide
example:cell 2 0 0 true true=(1,4,3) := by decide
example:mass (1/8) (1,1,1)=(1/24,1/24,1/24) := by simp [mass] <;> grind
example:work (1/8) (-8,8,-8) (1,1,1)= -1/3 := by simp [mass,work] <;> grind
end MathKit.Fem2D
