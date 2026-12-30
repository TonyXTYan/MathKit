import Std
namespace MathKit.AffineForms
open Lean.Grind

structure V where
  x : Rat
  y : Rat
  deriving DecidableEq, Repr
structure M where
  a : Rat
  b : Rat
  c : Rat
  d : Rat
  deriving DecidableEq, Repr

def vadd (v w : V) : V := ⟨v.x+w.x,v.y+w.y⟩
def vsub (v w : V) : V := ⟨v.x-w.x,v.y-w.y⟩
def dot (v w : V) : Rat := v.x*w.x+v.y*w.y
def applyM (j : M) (v : V) : V := ⟨j.a*v.x+j.b*v.y,j.c*v.x+j.d*v.y⟩
def transposeM (j : M) : M := ⟨j.a,j.c,j.b,j.d⟩
def mulM (j k : M) : M := ⟨j.a*k.a+j.b*k.c,j.a*k.b+j.b*k.d,j.c*k.a+j.d*k.c,j.c*k.b+j.d*k.d⟩
def det (j : M) : Rat := j.a*j.d-j.b*j.c
def inverse (j : M) : M := ⟨j.d/det j,-j.b/det j,-j.c/det j,j.a/det j⟩
def metric (j : M) : M := mulM (transposeM j) j
def chart (j : M) (b t : V) : V := vadd (applyM j t) b

theorem applyM_comp (j k : M) (v : V) : applyM (mulM j k) v=applyM j (applyM k v) := by
  cases j;cases k;cases v
  simp [mulM,applyM]; constructor <;> grind

theorem applyM_add (j : M) (v w : V) : applyM j (vadd v w)=vadd (applyM j v) (applyM j w) := by
  cases j;cases v;cases w
  simp [applyM,vadd];constructor <;> grind

theorem applyM_sub (j : M) (v w : V) : applyM j (vsub v w)=vsub (applyM j v) (applyM j w) := by
  cases j;cases v;cases w
  simp [applyM,vsub];constructor <;> grind

theorem det_product (j k : M) : det (mulM j k)=det j*det k := by
  cases j;cases k;simp [det,mulM];grind

theorem inverse_left (j : M) (v : V) (h : det j≠0) : applyM (inverse j) (applyM j v)=v := by
  cases j;cases v
  simp [det,inverse,applyM] at *
  constructor <;> grind

theorem inverse_right (j : M) (v : V) (h : det j≠0) : applyM j (applyM (inverse j) v)=v := by
  cases j;cases v
  simp [det,inverse,applyM] at *
  constructor <;> grind

theorem inverse_det (j : M) (h : det j≠0) : det (inverse j)=1/det j := by
  cases j;simp [det,inverse] at *;grind

theorem chart_roundtrip (j : M) (b t : V) (h : det j≠0) :
    applyM (inverse j) (vsub (chart j b t) b)=t := by
  have he : vsub (chart j b t) b=applyM j t := by
    cases j;cases b;cases t;simp [chart,vsub,vadd,applyM];constructor <;> grind
  rw [he,inverse_left j t h]

theorem dual_pairing (j : M) (v c : V) :
    dot c (applyM j v)=dot (applyM (transposeM j) c) v := by
  cases j;cases v;cases c;simp [dot,applyM,transposeM];grind

theorem induced_metric (j : M) (v : V) :
    dot (applyM j v) (applyM j v)=dot v (applyM (metric j) v) := by
  cases j;cases v;simp [dot,applyM,metric,mulM,transposeM];grind

theorem metric_det (j : M) : det (metric j)=det j*det j := by
  rw [metric,det_product];cases j;simp [det,transposeM];grind

def transitionLinear (j k : M) := mulM (inverse k) j
def transitionOffset (k : M) (a b : V) := applyM (inverse k) (vsub a b)
def transition (j k : M) (a b t : V) := chart (transitionLinear j k) (transitionOffset k a b) t

theorem transition_det (j k : M) (hk : det k≠0) : det (transitionLinear j k)=det j/det k := by
  rw [transitionLinear,det_product,inverse_det k hk];grind

theorem transition_correct (j k : M) (a b t : V) (hk : det k≠0) :
    chart k b (transition j k a b t)=chart j a t := by
  unfold transition chart transitionLinear transitionOffset
  rw [applyM_comp (inverse k) j t,applyM_add,inverse_right k (applyM j t) hk,inverse_right k (vsub a b) hk]
  cases t;cases a;cases b;cases j;simp [vadd,vsub,applyM];constructor <;> grind

theorem chart_injective (j : M) (b v w : V) (h : det j≠0) (he : chart j b v=chart j b w) : v=w := by
  have hh := congrArg (fun z => applyM (inverse j) (vsub z b)) he
  simpa only [chart_roundtrip j b v h,chart_roundtrip j b w h] using hh

theorem transition_composes (j k l : M) (a b c t : V) (hk : det k≠0) (hl : det l≠0) :
    transition k l b c (transition j k a b t)=transition j l a c t := by
  apply chart_injective l c _ _ hl
  rw [transition_correct k l b c _ hl,transition_correct j k a b t hk,transition_correct j l a c t hl]

structure Aff where
  k : Rat
  x : Rat
  y : Rat
  deriving DecidableEq, Repr
structure Form where
  p : Aff
  q : Aff
  deriving DecidableEq, Repr
structure Quad where
  k : Rat
  x : Rat
  y : Rat
  xx : Rat
  xy : Rat
  yy : Rat
  deriving DecidableEq, Repr

def evalAff (a : Aff) (t : V) : Rat := a.k+a.x*t.x+a.y*t.y
def evalForm (a : Form) (t : V) : V := ⟨evalAff a.p t,evalAff a.q t⟩
def evalQuad (a : Quad) (t : V) : Rat := a.k+a.x*t.x+a.y*t.y+a.xx*t.x*t.x+a.xy*t.x*t.y+a.yy*t.y*t.y
def affAdd (a b : Aff) : Aff := ⟨a.k+b.k,a.x+b.x,a.y+b.y⟩
def affScale (c : Rat) (a : Aff) : Aff := ⟨c*a.k,c*a.x,c*a.y⟩
def affCompose (j : M) (b : V) (a : Aff) : Aff :=
  ⟨a.k+a.x*b.x+a.y*b.y,a.x*j.a+a.y*j.c,a.x*j.b+a.y*j.d⟩
def qsub (a b : Quad) : Quad := ⟨a.k-b.k,a.x-b.x,a.y-b.y,a.xx-b.xx,a.xy-b.xy,a.yy-b.yy⟩
def affProduct (a b : Aff) : Quad :=
  ⟨a.k*b.k,a.k*b.x+a.x*b.k,a.k*b.y+a.y*b.k,a.x*b.x,a.x*b.y+a.y*b.x,a.y*b.y⟩
def wedge (a b : Form) : Quad := qsub (affProduct a.p b.q) (affProduct a.q b.p)
def pull (j : M) (b : V) (a : Form) : Form :=
  let p := affCompose j b a.p
  let q := affCompose j b a.q
  ⟨affAdd (affScale j.a p) (affScale j.c q),affAdd (affScale j.b p) (affScale j.d q)⟩
def derivative (a : Form) : Rat := a.q.x-a.p.y
def d0 (a : Aff) : Form := ⟨⟨a.x,0,0⟩,⟨a.y,0,0⟩⟩
def wedgeEval (a b : V) : Rat := a.x*b.y-a.y*b.x

theorem aff_product_eval (a b : Aff) (t : V) : evalQuad (affProduct a b) t=evalAff a t*evalAff b t := by
  cases a;cases b;cases t;simp [evalQuad,affProduct,evalAff];grind

theorem wedge_eval (a b : Form) (t : V) : evalQuad (wedge a b) t=wedgeEval (evalForm a t) (evalForm b t) := by
  have hs : evalQuad (qsub (affProduct a.p b.q) (affProduct a.q b.p)) t =
        evalQuad (affProduct a.p b.q) t-evalQuad (affProduct a.q b.p) t := by
    generalize affProduct a.p b.q=A;generalize affProduct a.q b.p=B
    cases A;cases B;cases t;simp [evalQuad,qsub];grind
  unfold wedge
  rw [hs,aff_product_eval,aff_product_eval];rfl

theorem wedge_self (a : Form) : wedge a a=⟨0,0,0,0,0,0⟩ := by
  rcases a with ⟨⟨p,px,py⟩,⟨q,qx,qy⟩⟩
  simp [wedge,qsub,affProduct];constructor <;> grind

theorem pull_eval (j : M) (b : V) (a : Form) (t : V) :
    evalForm (pull j b a) t=applyM (transposeM j) (evalForm a (chart j b t)) := by
  rcases a with ⟨⟨p,px,py⟩,⟨q,qx,qy⟩⟩
  cases j;cases b;cases t
  simp [evalForm,pull,affCompose,affAdd,affScale,evalAff,transposeM,applyM,chart,vadd];constructor <;> grind

theorem wedge_transforms (j : M) (v w : V) :
    wedgeEval (applyM (transposeM j) v) (applyM (transposeM j) w)=det j*wedgeEval v w := by
  cases j;cases v;cases w;simp [wedgeEval,applyM,transposeM,det];grind

theorem pullback_wedge (j : M) (b : V) (a c : Form) (t : V) :
    evalQuad (wedge (pull j b a) (pull j b c)) t=det j*evalQuad (wedge a c) (chart j b t) := by
  rw [wedge_eval,pull_eval,pull_eval,wedge_transforms,←wedge_eval]

theorem derivative_pullback (j : M) (b : V) (a : Form) :
    derivative (pull j b a)=det j*derivative a := by
  rcases a with ⟨⟨p,px,py⟩,⟨q,qx,qy⟩⟩
  cases j;cases b;simp [derivative,pull,affCompose,affAdd,affScale,det];grind

theorem d_squared (a : Aff) : derivative (d0 a)=0 := by simp [derivative,d0]; grind

/- Coefficient-level composition of a quadratic polynomial, equivalent to
   a weighted sum of 1, X, Y, X², XY, Y² as in the runtime. -/
def quadCompose (j : M) (b : V) (w : Quad) : Quad :=
  ⟨w.k+w.x*b.x+w.y*b.y+w.xx*b.x*b.x+w.xy*b.x*b.y+w.yy*b.y*b.y,
   w.x*j.a+w.y*j.c+2*w.xx*b.x*j.a+w.xy*(b.x*j.c+b.y*j.a)+2*w.yy*b.y*j.c,
   w.x*j.b+w.y*j.d+2*w.xx*b.x*j.b+w.xy*(b.x*j.d+b.y*j.b)+2*w.yy*b.y*j.d,
   w.xx*j.a*j.a+w.xy*j.a*j.c+w.yy*j.c*j.c,
   2*w.xx*j.a*j.b+w.xy*(j.a*j.d+j.b*j.c)+2*w.yy*j.c*j.d,
   w.xx*j.b*j.b+w.xy*j.b*j.d+w.yy*j.d*j.d⟩
def qScale (c : Rat) (w : Quad) : Quad := ⟨c*w.k,c*w.x,c*w.y,c*w.xx,c*w.xy,c*w.yy⟩
theorem quad_compose_eval (j : M) (b : V) (w : Quad) (t : V) :
    evalQuad (quadCompose j b w) t=evalQuad w (chart j b t) := by
  cases j;cases b;cases w;cases t
  simp [evalQuad,quadCompose,chart,vadd,applyM];grind
theorem wedge_coefficients_pullback (j : M) (b : V) (a c : Form) :
    wedge (pull j b a) (pull j b c)=qScale (det j) (quadCompose j b (wedge a c)) := by
  rcases a with ⟨⟨p,px,py⟩,⟨q,qx,qy⟩⟩
  rcases c with ⟨⟨r,rx,ry⟩,⟨s,sx,sy⟩⟩
  cases j;cases b
  simp [wedge,pull,affCompose,affAdd,affScale,qScale,quadCompose,det,qsub,affProduct]
  constructor <;> grind

/- Twice the integral along a straight edge for an affine one-form. -/
def edge2 (a : Form) (x y : V) : Rat :=
  dot (vsub y x) (vadd (evalForm a x) (evalForm a y))
def boundary2 (j : M) (b : V) (a : Form) : Rat :=
  let x := chart j b ⟨0,0⟩
  let y := chart j b ⟨1,0⟩
  let z := chart j b ⟨1,1⟩
  let w := chart j b ⟨0,1⟩
  edge2 a x y+edge2 a y z+edge2 a z w+edge2 a w x

theorem edge_reversal (a : Form) (x y : V) : edge2 a x y= -edge2 a y x := by
  rcases a with ⟨⟨p,px,py⟩,⟨q,qx,qy⟩⟩
  cases x;cases y;simp [edge2,dot,vsub,vadd,evalForm,evalAff];grind

theorem boundary_orientation (j : M) (b : V) (a : Form) :
    boundary2 j b a=2*det j*derivative a := by
  rcases a with ⟨⟨p,px,py⟩,⟨q,qx,qy⟩⟩
  cases j;cases b
  simp [boundary2,edge2,chart,applyM,dot,vsub,vadd,evalForm,evalAff,det,derivative]
  grind

theorem affine_stokes (j : M) (b : V) (a : Form) :
    boundary2 j b a/2=derivative (pull j b a) := by
  rw [boundary_orientation,derivative_pullback];grind

end MathKit.AffineForms
