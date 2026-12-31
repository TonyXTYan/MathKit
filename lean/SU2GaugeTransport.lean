import Std

namespace SU2GaugeTransport

structure Quat where
  a : Rat
  b : Rat
  c : Rat
  d : Rat
  deriving DecidableEq, Repr

def mul (p q : Quat) : Quat :=
  ⟨p.a*q.a-p.b*q.b-p.c*q.c-p.d*q.d,
   p.a*q.b+p.b*q.a+p.c*q.d-p.d*q.c,
   p.a*q.c-p.b*q.d+p.c*q.a+p.d*q.b,
   p.a*q.d+p.b*q.c-p.c*q.b+p.d*q.a⟩

def conj (q : Quat) : Quat := ⟨q.a,-q.b,-q.c,-q.d⟩
def one : Quat := ⟨1,0,0,0⟩
def normSq (q : Quat) : Rat := q.a*q.a+q.b*q.b+q.c*q.c+q.d*q.d
def unit (q : Quat) : Prop := normSq q = 1
def trace (q : Quat) : Rat := 2*q.a

theorem mul_assoc (p q r : Quat) : mul (mul p q) r = mul p (mul q r) := by
  cases p; cases q; cases r
  simp [mul]
  constructor <;> grind

theorem mul_one (p : Quat) : mul p one = p := by
  cases p
  simp [mul,one]
  constructor <;> grind

theorem one_mul (p : Quat) : mul one p = p := by
  cases p
  simp [mul,one]
  constructor <;> grind

theorem conj_mul (p q : Quat) : conj (mul p q) = mul (conj q) (conj p) := by
  cases p;cases q
  simp [mul,conj]
  constructor <;> grind

theorem norm_mul (p q : Quat) : normSq (mul p q) = normSq p * normSq q := by
  cases p;cases q
  simp [normSq,mul]
  grind

theorem unit_mul (p q : Quat) (hp : unit p) (hq : unit q) : unit (mul p q) := by
  unfold unit at *
  rw [norm_mul,hp,hq]
  decide +kernel

theorem mul_conj (p : Quat) (h : unit p) : mul p (conj p) = one := by
  cases p
  simp [unit,normSq] at h
  simp [mul,conj,one]
  constructor <;> grind

theorem conj_mul_self (p : Quat) (h : unit p) : mul (conj p) p = one := by
  cases p
  simp [unit,normSq] at h
  simp [mul,conj,one]
  constructor <;> grind

theorem trace_cyclic (p q : Quat) : trace (mul p q) = trace (mul q p) := by
  cases p;cases q
  simp [trace,mul]
  grind

def transform (source target edge : Quat) : Quat := mul (mul target edge) (conj source)

theorem transform_compose (g0 g1 g2 e01 e12 : Quat) (h : unit g1) :
    mul (transform g1 g2 e12) (transform g0 g1 e01) =
      transform g0 g2 (mul e12 e01) := by
  unfold transform
  rw [mul_assoc (mul g2 e12) (conj g1) _]
  rw [← mul_assoc (conj g1) (mul g1 e01) (conj g0)]
  rw [← mul_assoc (conj g1) g1 e01,conj_mul_self g1 h,one_mul]
  rw [← mul_assoc, mul_assoc g2 e12 e01]

theorem loop_trace (g p : Quat) (hg : unit g) :
    trace (transform g g p) = trace p := by
  unfold transform
  rw [trace_cyclic,← mul_assoc,conj_mul_self g hg,one_mul]

/-- Chronological path fold; later edge multiplies from the left. -/
def pathProduct : List Quat → Quat
  | [] => one
  | e :: es => mul (pathProduct es) e

theorem path_append (p q : List Quat) :
    pathProduct (p++q) = mul (pathProduct q) (pathProduct p) := by
  induction p with
  | nil => simp [pathProduct,mul_one]
  | cons h t ih => simp [pathProduct,ih,mul_assoc]

theorem path_reverse_inverse (p : List Quat) :
    pathProduct (p.reverse.map conj) = conj (pathProduct p) := by
  induction p with
  | nil => decide
  | cons h t ih =>
    simp only [List.reverse_cons,List.map_append,List.map_cons,List.map_nil,path_append,pathProduct,one_mul,ih,conj_mul]

/-- Recursively compose bounded gauge-transformed path factors with adjacent
    site gauges; malformed gauge length has no result. -/
def transformedPath : List Quat → List Quat → Option Quat
  | [], [_] => some one
  | e::es, g::h::gs => (transformedPath es (h::gs)).map (fun q => mul q (transform g h e))
  | _, _ => none

theorem transformedPath_shape (es gs : List Quat) (q : Quat)
    (h : transformedPath es gs = some q) : gs.length = es.length+1 := by
  induction es generalizing gs q with
  | nil =>
    cases gs with
    | nil => simp [transformedPath] at h
    | cons g t => cases t <;> simp_all [transformedPath]
  | cons e t ih =>
    cases gs with
    | nil => simp [transformedPath] at h
    | cons g gt =>
      cases gt with
      | nil => simp [transformedPath] at h
      | cons a as =>
        cases ht : transformedPath t (a::as) with
        | none => simp [transformedPath,ht] at h
        | some v =>
          have hh := ih (a::as) v ht
          simp at hh
          simp
          omega

/-- Path represented by edge and destination gauge at each step. -/
def finalGauge (g : Quat) : List (Quat × Quat) → Quat
  | [] => g
  | (_,h)::t => finalGauge h t

def gaugeProduct (g : Quat) : List (Quat × Quat) → Quat
  | [] => one
  | (e,h)::t => mul (gaugeProduct h t) (transform g h e)

theorem gaugeProduct_covariance (g : Quat) (steps : List (Quat × Quat))
    (hg : unit g) (hs : ∀ p ∈ steps, unit p.2) :
    gaugeProduct g steps =
      transform g (finalGauge g steps) (pathProduct (steps.map Prod.fst)) := by
  induction steps generalizing g with
  | nil =>
    simp [gaugeProduct,finalGauge,pathProduct,transform,mul_one,mul_conj g hg]
  | cons a t ih =>
    rcases a with ⟨e,h⟩
    have hh : unit h := hs (e,h) (by simp)
    have ht : ∀ p ∈ t, unit p.2 := by intro p hp; exact hs p (by simp [hp])
    simp only [gaugeProduct,finalGauge,List.map_cons,pathProduct]
    rw [ih h hh ht, transform_compose g h (finalGauge h t) e (pathProduct (List.map Prod.fst t)) hh]

def cocycle (qab qbc qac : Quat) : Bool := decide (mul qbc qab = qac)

theorem cocycle_sound (qab qbc qac : Quat) (h : cocycle qab qbc qac = true) :
    mul qbc qab = qac := by simpa [cocycle] using h

example : mul ⟨0,1,0,0⟩ ⟨0,0,1,0⟩ = ⟨0,0,0,1⟩ := by decide +kernel
example : mul ⟨0,0,1,0⟩ ⟨0,1,0,0⟩ = ⟨0,0,0,-1⟩ := by decide +kernel
example : pathProduct [⟨0,1,0,0⟩,⟨0,0,1,0⟩] = ⟨0,0,0,-1⟩ := by decide +kernel
end SU2GaugeTransport
