import Std
/- Exact algebraic row-major/tiling/scan semantics. Floating addition is
not associative; no machine rounding or SIMD performance theorem. -/
namespace MathKit.TiledMatrix
open Lean.Grind
variable {K : Type} [Field K]
def chunks (tile : Nat) : Nat→List α→List (List α)
  | 0,xs=>[xs]
  | fuel+1,xs=>if xs.isEmpty then [] else xs.take tile :: chunks tile fuel (xs.drop tile)
theorem chunks_flatten (tile fuel : Nat) (xs : List α) :
    (chunks tile fuel xs).flatten=xs := by
  induction fuel generalizing xs with
  | zero=>simp [chunks]
  | succ n ih=>
    cases xs with
    | nil=>simp [chunks]
    | cons x xs=>simp [chunks,ih,List.take_append_drop]
theorem chunk_bound (tile fuel : Nat) (xs : List α)
    (ht : 0<tile) (hf : xs.length≤fuel) :
    ∀ c∈chunks tile fuel xs,c.length≤tile := by
  induction fuel generalizing xs with
  | zero=>
    have he : xs=[] := by cases xs <;> simp_all
    subst xs;simp [chunks]
  | succ n ih=>
    cases xs with
    | nil=>simp [chunks]
    | cons x xs=>
      intro c hc
      simp only [chunks,List.isEmpty_cons,Bool.false_eq_true,ite_false,List.mem_cons] at hc
      rcases hc with h | h
      · subst c;exact List.length_take_le _ _
      · apply ih _ (by simp only [List.length_drop,List.length_cons] at *;omega) c h
def total : List K→K
  | []=>0
  | x::xs=>x+total xs
theorem total_append (a b : List K) : total (a++b)=total a+total b := by
  induction a with
  | nil=>simp [total];grind
  | cons x xs ih=>simp [total,ih];grind
theorem total_flatten (xs : List (List K)) : total xs.flatten=total (xs.map total) := by
  induction xs with
  | nil=>rfl
  | cons x xs ih=>simp [total,total_append,ih]
def blockTotal (tile : Nat) (xs : List K) := total ((chunks tile xs.length xs).map total)
theorem block_total_exact (tile : Nat) (xs : List K) : blockTotal tile xs=total xs := by
  unfold blockTotal;rw [← total_flatten,chunks_flatten]
def terms (A B : Nat→Nat→K) (i j k : Nat) : List K :=
  (List.range k).map (fun h=>A i h*B h j)
def denseCell (A B : Nat→Nat→K) (i j k : Nat) := total (terms A B i j k)
def tiledCell (A B : Nat→Nat→K) (i j k tile : Nat) := blockTotal tile (terms A B i j k)
theorem tiled_cell_exact (A B : Nat→Nat→K) (i j k tile : Nat) :
    tiledCell A B i j k tile=denseCell A B i j k := block_total_exact tile _
theorem cell_products (A B : Nat→Nat→K) (i j k : Nat) : (terms A B i j k).length=k := by simp [terms]
-- Explicit tiled row/column coverage; each cell writes its own row-major index.
def chunkMap (tile : Nat) (xs : List α) (f : α→β) :=
  (chunks tile xs.length xs).flatMap (List.map f)
theorem flatMap_map_eq (xs : List (List α)) (f : α→β) :
    xs.flatMap (List.map f)=xs.flatten.map f := by
  induction xs with
  | nil=>rfl
  | cons x xs ih=>simp [ih]
theorem chunkMap_exact (tile : Nat) (xs : List α) (f : α→β) :
    chunkMap tile xs f=xs.map f := by
  unfold chunkMap;rw [flatMap_map_eq,chunks_flatten]
def denseRows (A B : Nat→Nat→K) (m k n : Nat) :=
  (List.range m).map (fun i=>(List.range n).map (fun j=>denseCell A B i j k))
def tiledRows (A B : Nat→Nat→K) (m k n tile : Nat) :=
  chunkMap tile (List.range m) (fun i=>chunkMap tile (List.range n) (fun j=>tiledCell A B i j k tile))
theorem tiled_matrix_exact (A B : Nat→Nat→K) (m k n tile : Nat) :
    tiledRows A B m k n tile=denseRows A B m k n := by
  simp [tiledRows,denseRows,chunkMap_exact,tiled_cell_exact]
def productCount (m k n : Nat) := m*n*k
def countCells (rows cols : List Nat) (k : Nat) :=
  (rows.map fun _=>cols.length*k).foldl (·+·) 0
theorem fold_constant (xs : List α) (c z : Nat) :
    (xs.map fun _=>c).foldl (·+·) z=z+xs.length*c := by
  induction xs generalizing z with
  | nil=>simp
  | cons x xs ih=>simp [ih,Nat.succ_mul];omega
theorem matrix_products (m k n : Nat) :
    countCells (List.range m) (List.range n) k=productCount m k n := by
  unfold countCells productCount;rw [fold_constant];simp [Nat.mul_assoc]
-- Exact fixed tree reduction; pair round preserves total.
def pairRound : List K→List K
  | a::b::xs=>(a+b)::pairRound xs
  | xs=>xs
theorem pairRound_total (xs : List K) : total (pairRound xs)=total xs := by
  fun_induction pairRound <;> simp_all [total] <;> grind
def reduceRounds : Nat→List K→K
  | 0,xs=>total xs
  | n+1,xs=>reduceRounds n (pairRound xs)
theorem tree_total_exact (rounds : Nat) (xs : List K) :
    reduceRounds rounds xs=total xs := by
  induction rounds generalizing xs with
  | zero=>rfl
  | succ n ih=>simp [reduceRounds,ih,pairRound_total]
-- Tree scan: prefix carry passed unchanged to left, plus exact left sum to right.
inductive Tree (K : Type) where
  | leaf : K→Tree K
  | branch : Tree K→Tree K→Tree K
def leaves : Tree K→List K
  | .leaf x=>[x]
  | .branch l r=>leaves l++leaves r
def sumTree : Tree K→K
  | .leaf x=>x
  | .branch l r=>sumTree l+sumTree r
theorem sumTree_total (t : Tree K) : sumTree t=total (leaves t) := by
  induction t with
  | leaf x=>simp [sumTree,leaves,total];grind
  | branch l r hl hr=>simp [sumTree,leaves,total_append,hl,hr]
def sequentialPrefix (carry : K) : List K→List K
  | []=>[]
  | x::xs=>let s:=carry+x;s::sequentialPrefix s xs
def treePrefix (carry : K) : Tree K→List K
  | .leaf x=>[carry+x]
  | .branch l r=>treePrefix carry l++treePrefix (carry+sumTree l) r
theorem prefix_append (a b : List K) (carry : K) :
    sequentialPrefix carry (a++b)=sequentialPrefix carry a++sequentialPrefix (carry+total a) b := by
  induction a generalizing carry with
  | nil=>
    have h : carry+0=carry := by grind
    simp [sequentialPrefix,total,h]
  | cons x xs ih=>
    simp [sequentialPrefix,total,ih]
    have h : carry+x+total xs=carry+(x+total xs) := by grind
    rw [h]
theorem tree_prefix_exact (carry : K) (t : Tree K) :
    treePrefix carry t=sequentialPrefix carry (leaves t) := by
  induction t generalizing carry with
  | leaf x=>rfl
  | branch l r hl hr=>simp [treePrefix,leaves,prefix_append,hl,hr,sumTree_total]
def internal : Tree K→Nat
  | .leaf _=>0
  | .branch l r=>1+internal l+internal r
omit [Field K] in
theorem internal_leaves (t : Tree K) : internal t+1=(leaves t).length := by
  induction t with
  | leaf x=>rfl
  | branch l r hl hr=>simp [internal,leaves];omega
omit [Field K] in
theorem scan_additions (t : Tree K) (n : Nat) :
    2*internal t+n=2*((leaves t).length-1)+n := by have h:=internal_leaves t;omega
/-- Exact high/low product expansions preserve the dot sum provided
    each pair is an exact decomposition; machine EFT assumptions external. -/
def partsTotal (xs : List (K×K)) : K := total (xs.flatMap fun p=>[p.1,p.2])
theorem parts_total (xs : List (K×K)) :
    partsTotal xs=total (xs.map fun p=>p.1+p.2) := by
  induction xs with
  | nil=>rfl
  | cons p ps ih=>
    simp [partsTotal,total] at *
    grind
theorem exact_product_decomposition (xs : List (K×K)) (terms : List K)
    (h : xs.map (fun p=>p.1+p.2)=terms) : partsTotal xs=total terms := by rw [parts_total,h]
end MathKit.TiledMatrix
