import Std
namespace MathKit.FiniteCategory
structure Category where
  n : Nat
  arrows : List (Nat×Nat)
  ids : List (Option Nat)
  table : List (List (Option Nat))
  deriving Repr, DecidableEq
structure Functor where
  objects : List Nat
  arrows : List Nat
  deriving Repr, DecidableEq
abbrev Witness := String × List Nat
abbrev Obligation := Witness × Bool
def getArrow (c : Category) (f : Nat) : Nat×Nat := c.arrows[f]?.getD (0,0)
def src (c : Category) (f : Nat) := (getArrow c f).1
def tgt (c : Category) (f : Nat) := (getArrow c f).2
def idAt (c : Category) (o : Nat) : Option Nat := c.ids[o]?.getD none
def compAt (c : Category) (g f : Nat) : Option Nat := ((c.table[g]?.getD [])[f]?).getD none
def id (c : Category) (o : Nat) : Nat := (idAt c o).getD 0
def comp (c : Category) (g f : Nat) : Nat := (compAt c g f).getD 0
def composable (c : Category) (g f : Nat) : Bool := tgt c f == src c g
def inRange (m : Nat) : Option Nat → Bool
| none => true
| some x => decide (x<m)
def shape (c : Category) : Bool :=
  decide (c.n≤8) && decide (c.arrows.length≤32) &&
  c.arrows.all (fun (s,t) => decide (s<c.n) && decide (t<c.n)) &&
  (c.ids.length==c.n) && c.ids.all (inRange c.arrows.length) &&
  (c.table.length==c.arrows.length) &&
  c.table.all (fun r => (r.length==c.arrows.length) && r.all (inRange c.arrows.length))
def firstFailure : List Obligation → Option Witness
| [] => none
| (w,b)::xs => if b then firstFailure xs else some w
theorem first_none_iff (xs : List Obligation) :
    firstFailure xs=none ↔ ∀ q∈xs,q.2=true := by
  induction xs with
  | nil => simp [firstFailure]
  | cons x xs ih =>
    rcases x with ⟨w,b⟩
    cases b <;> simp [firstFailure,ih]
theorem first_failure_sound (xs : List Obligation) (w : Witness) (h : firstFailure xs=some w) :
    ∃ q∈xs,q.1=w ∧ q.2=false := by
  induction xs with
  | nil => simp [firstFailure] at h
  | cons q xs ih =>
    rcases q with ⟨p,b⟩
    cases b
    · simp [firstFailure] at h
      subst p
      exact ⟨(w,false),by simp,rfl,rfl⟩
    · simp [firstFailure] at h
      obtain ⟨x,hx,he,hf⟩ := ih h
      exact ⟨x,by simp [hx],he,hf⟩
def idCheck (c : Category) (o : Nat) : Obligation :=
  match idAt c o with
  | none => (("identityMissing",[o]),false)
  | some f => (("identityEndpoint",[o,f]),(src c f==o)&&(tgt c f==o))
def compositionCheck (c : Category) (g f : Nat) : Obligation :=
  match composable c g f,compAt c g f with
  | true,none => (("compositionMissing",[g,f]),false)
  | false,some h => (("compositionUnexpected",[g,f,h]),false)
  | false,none => (("compositionUnexpected",[g,f]),true)
  | true,some h => (("compositionEndpoint",[g,f,h]),(src c h==src c f)&&(tgt c h==tgt c g))
def leftCheck (c : Category) (f : Nat) : Obligation :=
  let l := comp c (id c (tgt c f)) f
  (("leftIdentity",[f,l]),l==f)
def rightCheck (c : Category) (f : Nat) : Obligation :=
  let r := comp c f (id c (src c f))
  (("rightIdentity",[f,r]),r==f)
def assocCheck (c : Category) (h g f : Nat) : Obligation :=
  let l := comp c h (comp c g f)
  let r := comp c (comp c h g) f
  (("associativity",[h,g,f,l,r]),!(composable c h g&&composable c g f)||(l==r))
def rng (c : Category) := List.range c.arrows.length
def catObligations (c : Category) : List Obligation :=
  (List.range c.n).map (idCheck c) ++
  (rng c).flatMap (fun g => (rng c).map (compositionCheck c g)) ++
  (rng c).flatMap (fun f => [leftCheck c f,rightCheck c f]) ++
  (rng c).flatMap (fun h => (rng c).flatMap (fun g => (rng c).map (assocCheck c h g)))
def categoryCheck (c : Category) : Option Witness :=
  if shape c then firstFailure (catObligations c) else some ("shape",[])
theorem category_sound (c : Category) (h : categoryCheck c=none) :
    shape c=true ∧ ∀ q∈catObligations c,q.2=true := by
  unfold categoryCheck at h
  split at h
  · rename_i hs
    exact ⟨hs,(first_none_iff _).mp h⟩
  · contradiction
theorem identity_obligation (c : Category) (o : Nat) (ho:o<c.n) (h : categoryCheck c=none) :
    (idCheck c o).2=true := by
  apply (category_sound c h).2
  unfold catObligations
  simp only [List.mem_append,List.mem_map]
  exact Or.inl (Or.inl (Or.inl ⟨o,List.mem_range.mpr ho,rfl⟩))
theorem identity_sound (c : Category) (o : Nat) (ho:o<c.n) (ok:categoryCheck c=none) :
    ∃ i, idAt c o=some i ∧ src c i=o ∧ tgt c i=o := by
  have h := identity_obligation c o ho ok
  cases hi : idAt c o with
  | none => simp [idCheck,hi] at h
  | some i =>
    have hs : src c i=o ∧ tgt c i=o := by simpa [idCheck,hi] using h
    exact ⟨i,rfl,hs⟩
theorem composition_obligation (c : Category) (g f : Nat)
    (hg:g<c.arrows.length) (hf:f<c.arrows.length) (ok:categoryCheck c=none) :
    (compositionCheck c g f).2=true := by
  apply (category_sound c ok).2
  unfold catObligations
  simp only [List.mem_append,List.mem_flatMap,List.mem_map]
  exact Or.inl (Or.inl (Or.inr ⟨g,List.mem_range.mpr hg,f,List.mem_range.mpr hf,rfl⟩))
theorem composition_sound (c : Category) (g f : Nat)
    (hg:g<c.arrows.length) (hf:f<c.arrows.length) (hc:composable c g f=true)
    (ok:categoryCheck c=none) :
    ∃ h, compAt c g f=some h ∧ src c h=src c f ∧ tgt c h=tgt c g := by
  have h := composition_obligation c g f hg hf ok
  cases he : compAt c g f with
  | none => simp [compositionCheck,hc,he] at h
  | some k =>
    have hs : src c k=src c f ∧ tgt c k=tgt c g := by simpa [compositionCheck,hc,he] using h
    exact ⟨k,rfl,hs⟩
theorem noncomposition_sound (c : Category) (g f : Nat)
    (hg:g<c.arrows.length) (hf:f<c.arrows.length) (hc:composable c g f=false)
    (ok:categoryCheck c=none) : compAt c g f=none := by
  have h := composition_obligation c g f hg hf ok
  cases he:compAt c g f with
  | none => rfl
  | some k => simp [compositionCheck,hc,he] at h
theorem unit_sound (c : Category) (f : Nat) (hf:f<c.arrows.length) (ok:categoryCheck c=none) :
    comp c (id c (tgt c f)) f=f ∧ comp c f (id c (src c f))=f := by
  have hall := (category_sound c ok).2
  have hl : leftCheck c f ∈ catObligations c := by
    unfold catObligations
    simp only [List.mem_append,List.mem_flatMap]
    exact Or.inl (Or.inr ⟨f,List.mem_range.mpr hf,by simp⟩)
  have hr : rightCheck c f ∈ catObligations c := by
    unfold catObligations
    simp only [List.mem_append,List.mem_flatMap]
    exact Or.inl (Or.inr ⟨f,List.mem_range.mpr hf,by simp⟩)
  exact ⟨by simpa [leftCheck] using hall _ hl,by simpa [rightCheck] using hall _ hr⟩
theorem assoc_obligation (c : Category) (h g f : Nat)
    (hh:h<c.arrows.length) (hg:g<c.arrows.length) (hf:f<c.arrows.length) (ok:categoryCheck c=none) :
    (assocCheck c h g f).2=true := by
  apply (category_sound c ok).2
  unfold catObligations
  simp only [List.mem_append,List.mem_flatMap,List.mem_map]
  exact Or.inr ⟨h,List.mem_range.mpr hh,g,List.mem_range.mpr hg,f,List.mem_range.mpr hf,rfl⟩
theorem associativity_sound (c : Category) (h g f : Nat)
    (hh:h<c.arrows.length) (hg:g<c.arrows.length) (hf:f<c.arrows.length)
    (a:composable c h g=true) (b:composable c g f=true) (ok:categoryCheck c=none) :
    comp c h (comp c g f)=comp c (comp c h g) f := by
  have hc := assoc_obligation c h g f hh hg hf ok
  simpa [assocCheck,a,b] using hc
def objMap (F : Functor) (x : Nat) : Nat := F.objects[x]?.getD 0
def arrMap (F : Functor) (x : Nat) : Nat := F.arrows[x]?.getD 0
def mapShape (c d : Category) (F : Functor) : Bool :=
  (F.objects.length==c.n)&&(F.arrows.length==c.arrows.length)&&
  F.objects.all (fun x=>decide (x<d.n))&&F.arrows.all (fun x=>decide (x<d.arrows.length))
def functorEndpoint (c d : Category) (F : Functor) (f : Nat) : Obligation :=
  let a:=arrMap F f
  (("functorEndpoint",[f,a]),(src d a==objMap F (src c f))&&(tgt d a==objMap F (tgt c f)))
def functorIdentity (c d : Category) (F : Functor) (x : Nat) : Obligation :=
  let a:=arrMap F (id c x)
  let b:=id d (objMap F x)
  (("functorIdentity",[x,a,b]),a==b)
def functorComp (c d : Category) (F : Functor) (g f : Nat) : Obligation :=
  let a:=arrMap F (comp c g f)
  let b:=comp d (arrMap F g) (arrMap F f)
  (("functorComposition",[g,f,a,b]),!composable c g f||(a==b))
def functorObligations (c d : Category) (F : Functor) :=
  (rng c).map (functorEndpoint c d F) ++ (List.range c.n).map (functorIdentity c d F) ++
  (rng c).flatMap (fun g => (rng c).map (functorComp c d F g))
def functorCheck (c d : Category) (F : Functor) : Option Witness :=
  if mapShape c d F then firstFailure (functorObligations c d F) else some ("shape",[])
theorem functor_sound (c d : Category) (F : Functor) (h:functorCheck c d F=none) :
    mapShape c d F=true ∧ ∀ q∈functorObligations c d F,q.2=true := by
  unfold functorCheck at h
  split at h
  · rename_i hs
    exact ⟨hs,(first_none_iff _).mp h⟩
  · contradiction
theorem functor_composition_sound (c d : Category) (F : Functor) (g f : Nat)
    (hg:g<c.arrows.length) (hf:f<c.arrows.length) (hc:composable c g f=true)
    (ok:functorCheck c d F=none) :
    arrMap F (comp c g f)=comp d (arrMap F g) (arrMap F f) := by
  have hall := (functor_sound c d F ok).2
  have hm : functorComp c d F g f ∈ functorObligations c d F := by
    unfold functorObligations
    simp only [List.mem_append,List.mem_flatMap,List.mem_map]
    exact Or.inr ⟨g,List.mem_range.mpr hg,f,List.mem_range.mpr hf,rfl⟩
  simpa [functorComp,hc] using hall _ hm
def alphaAt (alpha : List Nat) (x : Nat) : Nat := alpha[x]?.getD 0
def componentCheck (d : Category) (F G : Functor) (alpha : List Nat) (o : Nat) : Obligation :=
  let a:=alphaAt alpha o
  (("componentEndpoint",[o,a]),(src d a==objMap F o)&&(tgt d a==objMap G o))
def naturalCheck (c d : Category) (F G : Functor) (alpha : List Nat) (f : Nat) : Obligation :=
  let l:=comp d (arrMap G f) (alphaAt alpha (src c f))
  let r:=comp d (alphaAt alpha (tgt c f)) (arrMap F f)
  (("naturality",[f,l,r]),l==r)
def naturalObligations (c d : Category) (F G : Functor) (alpha : List Nat) :=
  (List.range c.n).map (componentCheck d F G alpha) ++ (rng c).map (naturalCheck c d F G alpha)
def naturalityCheck (c d : Category) (F G : Functor) (alpha : List Nat) :=
  firstFailure (naturalObligations c d F G alpha)
theorem naturality_sound (c d : Category) (F G : Functor) (alpha : List Nat) (f : Nat)
    (hf:f<c.arrows.length) (h:naturalityCheck c d F G alpha=none) :
    comp d (arrMap G f) (alphaAt alpha (src c f)) =
    comp d (alphaAt alpha (tgt c f)) (arrMap F f) := by
  have hall := (first_none_iff _).mp h
  have hm : naturalCheck c d F G alpha f ∈ naturalObligations c d F G alpha := by
    unfold naturalObligations
    simp only [List.mem_append,List.mem_map]
    exact Or.inr ⟨f,List.mem_range.mpr hf,rfl⟩
  simpa [naturalCheck] using hall _ hm
def inverseValid (c : Category) (a b : Nat) : Bool :=
  (src c b==tgt c a)&&(tgt c b==src c a)&&
  (comp c b a==id c (src c a))&&(comp c a b==id c (tgt c a))
theorem inverse_sound (c : Category) (a b : Nat) (ok:inverseValid c a b=true) :
    src c b=tgt c a ∧ tgt c b=src c a ∧
    comp c b a=id c (src c a) ∧ comp c a b=id c (tgt c a) := by
  simpa [inverseValid,and_assoc] using ok
def mediator (c : Category) (p pa pb f g h : Nat) : Bool :=
  (src c h==src c f)&&(tgt c h==p)&&(comp c pa h==f)&&(comp c pb h==g)
def mediators (c : Category) (p pa pb f g : Nat) : List Nat :=
  (rng c).filter (mediator c p pa pb f g)
theorem mediator_iff (c : Category) (p pa pb f g h : Nat) :
    h∈mediators c p pa pb f g ↔ h<c.arrows.length ∧
      src c h=src c f ∧ tgt c h=p ∧ comp c pa h=f ∧ comp c pb h=g := by
  simp [mediators,rng,mediator, and_assoc]
theorem unique_mediator (c : Category) (p pa pb f g : Nat)
    (h : (mediators c p pa pb f g).length=1) :
    ∃ a, a∈mediators c p pa pb f g ∧ ∀ b∈mediators c p pa pb f g,b=a := by
  cases he : mediators c p pa pb f g with
  | nil => simp [he] at h
  | cons a rest =>
    have hr : rest=[] := by simpa [he] using h
    subst rest
    exact ⟨a,by simp,by intro b hb; simpa using hb⟩
def coneCheck (c : Category) (a b p pa pb f g : Nat) : Obligation :=
  let can:=mediators c p pa pb f g
  (("productUniqueMediator",[src c f,f,g,can.length]++can),
    !(tgt c f==a&&tgt c g==b&&src c f==src c g)||(can.length==1))
def coneObligations (c : Category) (a b p pa pb : Nat) :=
  (rng c).flatMap (fun f=>(rng c).map (coneCheck c a b p pa pb f))
def coneCheckAll (c : Category) (a b p pa pb : Nat) :=
  firstFailure (coneObligations c a b p pa pb)
theorem cone_sound (c : Category) (a b p pa pb f g : Nat)
    (hf:f<c.arrows.length) (hg:g<c.arrows.length)
    (ha:tgt c f=a) (hb:tgt c g=b) (hx:src c f=src c g)
    (ok:coneCheckAll c a b p pa pb=none) :
    ∃ u, u∈mediators c p pa pb f g ∧ ∀ v∈mediators c p pa pb f g,v=u := by
  have hall := (first_none_iff _).mp ok
  have hm : coneCheck c a b p pa pb f g ∈ coneObligations c a b p pa pb := by
    unfold coneObligations
    simp only [List.mem_flatMap,List.mem_map]
    exact ⟨f,List.mem_range.mpr hf,g,List.mem_range.mpr hg,rfl⟩
  apply unique_mediator c p pa pb f g
  simpa [coneCheck,ha,hb,hx] using hall _ hm
def projectionCheck (c : Category) (p a pa i : Nat) : Obligation :=
  (("projectionEndpoint",[i,pa]),(src c pa==p)&&(tgt c pa==a))
def fullConeCheck (c : Category) (a b p pa pb : Nat) :=
  firstFailure ([projectionCheck c p a pa 0,projectionCheck c p b pb 1]++coneObligations c a b p pa pb)
theorem projection_sound (c : Category) (a b p pa pb : Nat) (ok:fullConeCheck c a b p pa pb=none) :
    src c pa=p ∧ tgt c pa=a ∧ src c pb=p ∧ tgt c pb=b := by
  have hall := (first_none_iff _).mp ok
  have ha : projectionCheck c p a pa 0∈[projectionCheck c p a pa 0,projectionCheck c p b pb 1]++coneObligations c a b p pa pb := by simp
  have hb : projectionCheck c p b pb 1∈[projectionCheck c p a pa 0,projectionCheck c p b pb 1]++coneObligations c a b p pa pb := by simp
  have h1 : src c pa=p ∧ tgt c pa=a := by simpa [projectionCheck] using hall _ ha
  have h2 : src c pb=p ∧ tgt c pb=b := by simpa [projectionCheck] using hall _ hb
  exact ⟨h1.1,h1.2,h2.1,h2.2⟩
theorem full_cone_sound (c : Category) (a b p pa pb f g : Nat)
    (hf:f<c.arrows.length) (hg:g<c.arrows.length)
    (ha:tgt c f=a) (hb:tgt c g=b) (hx:src c f=src c g)
    (ok:fullConeCheck c a b p pa pb=none) :
    ∃ u, u∈mediators c p pa pb f g ∧ ∀ v∈mediators c p pa pb f g,v=u := by
  have hall := (first_none_iff _).mp ok
  have hc : coneCheckAll c a b p pa pb=none := by
    apply (first_none_iff _).mpr
    intro q hq
    apply hall
    simp [hq]
  exact cone_sound c a b p pa pb f g hf hg ha hb hx hc
def pathFold (c : Category) : Nat → Nat → List Nat → Option Nat
| _,h,[] => some h
| current,h,f::fs => if src c f==current then pathFold c (tgt c f) (comp c f h) fs else none
theorem path_bad_step (c : Category) (current h f : Nat) (fs : List Nat)
    (bad:src c f≠current) : pathFold c current h (f::fs)=none := by simp [pathFold,bad]
theorem path_good_step (c : Category) (current h f : Nat) (fs : List Nat)
    (good:src c f=current) : pathFold c current h (f::fs)=pathFold c (tgt c f) (comp c f h) fs := by simp [pathFold,good]
theorem path_empty (c : Category) (start : Nat) :
    pathFold c start (id c start) []=some (id c start) := rfl
def chainTwo : Category := ⟨2,[(0,0),(1,1),(0,1)],[some 0,some 1],[[some 0,none,none],[none,some 1,some 2],[some 2,none,none]]⟩
example : categoryCheck chainTwo=none := by decide
example : functorCheck chainTwo chainTwo ⟨[0,1],[0,1,2]⟩=none := by decide
example : naturalityCheck chainTwo chainTwo ⟨[0,1],[0,1,2]⟩ ⟨[0,1],[0,1,2]⟩ [0,1]=none := by decide
example : fullConeCheck chainTwo 0 1 0 0 2=none := by decide
example : pathFold chainTwo 0 0 [2,1]=some 2 := by decide
end MathKit.FiniteCategory
