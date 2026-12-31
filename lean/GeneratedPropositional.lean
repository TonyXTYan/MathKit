set_option linter.unusedVariables false
namespace GeneratedProof0
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : P0) : P0 := (h0 : P0)
end GeneratedProof0
namespace GeneratedProof1
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) : (P0 → P0) := ((fun (h0 : P0) => (h0 : P0)) : (P0 → P0))
end GeneratedProof1
namespace GeneratedProof2
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) : (P0 → (P1 → P0)) := ((fun (h0 : P0) => ((fun (h1 : P1) => (h0 : P0)) : (P1 → P0))) : (P0 → (P1 → P0)))
end GeneratedProof2
namespace GeneratedProof3
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : (P0 → P1)) (h1 : P0) : P1 := (((h0 : (P0 → P1)) (h1 : P0)) : P1)
end GeneratedProof3
namespace GeneratedProof4
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : P0) (h1 : P1) : (P0 ∧ P1) := ((And.intro (h0 : P0) (h1 : P1)) : (P0 ∧ P1))
end GeneratedProof4
namespace GeneratedProof5
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : (P0 ∧ P1)) : P1 := ((And.right (h0 : (P0 ∧ P1))) : P1)
end GeneratedProof5
namespace GeneratedProof6
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : (P0 ∧ P1)) : P0 := ((And.left (h0 : (P0 ∧ P1))) : P0)
end GeneratedProof6
namespace GeneratedProof7
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : P0) : (P0 ∨ P1) := ((Or.inl (h0 : P0)) : (P0 ∨ P1))
end GeneratedProof7
namespace GeneratedProof8
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : P1) : (P0 ∨ P1) := ((Or.inr (h0 : P1)) : (P0 ∨ P1))
end GeneratedProof8
namespace GeneratedProof9
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : (P0 ∨ P1)) (h1 : (P0 → P2)) (h2 : (P1 → P2)) : P2 := ((Or.elim (h0 : (P0 ∨ P1)) (fun (h3 : P0) => (((h1 : (P0 → P2)) (h3 : P0)) : P2)) (fun (h3 : P1) => (((h2 : (P1 → P2)) (h3 : P1)) : P2))) : P2)
end GeneratedProof9
namespace GeneratedProof10
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : False) : P2 := ((False.elim (h0 : False)) : P2)
end GeneratedProof10
namespace GeneratedProof11
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) : ((P0 ∨ P1) → (P1 ∨ P0)) := ((fun (h0 : (P0 ∨ P1)) => ((Or.elim (h0 : (P0 ∨ P1)) (fun (h1 : P0) => ((Or.inr (h1 : P0)) : (P1 ∨ P0))) (fun (h1 : P1) => ((Or.inl (h1 : P1)) : (P1 ∨ P0)))) : (P1 ∨ P0))) : ((P0 ∨ P1) → (P1 ∨ P0)))
end GeneratedProof11
namespace GeneratedProof12
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) : (P0 → ((P0 → False) → False)) := ((fun (h0 : P0) => ((fun (h1 : (P0 → False)) => (((h1 : (P0 → False)) (h0 : P0)) : False)) : ((P0 → False) → False))) : (P0 → ((P0 → False) → False)))
end GeneratedProof12
namespace GeneratedProof13
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : (P3 → P7)) (h1 : ((P5 ∨ P5) ∧ P5)) : (P4 ∨ (((P5 ∨ P5) ∧ P5) ∧ (P3 → P7))) := ((((fun (h2 : (P4 ∨ (((P5 ∨ P5) ∧ P5) ∧ (P3 → P7)))) => (h2 : (P4 ∨ (((P5 ∨ P5) ∧ P5) ∧ (P3 → P7))))) : ((P4 ∨ (((P5 ∨ P5) ∧ P5) ∧ (P3 → P7))) → (P4 ∨ (((P5 ∨ P5) ∧ P5) ∧ (P3 → P7))))) ((Or.inr ((And.intro (h1 : ((P5 ∨ P5) ∧ P5)) (h0 : (P3 → P7))) : (((P5 ∨ P5) ∧ P5) ∧ (P3 → P7)))) : (P4 ∨ (((P5 ∨ P5) ∧ P5) ∧ (P3 → P7))))) : (P4 ∨ (((P5 ∨ P5) ∧ P5) ∧ (P3 → P7))))
end GeneratedProof13
namespace GeneratedProof14
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) : ((((P4 → P4) ∨ (False ∨ P5)) ∨ P3) ∧ (((P5 → P5) ∨ (P0 ∧ P6)) ∧ (P6 → P6))) := ((And.intro ((Or.inl ((Or.inl ((fun (h0 : P4) => (h0 : P4)) : (P4 → P4))) : ((P4 → P4) ∨ (False ∨ P5)))) : (((P4 → P4) ∨ (False ∨ P5)) ∨ P3)) ((And.intro ((Or.inl ((fun (h0 : P5) => (h0 : P5)) : (P5 → P5))) : ((P5 → P5) ∨ (P0 ∧ P6))) ((And.left ((And.intro ((fun (h0 : P6) => (h0 : P6)) : (P6 → P6)) ((fun (h0 : P3) => (h0 : P3)) : (P3 → P3))) : ((P6 → P6) ∧ (P3 → P3)))) : (P6 → P6))) : (((P5 → P5) ∨ (P0 ∧ P6)) ∧ (P6 → P6)))) : ((((P4 → P4) ∨ (False ∨ P5)) ∨ P3) ∧ (((P5 → P5) ∨ (P0 ∧ P6)) ∧ (P6 → P6))))
end GeneratedProof14
namespace GeneratedProof15
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : False) : ((P1 → P4) → (P1 → P4)) := ((And.left ((And.intro ((fun (h1 : (P1 → P4)) => (h1 : (P1 → P4))) : ((P1 → P4) → (P1 → P4))) ((And.left ((And.intro ((And.left ((And.intro (h0 : False) (h0 : False)) : (False ∧ False))) : False) ((Or.inr (h0 : False)) : ((P2 → P7) ∨ False))) : (False ∧ ((P2 → P7) ∨ False)))) : False)) : (((P1 → P4) → (P1 → P4)) ∧ False))) : ((P1 → P4) → (P1 → P4)))
end GeneratedProof15
namespace GeneratedProof16
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) : (P1 ∨ ((P0 → P7) ∨ ((False → False) ∨ (P1 ∧ P0)))) := ((Or.inr ((Or.inr ((Or.inl ((fun (h0 : False) => (h0 : False)) : (False → False))) : ((False → False) ∨ (P1 ∧ P0)))) : ((P0 → P7) ∨ ((False → False) ∨ (P1 ∧ P0))))) : (P1 ∨ ((P0 → P7) ∨ ((False → False) ∨ (P1 ∧ P0)))))
end GeneratedProof16
namespace GeneratedProof17
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : P7) (h1 : (P0 ∧ P6)) (h2 : P3) : P7 := (h0 : P7)
end GeneratedProof17
namespace GeneratedProof18
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : (P6 ∧ P6)) (h1 : (P7 ∧ P7)) (h2 : P3) (h3 : P3) : (((P1 ∧ P4) → (P7 ∧ P7)) ∧ (P7 ∧ P7)) := ((And.intro ((And.left ((And.intro ((fun (h4 : (P1 ∧ P4)) => (h1 : (P7 ∧ P7))) : ((P1 ∧ P4) → (P7 ∧ P7))) ((((fun (h4 : (P6 ∧ P6)) => (h1 : (P7 ∧ P7))) : ((P6 ∧ P6) → (P7 ∧ P7))) (h0 : (P6 ∧ P6))) : (P7 ∧ P7))) : (((P1 ∧ P4) → (P7 ∧ P7)) ∧ (P7 ∧ P7)))) : ((P1 ∧ P4) → (P7 ∧ P7))) ((Or.elim ((Or.inl ((fun (h4 : (P0 ∧ False)) => (h0 : (P6 ∧ P6))) : ((P0 ∧ False) → (P6 ∧ P6)))) : (((P0 ∧ False) → (P6 ∧ P6)) ∨ P2)) (fun (h4 : ((P0 ∧ False) → (P6 ∧ P6))) => (h1 : (P7 ∧ P7))) (fun (h4 : P2) => (h1 : (P7 ∧ P7)))) : (P7 ∧ P7))) : (((P1 ∧ P4) → (P7 ∧ P7)) ∧ (P7 ∧ P7)))
end GeneratedProof18
namespace GeneratedProof19
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) : (((P4 ∧ P2) → (P7 → P7)) ∧ (((P1 → P6) → (P1 → P6)) ∨ P7)) := ((And.intro ((fun (h0 : (P4 ∧ P2)) => ((fun (h1 : P7) => (h1 : P7)) : (P7 → P7))) : ((P4 ∧ P2) → (P7 → P7))) ((Or.inl ((((fun (h0 : ((P1 → P6) → (P1 → P6))) => (h0 : ((P1 → P6) → (P1 → P6)))) : (((P1 → P6) → (P1 → P6)) → ((P1 → P6) → (P1 → P6)))) ((fun (h0 : (P1 → P6)) => (h0 : (P1 → P6))) : ((P1 → P6) → (P1 → P6)))) : ((P1 → P6) → (P1 → P6)))) : (((P1 → P6) → (P1 → P6)) ∨ P7))) : (((P4 ∧ P2) → (P7 → P7)) ∧ (((P1 → P6) → (P1 → P6)) ∨ P7)))
end GeneratedProof19
namespace GeneratedProof20
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : P1) (h1 : P6) (h2 : P3) : ((P6 ∨ (P5 → P3)) ∨ P1) := ((Or.inl ((And.left ((And.intro ((Or.inl (h1 : P6)) : (P6 ∨ (P5 → P3))) ((Or.elim ((Or.inl (h0 : P1)) : (P1 ∨ False)) (fun (h3 : P1) => (h0 : P1)) (fun (h3 : False) => (h0 : P1))) : P1)) : ((P6 ∨ (P5 → P3)) ∧ P1))) : (P6 ∨ (P5 → P3)))) : ((P6 ∨ (P5 → P3)) ∨ P1))
end GeneratedProof20
namespace GeneratedProof21
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : P3) (h1 : (P3 ∨ False)) : (P3 ∨ False) := (h1 : (P3 ∨ False))
end GeneratedProof21
namespace GeneratedProof22
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : ((P3 → P3) ∧ (P0 ∧ P4))) (h1 : ((P1 ∨ P1) ∨ P1)) : (((P3 → P3) ∧ (P0 ∧ P4)) ∨ (P4 ∨ P3)) := ((Or.inl (h0 : ((P3 → P3) ∧ (P0 ∧ P4)))) : (((P3 → P3) ∧ (P0 ∧ P4)) ∨ (P4 ∨ P3)))
end GeneratedProof22
namespace GeneratedProof23
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : (P3 ∨ P3)) : (P3 ∨ P3) := (h0 : (P3 ∨ P3))
end GeneratedProof23
namespace GeneratedProof24
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : ((P4 → P7) → P7)) (h1 : P0) (h2 : P5) : P0 := ((And.left ((And.intro ((((fun (h3 : (P0 ∧ P5)) => ((Or.elim ((Or.inl (h3 : (P0 ∧ P5))) : ((P0 ∧ P5) ∨ P0)) (fun (h4 : (P0 ∧ P5)) => (h1 : P0)) (fun (h4 : P0) => (h1 : P0))) : P0)) : ((P0 ∧ P5) → P0)) ((And.intro (h1 : P0) (h2 : P5)) : (P0 ∧ P5))) : P0) ((fun (h3 : P7) => (h0 : ((P4 → P7) → P7))) : (P7 → ((P4 → P7) → P7)))) : (P0 ∧ (P7 → ((P4 → P7) → P7))))) : P0)
end GeneratedProof24
namespace GeneratedProof25
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : P0) (h1 : False) (h2 : ((P6 ∨ P7) ∧ P0)) (h3 : P6) : P0 := ((And.left ((And.intro (h0 : P0) (h1 : False)) : (P0 ∧ False))) : P0)
end GeneratedProof25
namespace GeneratedProof26
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : P3) (h1 : (P6 ∨ (P1 ∧ P2))) (h2 : P0) (h3 : P2) : (P1 → P2) := ((((fun (h4 : P2) => ((fun (h5 : P1) => ((((fun (h6 : P2) => (h3 : P2)) : (P2 → P2)) (h3 : P2)) : P2)) : (P1 → P2))) : (P2 → (P1 → P2))) (h3 : P2)) : (P1 → P2))
end GeneratedProof26
namespace GeneratedProof27
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : P4) : P4 := (h0 : P4)
end GeneratedProof27
namespace GeneratedProof28
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : P4) : P4 := (h0 : P4)
end GeneratedProof28
namespace GeneratedProof29
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) : (False → False) := ((fun (h0 : False) => (h0 : False)) : (False → False))
end GeneratedProof29
namespace GeneratedProof30
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : ((P1 ∨ P3) ∧ P5)) (h1 : P5) (h2 : P4) : ((((P1 ∨ P3) ∧ P5) ∧ P5) ∧ P4) := ((And.intro ((And.intro (h0 : ((P1 ∨ P3) ∧ P5)) ((And.left ((And.intro (h1 : P5) (h0 : ((P1 ∨ P3) ∧ P5))) : (P5 ∧ ((P1 ∨ P3) ∧ P5)))) : P5)) : (((P1 ∨ P3) ∧ P5) ∧ P5)) (h2 : P4)) : ((((P1 ∨ P3) ∧ P5) ∧ P5) ∧ P4))
end GeneratedProof30
namespace GeneratedProof31
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : P3) (h1 : False) (h2 : P5) (h3 : P2) : (((P2 → P3) → False) ∨ P1) := ((((fun (h4 : ((P7 → P2) ∨ (P2 ∧ P5))) => ((Or.inl ((fun (h5 : (P2 → P3)) => (h1 : False)) : ((P2 → P3) → False))) : (((P2 → P3) → False) ∨ P1))) : (((P7 → P2) ∨ (P2 ∧ P5)) → (((P2 → P3) → False) ∨ P1))) ((Or.inr ((And.intro (h3 : P2) (h2 : P5)) : (P2 ∧ P5))) : ((P7 → P2) ∨ (P2 ∧ P5)))) : (((P2 → P3) → False) ∨ P1))
end GeneratedProof31
namespace GeneratedProof32
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : ((P3 ∧ P3) ∨ P4)) (h1 : ((P7 → P7) ∨ (P6 ∨ False))) (h2 : P7) : ((P3 ∧ P3) ∨ P4) := (h0 : ((P3 ∧ P3) ∨ P4))
end GeneratedProof32
namespace GeneratedProof33
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : False) : False := (h0 : False)
end GeneratedProof33
namespace GeneratedProof34
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : P5) (h1 : P3) : ((P3 → P6) ∨ P5) := ((Or.inr (h0 : P5)) : ((P3 → P6) ∨ P5))
end GeneratedProof34
namespace GeneratedProof35
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : ((P5 → P1) → P5)) (h1 : ((False → P4) → (P1 ∨ False))) : ((((False → P4) → (P1 ∨ False)) ∨ P7) ∨ (P0 ∧ P2)) := ((Or.inl ((And.left ((And.intro ((Or.inl (h1 : ((False → P4) → (P1 ∨ False)))) : (((False → P4) → (P1 ∨ False)) ∨ P7)) (h1 : ((False → P4) → (P1 ∨ False)))) : ((((False → P4) → (P1 ∨ False)) ∨ P7) ∧ ((False → P4) → (P1 ∨ False))))) : (((False → P4) → (P1 ∨ False)) ∨ P7))) : ((((False → P4) → (P1 ∨ False)) ∨ P7) ∨ (P0 ∧ P2)))
end GeneratedProof35
namespace GeneratedProof36
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) : ((False → False) ∧ ((P1 ∨ P1) ∨ (P3 → P3))) := ((And.left ((And.intro ((And.intro ((((fun (h0 : (False → False)) => (h0 : (False → False))) : ((False → False) → (False → False))) ((fun (h0 : False) => (h0 : False)) : (False → False))) : (False → False)) ((Or.inr ((fun (h0 : P3) => (h0 : P3)) : (P3 → P3))) : ((P1 ∨ P1) ∨ (P3 → P3)))) : ((False → False) ∧ ((P1 ∨ P1) ∨ (P3 → P3)))) ((Or.inl ((And.intro ((fun (h0 : False) => (h0 : False)) : (False → False)) ((fun (h0 : P1) => (h0 : P1)) : (P1 → P1))) : ((False → False) ∧ (P1 → P1)))) : (((False → False) ∧ (P1 → P1)) ∨ (P1 → P5)))) : (((False → False) ∧ ((P1 ∨ P1) ∨ (P3 → P3))) ∧ (((False → False) ∧ (P1 → P1)) ∨ (P1 → P5))))) : ((False → False) ∧ ((P1 ∨ P1) ∨ (P3 → P3))))
end GeneratedProof36
namespace GeneratedProof37
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : ((False ∨ P7) ∧ P3)) (h1 : (P4 → (P5 ∨ P2))) (h2 : P0) (h3 : P6) : P6 := ((And.left ((And.intro (h3 : P6) ((fun (h4 : P4) => ((((fun (h5 : P6) => (h1 : (P4 → (P5 ∨ P2)))) : (P6 → (P4 → (P5 ∨ P2)))) (h3 : P6)) : (P4 → (P5 ∨ P2)))) : (P4 → (P4 → (P5 ∨ P2))))) : (P6 ∧ (P4 → (P4 → (P5 ∨ P2)))))) : P6)
end GeneratedProof37
namespace GeneratedProof38
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : P1) (h1 : P1) (h2 : P4) : P1 := ((((fun (h3 : P4) => ((And.left ((And.intro ((Or.elim ((Or.inl (h0 : P1)) : (P1 ∨ P2)) (fun (h4 : P1) => (h0 : P1)) (fun (h4 : P2) => (h0 : P1))) : P1) (h2 : P4)) : (P1 ∧ P4))) : P1)) : (P4 → P1)) (h2 : P4)) : P1)
end GeneratedProof38
namespace GeneratedProof39
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : (P1 ∧ (P2 ∨ P6))) (h1 : P7) (h2 : (False → P3)) (h3 : False) : ((False ∨ (P1 → P3)) ∧ ((False → P3) ∧ False)) := ((And.intro ((Or.inl ((((fun (h4 : (P1 ∧ (P2 ∨ P6))) => (h3 : False)) : ((P1 ∧ (P2 ∨ P6)) → False)) (h0 : (P1 ∧ (P2 ∨ P6)))) : False)) : (False ∨ (P1 → P3))) ((And.intro (h2 : (False → P3)) ((((fun (h4 : False) => (h4 : False)) : (False → False)) (h3 : False)) : False)) : ((False → P3) ∧ False))) : ((False ∨ (P1 → P3)) ∧ ((False → P3) ∧ False)))
end GeneratedProof39
namespace GeneratedProof40
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : (P0 ∨ (P5 ∧ False))) (h1 : P5) (h2 : (P1 → (P3 ∧ P1))) (h3 : P6) : (P6 ∨ (P6 ∧ P2)) := ((((fun (h4 : P5) => ((Or.inl ((((fun (h5 : (P0 ∨ (P5 ∧ False))) => (h3 : P6)) : ((P0 ∨ (P5 ∧ False)) → P6)) (h0 : (P0 ∨ (P5 ∧ False)))) : P6)) : (P6 ∨ (P6 ∧ P2)))) : (P5 → (P6 ∨ (P6 ∧ P2)))) ((Or.elim ((Or.inl (h2 : (P1 → (P3 ∧ P1)))) : ((P1 → (P3 ∧ P1)) ∨ P6)) (fun (h4 : (P1 → (P3 ∧ P1))) => (h1 : P5)) (fun (h4 : P6) => (h1 : P5))) : P5)) : (P6 ∨ (P6 ∧ P2)))
end GeneratedProof40
namespace GeneratedProof41
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) : (P3 ∨ (P0 ∨ (False → False))) := ((Or.inr ((Or.inr ((And.left ((And.intro ((fun (h0 : False) => (h0 : False)) : (False → False)) ((fun (h0 : (P1 ∧ False)) => (h0 : (P1 ∧ False))) : ((P1 ∧ False) → (P1 ∧ False)))) : ((False → False) ∧ ((P1 ∧ False) → (P1 ∧ False))))) : (False → False))) : (P0 ∨ (False → False)))) : (P3 ∨ (P0 ∨ (False → False))))
end GeneratedProof41
namespace GeneratedProof42
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : (P5 → P1)) (h1 : (P7 ∧ P7)) : (P7 ∧ P7) := (h1 : (P7 ∧ P7))
end GeneratedProof42
namespace GeneratedProof43
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) : (False → False) := ((And.left ((And.intro ((And.left ((And.intro ((And.left ((And.intro ((fun (h0 : False) => (h0 : False)) : (False → False)) ((fun (h0 : False) => (h0 : False)) : (False → False))) : ((False → False) ∧ (False → False)))) : (False → False)) ((((fun (h0 : ((P5 ∧ P1) → (P5 ∧ P1))) => (h0 : ((P5 ∧ P1) → (P5 ∧ P1)))) : (((P5 ∧ P1) → (P5 ∧ P1)) → ((P5 ∧ P1) → (P5 ∧ P1)))) ((fun (h0 : (P5 ∧ P1)) => (h0 : (P5 ∧ P1))) : ((P5 ∧ P1) → (P5 ∧ P1)))) : ((P5 ∧ P1) → (P5 ∧ P1)))) : ((False → False) ∧ ((P5 ∧ P1) → (P5 ∧ P1))))) : (False → False)) ((And.intro ((((fun (h0 : ((P4 ∧ P0) → (P4 ∧ P0))) => (h0 : ((P4 ∧ P0) → (P4 ∧ P0)))) : (((P4 ∧ P0) → (P4 ∧ P0)) → ((P4 ∧ P0) → (P4 ∧ P0)))) ((fun (h0 : (P4 ∧ P0)) => (h0 : (P4 ∧ P0))) : ((P4 ∧ P0) → (P4 ∧ P0)))) : ((P4 ∧ P0) → (P4 ∧ P0))) ((And.left ((And.intro ((fun (h0 : (P0 → False)) => (h0 : (P0 → False))) : ((P0 → False) → (P0 → False))) ((fun (h0 : (P6 → P4)) => (h0 : (P6 → P4))) : ((P6 → P4) → (P6 → P4)))) : (((P0 → False) → (P0 → False)) ∧ ((P6 → P4) → (P6 → P4))))) : ((P0 → False) → (P0 → False)))) : (((P4 ∧ P0) → (P4 ∧ P0)) ∧ ((P0 → False) → (P0 → False))))) : ((False → False) ∧ (((P4 ∧ P0) → (P4 ∧ P0)) ∧ ((P0 → False) → (P0 → False)))))) : (False → False))
end GeneratedProof43
namespace GeneratedProof44
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : (P5 → P1)) (h1 : (P5 ∨ P1)) : (P5 → P1) := ((((fun (h2 : ((P1 ∨ P5) → ((P5 → P1) ∧ (P1 ∨ P5)))) => (h0 : (P5 → P1))) : (((P1 ∨ P5) → ((P5 → P1) ∧ (P1 ∨ P5))) → (P5 → P1))) ((fun (h2 : (P1 ∨ P5)) => ((And.intro (h0 : (P5 → P1)) (h2 : (P1 ∨ P5))) : ((P5 → P1) ∧ (P1 ∨ P5)))) : ((P1 ∨ P5) → ((P5 → P1) ∧ (P1 ∨ P5))))) : (P5 → P1))
end GeneratedProof44
namespace GeneratedProof45
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : P0) (h1 : ((P7 → P4) → P2)) (h2 : P5) (h3 : (False ∧ False)) : ((((P2 ∧ P2) ∨ ((P7 → P4) → P2)) ∨ (P6 ∨ P3)) ∧ ((P7 → P4) → P2)) := ((And.intro ((Or.inl ((Or.inr (h1 : ((P7 → P4) → P2))) : ((P2 ∧ P2) ∨ ((P7 → P4) → P2)))) : (((P2 ∧ P2) ∨ ((P7 → P4) → P2)) ∨ (P6 ∨ P3))) ((And.left ((And.intro ((((fun (h4 : P0) => (h1 : ((P7 → P4) → P2))) : (P0 → ((P7 → P4) → P2))) (h0 : P0)) : ((P7 → P4) → P2)) ((fun (h4 : P7) => (h0 : P0)) : (P7 → P0))) : (((P7 → P4) → P2) ∧ (P7 → P0)))) : ((P7 → P4) → P2))) : ((((P2 ∧ P2) ∨ ((P7 → P4) → P2)) ∨ (P6 ∨ P3)) ∧ ((P7 → P4) → P2)))
end GeneratedProof45
namespace GeneratedProof46
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) : ((P5 ∨ ((P0 → False) → (P0 → False))) ∨ False) := ((And.left ((And.intro ((Or.inl ((Or.inr ((fun (h0 : (P0 → False)) => (h0 : (P0 → False))) : ((P0 → False) → (P0 → False)))) : (P5 ∨ ((P0 → False) → (P0 → False))))) : ((P5 ∨ ((P0 → False) → (P0 → False))) ∨ False)) ((((fun (h0 : (P7 → P7)) => (h0 : (P7 → P7))) : ((P7 → P7) → (P7 → P7))) ((fun (h0 : P7) => (h0 : P7)) : (P7 → P7))) : (P7 → P7))) : (((P5 ∨ ((P0 → False) → (P0 → False))) ∨ False) ∧ (P7 → P7)))) : ((P5 ∨ ((P0 → False) → (P0 → False))) ∨ False))
end GeneratedProof46
namespace GeneratedProof47
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : P3) (h1 : P4) (h2 : (P3 ∧ (P3 ∧ False))) : P4 := (h1 : P4)
end GeneratedProof47
namespace GeneratedProof48
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : False) : False := (h0 : False)
end GeneratedProof48
namespace GeneratedProof49
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : P0) : P0 := ((Or.elim ((Or.inl (h0 : P0)) : (P0 ∨ P4)) (fun (h1 : P0) => (h0 : P0)) (fun (h1 : P4) => (h0 : P0))) : P0)
end GeneratedProof49
namespace GeneratedProof50
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : False) : False := ((((fun (h1 : False) => ((Or.elim ((Or.inl ((Or.inr (h1 : False)) : (False ∨ False))) : ((False ∨ False) ∨ P1)) (fun (h2 : (False ∨ False)) => (h0 : False)) (fun (h2 : P1) => (h0 : False))) : False)) : (False → False)) ((Or.elim ((Or.inl ((((fun (h1 : False) => (h0 : False)) : (False → False)) (h0 : False)) : False)) : (False ∨ P7)) (fun (h1 : False) => (h0 : False)) (fun (h1 : P7) => (h0 : False))) : False)) : False)
end GeneratedProof50
namespace GeneratedProof51
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : ((P4 ∨ False) ∨ P1)) : ((P7 ∨ P2) ∨ ((((P4 ∨ False) ∨ P1) ∨ (P2 ∨ P3)) ∨ P2)) := ((Or.inr ((Or.inl ((Or.inl (h0 : ((P4 ∨ False) ∨ P1))) : (((P4 ∨ False) ∨ P1) ∨ (P2 ∨ P3)))) : ((((P4 ∨ False) ∨ P1) ∨ (P2 ∨ P3)) ∨ P2))) : ((P7 ∨ P2) ∨ ((((P4 ∨ False) ∨ P1) ∨ (P2 ∨ P3)) ∨ P2)))
end GeneratedProof51
namespace GeneratedProof52
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : P4) (h1 : ((P0 ∨ P1) ∧ P0)) : ((P0 ∨ P1) ∧ P0) := (h1 : ((P0 ∨ P1) ∧ P0))
end GeneratedProof52
namespace GeneratedProof53
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : (P3 ∨ P6)) (h1 : False) (h2 : P0) : (False ∧ (P5 ∨ False)) := ((((fun (h3 : False) => ((And.intro ((((fun (h4 : False) => (h3 : False)) : (False → False)) (h1 : False)) : False) ((Or.inr (h1 : False)) : (P5 ∨ False))) : (False ∧ (P5 ∨ False)))) : (False → (False ∧ (P5 ∨ False)))) ((And.left ((And.intro ((((fun (h3 : P0) => (h1 : False)) : (P0 → False)) (h2 : P0)) : False) ((And.intro (h0 : (P3 ∨ P6)) (h2 : P0)) : ((P3 ∨ P6) ∧ P0))) : (False ∧ ((P3 ∨ P6) ∧ P0)))) : False)) : (False ∧ (P5 ∨ False)))
end GeneratedProof53
namespace GeneratedProof54
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) : (P3 → P3) := ((And.left ((And.intro ((And.left ((And.intro ((fun (h0 : P3) => (h0 : P3)) : (P3 → P3)) ((fun (h0 : (P5 ∧ P2)) => (h0 : (P5 ∧ P2))) : ((P5 ∧ P2) → (P5 ∧ P2)))) : ((P3 → P3) ∧ ((P5 ∧ P2) → (P5 ∧ P2))))) : (P3 → P3)) ((Or.inr ((And.intro ((fun (h0 : False) => (h0 : False)) : (False → False)) ((fun (h0 : (False ∨ P7)) => (h0 : (False ∨ P7))) : ((False ∨ P7) → (False ∨ P7)))) : ((False → False) ∧ ((False ∨ P7) → (False ∨ P7))))) : (P3 ∨ ((False → False) ∧ ((False ∨ P7) → (False ∨ P7)))))) : ((P3 → P3) ∧ (P3 ∨ ((False → False) ∧ ((False ∨ P7) → (False ∨ P7))))))) : (P3 → P3))
end GeneratedProof54
namespace GeneratedProof55
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) : (P5 ∨ ((P2 → P2) ∨ P5)) := ((Or.inr ((Or.inl ((fun (h0 : P2) => (h0 : P2)) : (P2 → P2))) : ((P2 → P2) ∨ P5))) : (P5 ∨ ((P2 → P2) ∨ P5)))
end GeneratedProof55
namespace GeneratedProof56
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : ((P6 → P7) ∧ False)) (h1 : (P4 → (False ∨ P1))) (h2 : (False ∨ P2)) (h3 : P5) : ((P6 → P7) ∧ False) := (h0 : ((P6 → P7) ∧ False))
end GeneratedProof56
namespace GeneratedProof57
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : ((False → P2) → P1)) (h1 : P0) (h2 : False) (h3 : P5) : P5 := (h3 : P5)
end GeneratedProof57
namespace GeneratedProof58
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : P6) (h1 : P0) (h2 : False) : P6 := ((((fun (h3 : (((False → P5) ∨ False) ∧ P6)) => ((Or.elim ((Or.inl ((Or.inl (h2 : False)) : (False ∨ (P2 → P5)))) : ((False ∨ (P2 → P5)) ∨ P5)) (fun (h4 : (False ∨ (P2 → P5))) => (h0 : P6)) (fun (h4 : P5) => (h0 : P6))) : P6)) : ((((False → P5) ∨ False) ∧ P6) → P6)) ((And.intro ((Or.inr (h2 : False)) : ((False → P5) ∨ False)) ((Or.elim ((Or.inl (h2 : False)) : (False ∨ P0)) (fun (h3 : False) => (h0 : P6)) (fun (h3 : P0) => (h0 : P6))) : P6)) : (((False → P5) ∨ False) ∧ P6))) : P6)
end GeneratedProof58
namespace GeneratedProof59
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : P6) (h1 : ((P7 ∧ P0) ∧ (P3 → P7))) : ((P7 ∨ P6) ∨ (P0 → P6)) := ((And.left ((And.intro ((Or.inr ((fun (h2 : P0) => (h0 : P6)) : (P0 → P6))) : ((P7 ∨ P6) ∨ (P0 → P6))) ((Or.inl ((And.intro (h0 : P6) (h1 : ((P7 ∧ P0) ∧ (P3 → P7)))) : (P6 ∧ ((P7 ∧ P0) ∧ (P3 → P7))))) : ((P6 ∧ ((P7 ∧ P0) ∧ (P3 → P7))) ∨ (P4 → False)))) : (((P7 ∨ P6) ∨ (P0 → P6)) ∧ ((P6 ∧ ((P7 ∧ P0) ∧ (P3 → P7))) ∨ (P4 → False))))) : ((P7 ∨ P6) ∨ (P0 → P6)))
end GeneratedProof59
namespace GeneratedProof60
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : P0) : P0 := ((Or.elim ((Or.inl ((Or.inr (h0 : P0)) : (P6 ∨ P0))) : ((P6 ∨ P0) ∨ P3)) (fun (h1 : (P6 ∨ P0)) => (h0 : P0)) (fun (h1 : P3) => (h0 : P0))) : P0)
end GeneratedProof60
namespace GeneratedProof61
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : ((P1 ∧ P3) → P5)) (h1 : P7) : P7 := (h1 : P7)
end GeneratedProof61
namespace GeneratedProof62
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : ((P3 ∨ P6) → (P6 ∧ P4))) (h1 : P1) : (((P0 ∨ P7) → P1) ∧ (P1 ∧ P1)) := ((And.intro ((fun (h2 : (P0 ∨ P7)) => ((And.left ((And.intro (h1 : P1) (h0 : ((P3 ∨ P6) → (P6 ∧ P4)))) : (P1 ∧ ((P3 ∨ P6) → (P6 ∧ P4))))) : P1)) : ((P0 ∨ P7) → P1)) ((And.intro ((And.left ((And.intro (h1 : P1) (h1 : P1)) : (P1 ∧ P1))) : P1) ((Or.elim ((Or.inl (h0 : ((P3 ∨ P6) → (P6 ∧ P4)))) : (((P3 ∨ P6) → (P6 ∧ P4)) ∨ P4)) (fun (h2 : ((P3 ∨ P6) → (P6 ∧ P4))) => (h1 : P1)) (fun (h2 : P4) => (h1 : P1))) : P1)) : (P1 ∧ P1))) : (((P0 ∨ P7) → P1) ∧ (P1 ∧ P1)))
end GeneratedProof62
namespace GeneratedProof63
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : P0) (h1 : (P1 ∨ P5)) (h2 : ((P5 → P3) → P5)) (h3 : P3) : ((P5 ∨ P2) ∨ (P1 ∨ P5)) := ((((fun (h4 : ((P1 ∨ P5) ∨ P4)) => ((Or.inr (h1 : (P1 ∨ P5))) : ((P5 ∨ P2) ∨ (P1 ∨ P5)))) : (((P1 ∨ P5) ∨ P4) → ((P5 ∨ P2) ∨ (P1 ∨ P5)))) ((Or.inl (h1 : (P1 ∨ P5))) : ((P1 ∨ P5) ∨ P4))) : ((P5 ∨ P2) ∨ (P1 ∨ P5)))
end GeneratedProof63
namespace GeneratedProof64
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) : ((P6 ∨ P4) → (P6 ∨ P4)) := ((fun (h0 : (P6 ∨ P4)) => (h0 : (P6 ∨ P4))) : ((P6 ∨ P4) → (P6 ∨ P4)))
end GeneratedProof64
namespace GeneratedProof65
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) : (((False ∧ P7) ∨ (P1 → P1)) ∧ (((P5 → P5) ∨ P5) ∧ ((P5 ∧ P4) → (P5 ∧ P4)))) := ((And.intro ((Or.inr ((And.left ((And.intro ((fun (h0 : P1) => (h0 : P1)) : (P1 → P1)) ((fun (h0 : (P5 ∧ P6)) => (h0 : (P5 ∧ P6))) : ((P5 ∧ P6) → (P5 ∧ P6)))) : ((P1 → P1) ∧ ((P5 ∧ P6) → (P5 ∧ P6))))) : (P1 → P1))) : ((False ∧ P7) ∨ (P1 → P1))) ((And.intro ((Or.inl ((fun (h0 : P5) => (h0 : P5)) : (P5 → P5))) : ((P5 → P5) ∨ P5)) ((((fun (h0 : ((P5 ∧ P4) → (P5 ∧ P4))) => (h0 : ((P5 ∧ P4) → (P5 ∧ P4)))) : (((P5 ∧ P4) → (P5 ∧ P4)) → ((P5 ∧ P4) → (P5 ∧ P4)))) ((fun (h0 : (P5 ∧ P4)) => (h0 : (P5 ∧ P4))) : ((P5 ∧ P4) → (P5 ∧ P4)))) : ((P5 ∧ P4) → (P5 ∧ P4)))) : (((P5 → P5) ∨ P5) ∧ ((P5 ∧ P4) → (P5 ∧ P4))))) : (((False ∧ P7) ∨ (P1 → P1)) ∧ (((P5 → P5) ∨ P5) ∧ ((P5 ∧ P4) → (P5 ∧ P4)))))
end GeneratedProof65
namespace GeneratedProof66
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : ((P2 ∨ False) → P2)) (h1 : False) (h2 : P3) (h3 : False) : (P3 ∨ ((P2 ∨ False) → P2)) := ((Or.inr ((And.left ((And.intro (h0 : ((P2 ∨ False) → P2)) ((Or.inl (h2 : P3)) : (P3 ∨ (P6 ∨ P0)))) : (((P2 ∨ False) → P2) ∧ (P3 ∨ (P6 ∨ P0))))) : ((P2 ∨ False) → P2))) : (P3 ∨ ((P2 ∨ False) → P2)))
end GeneratedProof66
namespace GeneratedProof67
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : ((P1 ∨ False) ∨ P3)) (h1 : ((P6 → P7) → P3)) (h2 : P1) : ((P6 → P7) → P3) := (h1 : ((P6 → P7) → P3))
end GeneratedProof67
namespace GeneratedProof68
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : P3) (h1 : P4) (h2 : ((P6 → P1) ∨ (P1 ∨ P6))) (h3 : ((P1 ∨ P7) → (P2 → P2))) : (P4 ∧ P3) := ((And.intro (h1 : P4) ((((fun (h4 : P3) => ((Or.elim ((Or.inl (h4 : P3)) : (P3 ∨ P2)) (fun (h5 : P3) => (h0 : P3)) (fun (h5 : P2) => (h0 : P3))) : P3)) : (P3 → P3)) ((And.left ((And.intro (h0 : P3) (h2 : ((P6 → P1) ∨ (P1 ∨ P6)))) : (P3 ∧ ((P6 → P1) ∨ (P1 ∨ P6))))) : P3)) : P3)) : (P4 ∧ P3))
end GeneratedProof68
namespace GeneratedProof69
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : P5) (h1 : P5) (h2 : (P6 ∧ (P6 ∧ P5))) : P5 := ((((fun (h3 : P5) => ((Or.elim ((Or.inl ((And.left ((And.intro (h1 : P5) (h3 : P5)) : (P5 ∧ P5))) : P5)) : (P5 ∨ P4)) (fun (h4 : P5) => (h0 : P5)) (fun (h4 : P4) => (h0 : P5))) : P5)) : (P5 → P5)) ((And.left ((And.intro ((((fun (h3 : P5) => (h0 : P5)) : (P5 → P5)) (h1 : P5)) : P5) ((And.intro (h1 : P5) (h2 : (P6 ∧ (P6 ∧ P5)))) : (P5 ∧ (P6 ∧ (P6 ∧ P5))))) : (P5 ∧ (P5 ∧ (P6 ∧ (P6 ∧ P5)))))) : P5)) : P5)
end GeneratedProof69
namespace GeneratedProof70
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : P5) (h1 : P7) (h2 : (P7 ∧ (P4 ∧ False))) : ((P5 ∧ P1) → (P7 ∧ (P4 ∧ False))) := ((And.left ((And.intro ((And.left ((And.intro ((fun (h3 : (P5 ∧ P1)) => (h2 : (P7 ∧ (P4 ∧ False)))) : ((P5 ∧ P1) → (P7 ∧ (P4 ∧ False)))) ((((fun (h3 : P5) => (h3 : P5)) : (P5 → P5)) (h0 : P5)) : P5)) : (((P5 ∧ P1) → (P7 ∧ (P4 ∧ False))) ∧ P5))) : ((P5 ∧ P1) → (P7 ∧ (P4 ∧ False)))) (h0 : P5)) : (((P5 ∧ P1) → (P7 ∧ (P4 ∧ False))) ∧ P5))) : ((P5 ∧ P1) → (P7 ∧ (P4 ∧ False))))
end GeneratedProof70
namespace GeneratedProof71
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : ((P1 ∧ P4) → P0)) (h1 : P7) : (((P1 ∧ P4) → P0) ∧ P7) := ((And.intro (h0 : ((P1 ∧ P4) → P0)) (h1 : P7)) : (((P1 ∧ P4) → P0) ∧ P7))
end GeneratedProof71
namespace GeneratedProof72
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : P5) : P5 := (h0 : P5)
end GeneratedProof72
namespace GeneratedProof73
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : (False ∨ (P7 ∨ P1))) (h1 : (P7 ∧ (P6 ∨ P5))) (h2 : False) (h3 : P6) : ((P1 ∧ P0) ∨ (P6 ∨ (P0 ∧ False))) := ((And.left ((And.intro ((Or.inr ((Or.inl (h3 : P6)) : (P6 ∨ (P0 ∧ False)))) : ((P1 ∧ P0) ∨ (P6 ∨ (P0 ∧ False)))) ((Or.elim ((Or.inl ((fun (h4 : (P6 → P5)) => (h3 : P6)) : ((P6 → P5) → P6))) : (((P6 → P5) → P6) ∨ False)) (fun (h4 : ((P6 → P5) → P6)) => (h3 : P6)) (fun (h4 : False) => (h3 : P6))) : P6)) : (((P1 ∧ P0) ∨ (P6 ∨ (P0 ∧ False))) ∧ P6))) : ((P1 ∧ P0) ∨ (P6 ∨ (P0 ∧ False))))
end GeneratedProof73
namespace GeneratedProof74
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : P6) (h1 : (P3 ∧ P7)) (h2 : False) (h3 : (P2 ∨ (P7 → P2))) : ((P7 ∧ P5) ∨ (P6 ∨ (P2 → P1))) := ((Or.inr ((Or.inl ((Or.elim ((Or.inl (h0 : P6)) : (P6 ∨ P4)) (fun (h4 : P6) => (h0 : P6)) (fun (h4 : P4) => (h0 : P6))) : P6)) : (P6 ∨ (P2 → P1)))) : ((P7 ∧ P5) ∨ (P6 ∨ (P2 → P1))))
end GeneratedProof74
namespace GeneratedProof75
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : (P2 ∧ (P2 → P7))) (h1 : (P6 → (P0 ∨ False))) (h2 : ((P7 → P7) → (False ∨ P5))) : (P6 → (P0 ∨ False)) := (h1 : (P6 → (P0 ∨ False)))
end GeneratedProof75
namespace GeneratedProof76
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : ((P5 ∨ P0) ∧ P2)) : ((P5 ∨ P0) ∧ P2) := ((Or.elim ((Or.inl ((And.left ((And.intro ((fun (h1 : False) => (h0 : ((P5 ∨ P0) ∧ P2))) : (False → ((P5 ∨ P0) ∧ P2))) ((Or.inl (h0 : ((P5 ∨ P0) ∧ P2))) : (((P5 ∨ P0) ∧ P2) ∨ (P1 → False)))) : ((False → ((P5 ∨ P0) ∧ P2)) ∧ (((P5 ∨ P0) ∧ P2) ∨ (P1 → False))))) : (False → ((P5 ∨ P0) ∧ P2)))) : ((False → ((P5 ∨ P0) ∧ P2)) ∨ P1)) (fun (h1 : (False → ((P5 ∨ P0) ∧ P2))) => (h0 : ((P5 ∨ P0) ∧ P2))) (fun (h1 : P1) => (h0 : ((P5 ∨ P0) ∧ P2)))) : ((P5 ∨ P0) ∧ P2))
end GeneratedProof76
namespace GeneratedProof77
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : (P5 ∧ False)) (h1 : P0) : (P5 ∧ False) := ((((fun (h2 : ((P2 ∨ P4) ∨ P0)) => (h0 : (P5 ∧ False))) : (((P2 ∨ P4) ∨ P0) → (P5 ∧ False))) ((Or.inr (h1 : P0)) : ((P2 ∨ P4) ∨ P0))) : (P5 ∧ False))
end GeneratedProof77
namespace GeneratedProof78
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : P6) (h1 : P6) (h2 : (P6 ∨ P0)) (h3 : P2) : P6 := (h1 : P6)
end GeneratedProof78
namespace GeneratedProof79
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : P6) (h1 : P6) (h2 : (P6 ∨ P0)) (h3 : P2) : P6 := (h1 : P6)
end GeneratedProof79
namespace GeneratedProof80
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) : (P0 → P0) := ((fun (h0 : P0) => ((((fun (h1 : P0) => (h1 : P0)) : (P0 → P0)) (h0 : P0)) : P0)) : (P0 → P0))
end GeneratedProof80
namespace GeneratedProof81
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : ((P5 ∨ P5) ∧ (P0 ∧ P7))) (h1 : (P7 ∨ (P1 → P3))) (h2 : P1) : (((P5 ∨ P5) ∧ (P0 ∧ P7)) ∨ (P0 ∨ P2)) := ((Or.inl ((And.left ((And.intro (h0 : ((P5 ∨ P5) ∧ (P0 ∧ P7))) ((Or.inl (h0 : ((P5 ∨ P5) ∧ (P0 ∧ P7)))) : (((P5 ∨ P5) ∧ (P0 ∧ P7)) ∨ (False ∧ P0)))) : (((P5 ∨ P5) ∧ (P0 ∧ P7)) ∧ (((P5 ∨ P5) ∧ (P0 ∧ P7)) ∨ (False ∧ P0))))) : ((P5 ∨ P5) ∧ (P0 ∧ P7)))) : (((P5 ∨ P5) ∧ (P0 ∧ P7)) ∨ (P0 ∨ P2)))
end GeneratedProof81
namespace GeneratedProof82
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : (P3 ∨ False)) (h1 : False) (h2 : ((P5 ∧ P7) ∨ (P7 → P6))) : ((P5 ∧ P7) ∨ (P7 → P6)) := (h2 : ((P5 ∧ P7) ∨ (P7 → P6)))
end GeneratedProof82
namespace GeneratedProof83
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) : (((P2 → P2) ∧ ((False → False) ∨ P1)) ∧ ((P4 → P4) ∨ ((P4 ∧ P0) ∨ (P1 → P1)))) := ((And.intro ((And.intro ((fun (h0 : P2) => (h0 : P2)) : (P2 → P2)) ((Or.inl ((fun (h0 : False) => (h0 : False)) : (False → False))) : ((False → False) ∨ P1))) : ((P2 → P2) ∧ ((False → False) ∨ P1))) ((((fun (h0 : ((P4 ∧ P0) ∨ (P1 → P1))) => ((Or.inr (h0 : ((P4 ∧ P0) ∨ (P1 → P1)))) : ((P4 → P4) ∨ ((P4 ∧ P0) ∨ (P1 → P1))))) : (((P4 ∧ P0) ∨ (P1 → P1)) → ((P4 → P4) ∨ ((P4 ∧ P0) ∨ (P1 → P1))))) ((Or.inr ((fun (h0 : P1) => (h0 : P1)) : (P1 → P1))) : ((P4 ∧ P0) ∨ (P1 → P1)))) : ((P4 → P4) ∨ ((P4 ∧ P0) ∨ (P1 → P1))))) : (((P2 → P2) ∧ ((False → False) ∨ P1)) ∧ ((P4 → P4) ∨ ((P4 ∧ P0) ∨ (P1 → P1)))))
end GeneratedProof83
namespace GeneratedProof84
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : ((P2 ∧ P2) ∨ P2)) (h1 : P4) : ((P2 ∧ P2) ∨ P2) := ((Or.elim ((Or.inl ((And.left ((And.intro ((((fun (h2 : ((P2 ∧ P2) ∨ P2)) => (h2 : ((P2 ∧ P2) ∨ P2))) : (((P2 ∧ P2) ∨ P2) → ((P2 ∧ P2) ∨ P2))) (h0 : ((P2 ∧ P2) ∨ P2))) : ((P2 ∧ P2) ∨ P2)) ((Or.elim ((Or.inl (h1 : P4)) : (P4 ∨ P1)) (fun (h2 : P4) => (h1 : P4)) (fun (h2 : P1) => (h1 : P4))) : P4)) : (((P2 ∧ P2) ∨ P2) ∧ P4))) : ((P2 ∧ P2) ∨ P2))) : (((P2 ∧ P2) ∨ P2) ∨ P7)) (fun (h2 : ((P2 ∧ P2) ∨ P2)) => (h0 : ((P2 ∧ P2) ∨ P2))) (fun (h2 : P7) => (h0 : ((P2 ∧ P2) ∨ P2)))) : ((P2 ∧ P2) ∨ P2))
end GeneratedProof84
namespace GeneratedProof85
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : P1) (h1 : P5) (h2 : P1) (h3 : (P6 ∨ P7)) : ((False ∨ False) → ((P1 ∧ P1) ∧ (P6 ∨ P7))) := ((fun (h4 : (False ∨ False)) => ((And.intro ((And.intro (h2 : P1) (h0 : P1)) : (P1 ∧ P1)) ((And.left ((And.intro (h3 : (P6 ∨ P7)) (h0 : P1)) : ((P6 ∨ P7) ∧ P1))) : (P6 ∨ P7))) : ((P1 ∧ P1) ∧ (P6 ∨ P7)))) : ((False ∨ False) → ((P1 ∧ P1) ∧ (P6 ∨ P7))))
end GeneratedProof85
namespace GeneratedProof86
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : P5) : (P5 ∨ P5) := ((Or.inr ((And.left ((And.intro (h0 : P5) (h0 : P5)) : (P5 ∧ P5))) : P5)) : (P5 ∨ P5))
end GeneratedProof86
namespace GeneratedProof87
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : P6) (h1 : P6) (h2 : (P6 ∨ (P2 ∨ P0))) : ((P5 ∧ False) → P6) := ((fun (h3 : (P5 ∧ False)) => ((Or.elim ((Or.inl (h2 : (P6 ∨ (P2 ∨ P0)))) : ((P6 ∨ (P2 ∨ P0)) ∨ P5)) (fun (h4 : (P6 ∨ (P2 ∨ P0))) => (h0 : P6)) (fun (h4 : P5) => (h0 : P6))) : P6)) : ((P5 ∧ False) → P6))
end GeneratedProof87
namespace GeneratedProof88
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : P5) (h1 : ((P2 ∧ P0) → (P1 ∨ P4))) : ((P2 ∧ P0) → (P1 ∨ P4)) := (h1 : ((P2 ∧ P0) → (P1 ∨ P4)))
end GeneratedProof88
namespace GeneratedProof89
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : P0) : P0 := (h0 : P0)
end GeneratedProof89
namespace GeneratedProof90
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : ((P1 ∧ P0) → P0)) (h1 : ((P6 → P6) ∧ (P7 ∧ P7))) (h2 : False) (h3 : (P5 ∨ (False → P7))) : ((P0 → False) ∨ ((P1 ∧ P0) → P0)) := ((And.left ((And.intro ((((fun (h4 : (False → False)) => ((Or.inr (h0 : ((P1 ∧ P0) → P0))) : ((P0 → False) ∨ ((P1 ∧ P0) → P0)))) : ((False → False) → ((P0 → False) ∨ ((P1 ∧ P0) → P0)))) ((fun (h4 : False) => (h4 : False)) : (False → False))) : ((P0 → False) ∨ ((P1 ∧ P0) → P0))) ((Or.inl (h3 : (P5 ∨ (False → P7)))) : ((P5 ∨ (False → P7)) ∨ P3))) : (((P0 → False) ∨ ((P1 ∧ P0) → P0)) ∧ ((P5 ∨ (False → P7)) ∨ P3)))) : ((P0 → False) ∨ ((P1 ∧ P0) → P0)))
end GeneratedProof90
namespace GeneratedProof91
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : P1) (h1 : (P2 ∨ (False ∧ P3))) (h2 : ((False ∨ P4) → (P6 → P6))) (h3 : (P7 ∧ False)) : ((False ∨ P4) → (P6 → P6)) := (h2 : ((False ∨ P4) → (P6 → P6)))
end GeneratedProof91
namespace GeneratedProof92
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) : ((P1 ∨ (((P4 ∧ P2) → (P4 ∧ P2)) ∧ ((P5 → P3) → (P5 → P3)))) ∧ ((((P5 → P3) → (P5 → P3)) ∨ (P4 ∧ False)) ∧ ((False ∧ P5) → (False ∧ P5)))) := ((And.intro ((Or.inr ((And.intro ((fun (h0 : (P4 ∧ P2)) => (h0 : (P4 ∧ P2))) : ((P4 ∧ P2) → (P4 ∧ P2))) ((fun (h0 : (P5 → P3)) => (h0 : (P5 → P3))) : ((P5 → P3) → (P5 → P3)))) : (((P4 ∧ P2) → (P4 ∧ P2)) ∧ ((P5 → P3) → (P5 → P3))))) : (P1 ∨ (((P4 ∧ P2) → (P4 ∧ P2)) ∧ ((P5 → P3) → (P5 → P3))))) ((And.intro ((Or.inl ((fun (h0 : (P5 → P3)) => (h0 : (P5 → P3))) : ((P5 → P3) → (P5 → P3)))) : (((P5 → P3) → (P5 → P3)) ∨ (P4 ∧ False))) ((((fun (h0 : ((False ∧ P5) → (False ∧ P5))) => (h0 : ((False ∧ P5) → (False ∧ P5)))) : (((False ∧ P5) → (False ∧ P5)) → ((False ∧ P5) → (False ∧ P5)))) ((fun (h0 : (False ∧ P5)) => (h0 : (False ∧ P5))) : ((False ∧ P5) → (False ∧ P5)))) : ((False ∧ P5) → (False ∧ P5)))) : ((((P5 → P3) → (P5 → P3)) ∨ (P4 ∧ False)) ∧ ((False ∧ P5) → (False ∧ P5))))) : ((P1 ∨ (((P4 ∧ P2) → (P4 ∧ P2)) ∧ ((P5 → P3) → (P5 → P3)))) ∧ ((((P5 → P3) → (P5 → P3)) ∨ (P4 ∧ False)) ∧ ((False ∧ P5) → (False ∧ P5)))))
end GeneratedProof92
namespace GeneratedProof93
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : P3) (h1 : ((P2 → P7) → (P7 ∨ P1))) (h2 : P7) (h3 : ((P3 → P1) ∧ (P3 ∨ P5))) : ((((P3 → P1) ∧ (P3 ∨ P5)) ∧ ((P3 → P1) ∧ (P3 ∨ P5))) ∧ ((P2 → P7) → (P7 ∨ P1))) := ((And.intro ((And.left ((And.intro ((And.intro (h3 : ((P3 → P1) ∧ (P3 ∨ P5))) (h3 : ((P3 → P1) ∧ (P3 ∨ P5)))) : (((P3 → P1) ∧ (P3 ∨ P5)) ∧ ((P3 → P1) ∧ (P3 ∨ P5)))) (h3 : ((P3 → P1) ∧ (P3 ∨ P5)))) : ((((P3 → P1) ∧ (P3 ∨ P5)) ∧ ((P3 → P1) ∧ (P3 ∨ P5))) ∧ ((P3 → P1) ∧ (P3 ∨ P5))))) : (((P3 → P1) ∧ (P3 ∨ P5)) ∧ ((P3 → P1) ∧ (P3 ∨ P5)))) (h1 : ((P2 → P7) → (P7 ∨ P1)))) : ((((P3 → P1) ∧ (P3 ∨ P5)) ∧ ((P3 → P1) ∧ (P3 ∨ P5))) ∧ ((P2 → P7) → (P7 ∨ P1))))
end GeneratedProof93
namespace GeneratedProof94
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : ((False ∧ P5) → P1)) (h1 : P7) : (((False ∧ P5) → P1) ∨ P2) := ((Or.inl (h0 : ((False ∧ P5) → P1))) : (((False ∧ P5) → P1) ∨ P2))
end GeneratedProof94
namespace GeneratedProof95
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) : (P5 → P5) := ((And.left ((And.intro ((((fun (h0 : (P5 → P5)) => ((Or.elim ((Or.inl (h0 : (P5 → P5))) : ((P5 → P5) ∨ P0)) (fun (h1 : (P5 → P5)) => (h0 : (P5 → P5))) (fun (h1 : P0) => (h0 : (P5 → P5)))) : (P5 → P5))) : ((P5 → P5) → (P5 → P5))) ((And.left ((And.intro ((fun (h0 : P5) => (h0 : P5)) : (P5 → P5)) ((fun (h0 : P1) => (h0 : P1)) : (P1 → P1))) : ((P5 → P5) ∧ (P1 → P1)))) : (P5 → P5))) : (P5 → P5)) ((And.intro ((fun (h0 : False) => (h0 : False)) : (False → False)) ((And.intro ((fun (h0 : P1) => (h0 : P1)) : (P1 → P1)) ((fun (h0 : (P0 ∧ P0)) => (h0 : (P0 ∧ P0))) : ((P0 ∧ P0) → (P0 ∧ P0)))) : ((P1 → P1) ∧ ((P0 ∧ P0) → (P0 ∧ P0))))) : ((False → False) ∧ ((P1 → P1) ∧ ((P0 ∧ P0) → (P0 ∧ P0)))))) : ((P5 → P5) ∧ ((False → False) ∧ ((P1 → P1) ∧ ((P0 ∧ P0) → (P0 ∧ P0))))))) : (P5 → P5))
end GeneratedProof95
namespace GeneratedProof96
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : ((P3 ∨ P5) ∧ P2)) (h1 : P4) (h2 : (P1 ∧ (P3 ∨ False))) : (P1 ∧ (P3 ∨ False)) := (h2 : (P1 ∧ (P3 ∨ False)))
end GeneratedProof96
namespace GeneratedProof97
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : ((P3 ∨ P4) ∧ False)) (h1 : P1) (h2 : False) : ((P0 ∨ P3) → (P1 ∧ P1)) := ((And.left ((And.intro ((fun (h3 : (P0 ∨ P3)) => ((And.intro (h1 : P1) (h1 : P1)) : (P1 ∧ P1))) : ((P0 ∨ P3) → (P1 ∧ P1))) (h1 : P1)) : (((P0 ∨ P3) → (P1 ∧ P1)) ∧ P1))) : ((P0 ∨ P3) → (P1 ∧ P1)))
end GeneratedProof97
namespace GeneratedProof98
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) : (P5 → P5) := ((And.left ((And.intro ((And.left ((And.intro ((fun (h0 : P5) => (h0 : P5)) : (P5 → P5)) ((Or.inl ((fun (h0 : (P1 ∨ P6)) => (h0 : (P1 ∨ P6))) : ((P1 ∨ P6) → (P1 ∨ P6)))) : (((P1 ∨ P6) → (P1 ∨ P6)) ∨ P5))) : ((P5 → P5) ∧ (((P1 ∨ P6) → (P1 ∨ P6)) ∨ P5)))) : (P5 → P5)) ((And.left ((And.intro ((Or.inl ((fun (h0 : False) => (h0 : False)) : (False → False))) : ((False → False) ∨ (P5 → P5))) ((fun (h0 : (False ∨ P7)) => (h0 : (False ∨ P7))) : ((False ∨ P7) → (False ∨ P7)))) : (((False → False) ∨ (P5 → P5)) ∧ ((False ∨ P7) → (False ∨ P7))))) : ((False → False) ∨ (P5 → P5)))) : ((P5 → P5) ∧ ((False → False) ∨ (P5 → P5))))) : (P5 → P5))
end GeneratedProof98
namespace GeneratedProof99
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : P3) (h1 : ((P2 ∨ False) → (P6 → P1))) : ((P2 ∨ False) → (P6 → P1)) := ((Or.elim ((Or.inl ((Or.inl ((((fun (h2 : ((P2 ∨ False) → (P6 → P1))) => (h2 : ((P2 ∨ False) → (P6 → P1)))) : (((P2 ∨ False) → (P6 → P1)) → ((P2 ∨ False) → (P6 → P1)))) (h1 : ((P2 ∨ False) → (P6 → P1)))) : ((P2 ∨ False) → (P6 → P1)))) : (((P2 ∨ False) → (P6 → P1)) ∨ (P0 ∨ False)))) : ((((P2 ∨ False) → (P6 → P1)) ∨ (P0 ∨ False)) ∨ P2)) (fun (h2 : (((P2 ∨ False) → (P6 → P1)) ∨ (P0 ∨ False))) => (h1 : ((P2 ∨ False) → (P6 → P1)))) (fun (h2 : P2) => (h1 : ((P2 ∨ False) → (P6 → P1))))) : ((P2 ∨ False) → (P6 → P1)))
end GeneratedProof99
namespace GeneratedProof100
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : P5) (h1 : ((P3 ∨ P6) ∨ P6)) (h2 : ((P0 → P3) ∧ (P1 ∧ P1))) (h3 : ((P1 ∧ P5) → P1)) : ((P2 → (P5 → ((P0 → P3) ∧ (P1 ∧ P1)))) ∨ P6) := ((Or.inl ((fun (h4 : P2) => ((fun (h5 : P5) => (h2 : ((P0 → P3) ∧ (P1 ∧ P1)))) : (P5 → ((P0 → P3) ∧ (P1 ∧ P1))))) : (P2 → (P5 → ((P0 → P3) ∧ (P1 ∧ P1)))))) : ((P2 → (P5 → ((P0 → P3) ∧ (P1 ∧ P1)))) ∨ P6))
end GeneratedProof100
namespace GeneratedProof101
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : ((P6 ∧ P3) → (P7 ∧ P7))) : ((P6 ∧ P3) → (P7 ∧ P7)) := ((Or.elim ((Or.inl ((((fun (h1 : ((P6 ∧ P3) → (P7 ∧ P7))) => ((fun (h2 : (P7 ∨ P7)) => (h0 : ((P6 ∧ P3) → (P7 ∧ P7)))) : ((P7 ∨ P7) → ((P6 ∧ P3) → (P7 ∧ P7))))) : (((P6 ∧ P3) → (P7 ∧ P7)) → ((P7 ∨ P7) → ((P6 ∧ P3) → (P7 ∧ P7))))) (h0 : ((P6 ∧ P3) → (P7 ∧ P7)))) : ((P7 ∨ P7) → ((P6 ∧ P3) → (P7 ∧ P7))))) : (((P7 ∨ P7) → ((P6 ∧ P3) → (P7 ∧ P7))) ∨ P4)) (fun (h1 : ((P7 ∨ P7) → ((P6 ∧ P3) → (P7 ∧ P7)))) => (h0 : ((P6 ∧ P3) → (P7 ∧ P7)))) (fun (h1 : P4) => (h0 : ((P6 ∧ P3) → (P7 ∧ P7))))) : ((P6 ∧ P3) → (P7 ∧ P7)))
end GeneratedProof101
namespace GeneratedProof102
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : P6) (h1 : (P5 → (P2 → P7))) (h2 : (P5 → (P3 → P0))) : ((P6 ∧ P5) → ((False ∨ P3) ∨ (False → (P6 ∧ P5)))) := ((fun (h3 : (P6 ∧ P5)) => ((Or.inr ((fun (h4 : False) => (h3 : (P6 ∧ P5))) : (False → (P6 ∧ P5)))) : ((False ∨ P3) ∨ (False → (P6 ∧ P5))))) : ((P6 ∧ P5) → ((False ∨ P3) ∨ (False → (P6 ∧ P5)))))
end GeneratedProof102
namespace GeneratedProof103
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : (P4 ∨ (P7 ∨ False))) (h1 : P1) (h2 : ((P5 ∧ P7) → P2)) (h3 : P5) : (((False → P4) → P1) ∨ (P0 → P3)) := ((Or.inl ((fun (h4 : (False → P4)) => ((Or.elim ((Or.inl (h0 : (P4 ∨ (P7 ∨ False)))) : ((P4 ∨ (P7 ∨ False)) ∨ P2)) (fun (h5 : (P4 ∨ (P7 ∨ False))) => (h1 : P1)) (fun (h5 : P2) => (h1 : P1))) : P1)) : ((False → P4) → P1))) : (((False → P4) → P1) ∨ (P0 → P3)))
end GeneratedProof103
namespace GeneratedProof104
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : P6) (h1 : ((P7 ∧ P2) ∧ P3)) : ((P3 ∨ ((P7 ∧ P2) ∧ P3)) ∨ P3) := ((Or.inl ((Or.inr ((And.left ((And.intro (h1 : ((P7 ∧ P2) ∧ P3)) (h1 : ((P7 ∧ P2) ∧ P3))) : (((P7 ∧ P2) ∧ P3) ∧ ((P7 ∧ P2) ∧ P3)))) : ((P7 ∧ P2) ∧ P3))) : (P3 ∨ ((P7 ∧ P2) ∧ P3)))) : ((P3 ∨ ((P7 ∧ P2) ∧ P3)) ∨ P3))
end GeneratedProof104
namespace GeneratedProof105
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : (False ∧ (P1 ∨ P2))) (h1 : P4) : (False ∧ (P1 ∨ P2)) := (h0 : (False ∧ (P1 ∨ P2)))
end GeneratedProof105
namespace GeneratedProof106
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : P0) (h1 : (P3 ∨ P4)) : P0 := ((And.left ((And.intro (h0 : P0) ((fun (h2 : (P5 ∧ P2)) => ((And.intro (h0 : P0) (h2 : (P5 ∧ P2))) : (P0 ∧ (P5 ∧ P2)))) : ((P5 ∧ P2) → (P0 ∧ (P5 ∧ P2))))) : (P0 ∧ ((P5 ∧ P2) → (P0 ∧ (P5 ∧ P2)))))) : P0)
end GeneratedProof106
namespace GeneratedProof107
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : P5) (h1 : P7) (h2 : ((P2 → P5) ∨ (P4 ∨ P5))) : P5 := (h0 : P5)
end GeneratedProof107
namespace GeneratedProof108
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : (P6 → (P4 → P4))) (h1 : P0) (h2 : (P2 ∧ False)) : (P6 → (P4 → P4)) := (h0 : (P6 → (P4 → P4)))
end GeneratedProof108
namespace GeneratedProof109
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : P3) : (P3 ∧ ((P3 ∨ P1) ∨ P3)) := ((And.intro ((And.left ((And.intro ((((fun (h1 : P3) => (h1 : P3)) : (P3 → P3)) (h0 : P3)) : P3) ((And.intro (h0 : P3) (h0 : P3)) : (P3 ∧ P3))) : (P3 ∧ (P3 ∧ P3)))) : P3) ((Or.inr (h0 : P3)) : ((P3 ∨ P1) ∨ P3))) : (P3 ∧ ((P3 ∨ P1) ∨ P3)))
end GeneratedProof109
namespace GeneratedProof110
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : False) (h1 : ((P6 → False) → P0)) : ((P6 → False) → P0) := (h1 : ((P6 → False) → P0))
end GeneratedProof110
namespace GeneratedProof111
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : (P1 ∧ (P0 ∨ P2))) : (((P6 → P4) ∨ (P1 ∧ (P0 ∨ P2))) ∨ (False ∧ P5)) := ((And.left ((And.intro ((Or.inl ((Or.inr (h0 : (P1 ∧ (P0 ∨ P2)))) : ((P6 → P4) ∨ (P1 ∧ (P0 ∨ P2))))) : (((P6 → P4) ∨ (P1 ∧ (P0 ∨ P2))) ∨ (False ∧ P5))) ((And.intro ((Or.inr (h0 : (P1 ∧ (P0 ∨ P2)))) : ((P4 ∧ P6) ∨ (P1 ∧ (P0 ∨ P2)))) (h0 : (P1 ∧ (P0 ∨ P2)))) : (((P4 ∧ P6) ∨ (P1 ∧ (P0 ∨ P2))) ∧ (P1 ∧ (P0 ∨ P2))))) : ((((P6 → P4) ∨ (P1 ∧ (P0 ∨ P2))) ∨ (False ∧ P5)) ∧ (((P4 ∧ P6) ∨ (P1 ∧ (P0 ∨ P2))) ∧ (P1 ∧ (P0 ∨ P2)))))) : (((P6 → P4) ∨ (P1 ∧ (P0 ∨ P2))) ∨ (False ∧ P5)))
end GeneratedProof111
namespace GeneratedProof112
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : ((P6 ∧ P4) ∧ (False ∨ P2))) (h1 : P2) (h2 : P2) : P2 := (h1 : P2)
end GeneratedProof112
namespace GeneratedProof113
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) (h0 : P0) (h1 : (P3 ∨ P4)) : (P3 ∨ P4) := ((Or.elim ((Or.inl ((And.left ((And.intro ((Or.inl (h1 : (P3 ∨ P4))) : ((P3 ∨ P4) ∨ False)) ((Or.inl (h0 : P0)) : (P0 ∨ (P6 ∨ P4)))) : (((P3 ∨ P4) ∨ False) ∧ (P0 ∨ (P6 ∨ P4))))) : ((P3 ∨ P4) ∨ False))) : (((P3 ∨ P4) ∨ False) ∨ False)) (fun (h2 : ((P3 ∨ P4) ∨ False)) => (h1 : (P3 ∨ P4))) (fun (h2 : False) => (h1 : (P3 ∨ P4)))) : (P3 ∨ P4))
end GeneratedProof113
namespace GeneratedProof114
theorem checkedProof (P0 P1 P2 P3 P4 P5 P6 P7 : Prop) : ((((P7 ∨ False) → (P7 ∨ False)) ∧ (P5 → P5)) ∨ (P6 ∨ P5)) := ((And.left ((And.intro ((Or.inl ((And.intro ((fun (h0 : (P7 ∨ False)) => (h0 : (P7 ∨ False))) : ((P7 ∨ False) → (P7 ∨ False))) ((fun (h0 : P5) => (h0 : P5)) : (P5 → P5))) : (((P7 ∨ False) → (P7 ∨ False)) ∧ (P5 → P5)))) : ((((P7 ∨ False) → (P7 ∨ False)) ∧ (P5 → P5)) ∨ (P6 ∨ P5))) ((((fun (h0 : ((False ∧ P1) → (False ∧ P1))) => ((And.intro (h0 : ((False ∧ P1) → (False ∧ P1))) (h0 : ((False ∧ P1) → (False ∧ P1)))) : (((False ∧ P1) → (False ∧ P1)) ∧ ((False ∧ P1) → (False ∧ P1))))) : (((False ∧ P1) → (False ∧ P1)) → (((False ∧ P1) → (False ∧ P1)) ∧ ((False ∧ P1) → (False ∧ P1))))) ((fun (h0 : (False ∧ P1)) => (h0 : (False ∧ P1))) : ((False ∧ P1) → (False ∧ P1)))) : (((False ∧ P1) → (False ∧ P1)) ∧ ((False ∧ P1) → (False ∧ P1))))) : (((((P7 ∨ False) → (P7 ∨ False)) ∧ (P5 → P5)) ∨ (P6 ∨ P5)) ∧ (((False ∧ P1) → (False ∧ P1)) ∧ ((False ∧ P1) → (False ∧ P1)))))) : ((((P7 ∨ False) → (P7 ∨ False)) ∧ (P5 → P5)) ∨ (P6 ∨ P5)))
end GeneratedProof114
