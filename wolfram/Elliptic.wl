(* Real complete Legendre integrals. The system functions use the parameter m = k^2. *)
BeginPackage["MathKit`Elliptic`"];
CompleteK::usage = "CompleteK[k] gives K for a real modulus k in [-1,1].";
CompleteE::usage = "CompleteE[k] gives E for a real modulus k in [-1,1].";
KFromComplement::usage = "KFromComplement[q] gives K from q = Sqrt[1-k^2] in [0,1].";
Begin["`Private`"];

validQ[x_, lo_] := NumberQ[N[x]] && TrueQ[Im[N[x]] == 0] && TrueQ[lo <= x <= 1];

(* Keep the complement throughout the numerical iteration, even if 1-q^2 rounds to 1. *)
agm[q_, second_] := Module[{a = 1., b = N[q], w = 1., r},
  If[b == 0, Return[If[second, 1., Infinity]]];
  r = If[second, (1 + b b)/2, 1.];
  While[Abs[a - b] > $MachineEpsilon a,
    If[second, r -= w ((a - b)/2)^2];
    {a, b} = {(a + b)/2, Sqrt[a b]};
    w *= 2
  ];
  Pi r/(a + b)
];

CompleteK[k_] := Which[
  !validQ[k, -1], $Failed,
  MachineNumberQ[k], agm[Sqrt[(1 - k) (1 + k)], False],
  Abs[k] == 1, Infinity,
  True, EllipticK[k^2]
];
CompleteE[k_] := Which[
  !validQ[k, -1], $Failed,
  MachineNumberQ[k], agm[Sqrt[(1 - k) (1 + k)], True],
  True, EllipticE[k^2]
];
KFromComplement[q_] := Which[
  !validQ[q, 0], $Failed,
  MachineNumberQ[q], agm[q, False],
  q == 0, Infinity,
  (* Reflect the integration angle so later numerical evaluation avoids a parameter near one. *)
  q < 1/2, EllipticK[1 - 1/q^2]/q,
  True, EllipticK[1 - q^2]
];
End[];
EndPackage[];
