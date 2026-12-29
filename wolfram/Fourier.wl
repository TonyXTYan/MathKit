(* Points {x,y} and terms {k,x,y}. Time in cycles, phase in radians. *)
BeginPackage["MathKit`Fourier`"];
Lissajous::usage = "Lissajous[t,p,q,phase] evaluates two planar oscillators.";
FourierCoefficients::usage = "FourierCoefficients[samples] returns the normalised complex DFT.";
FourierPoint::usage = "FourierPoint[terms,t] sums the supplied rotating vectors.";
Begin["`Private`"];
realQ[x_] := NumberQ[N[x]] && TrueQ[Im[N[x]] == 0];
frequencyQ[k_] := IntegerQ[k] && Abs[k] < 2^53;
pointQ[z_] := ListQ[z] && Length[z] == 2 && VectorQ[z, realQ];
termQ[z_] := ListQ[z] && Length[z] == 3 && frequencyQ[First[z]] && pointQ[Rest[z]];
(* Take whole turns off the exact product, so that a large k keeps its phase.
   Scaling a machine number by 2^110 is exact, and what Round drops is below 2^-110. *)
angle[k_, t_] := 2 Pi If[InexactNumberQ[t],
  N[FractionalPart[k Round[FractionalPart[t] 2^110] / 2^110]],
  FractionalPart[k FractionalPart[t]]];
rotate[{x_, y_}, a_] := {x Cos[a] - y Sin[a], y Cos[a] + x Sin[a]};
Lissajous[t_, p_, q_, phase_:0] :=
  If[realQ[t] && frequencyQ[p] && frequencyQ[q] && realQ[phase],
    {Sin[angle[p,t] + phase], Sin[angle[q,t]]}, $Failed];

FourierCoefficients[samples_] := Module[{n = Length[samples], k, terms},
  If[!ListQ[samples] || n == 0 || !AllTrue[samples, pointQ], Return[$Failed]];
  terms = Table[
    k = If[b <= n/2, b, b - n];
    Prepend[Total[Table[
      rotate[samples[[j + 1]], -2 Pi Mod[k j, n]/n], {j, 0, n - 1}]] / n, k],
    {b, 0, n - 1}];
  If[AllTrue[terms, termQ], terms, $Failed]
];

FourierPoint[terms_, t_] := Module[{z},
  If[!realQ[t] || !ListQ[terms] || !AllTrue[terms, termQ], Return[$Failed]];
  z = {0, 0} + Total[rotate[Rest[#], angle[First[#], t]] & /@ terms];
  If[pointQ[z], z, $Failed]
];
End[];
EndPackage[];
