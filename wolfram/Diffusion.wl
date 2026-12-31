(* Periodic Fourier modes count from zero. See docs/diffusion.md. *)
BeginPackage["MathKit`Diffusion`"];
PeriodicDiffusion::usage = "PeriodicDiffusion[shape,spacing,diffusivity] returns rate, fastest, maxRate and maxStep.";
DiffusionGain::usage = "DiffusionGain[rate,step] gives the signed forward Euler gain.";
Begin["`Private`"];
realQ[x_] := NumberQ[N[x]] && TrueQ[Im[N[x]] == 0];
positiveQ[x_] := realQ[x] && TrueQ[x > 0];

decay[sizes_,weights_,mode_] := Module[{r},
  If[!ListQ[mode] || Length[mode] != Length[sizes] ||
     !And @@ MapThread[(IntegerQ[#1] && 0 <= #1 < #2)&, {mode,sizes}], Return[$Failed]];
  r = Total[MapThread[With[{factor = 4 Sin[Pi Min[#1,#2-#1]/#2]^2}, #3 factor] &, {mode,sizes,weights}]];
  If[realQ[r], r, $Failed]
];

PeriodicDiffusion[shape_,spacing_,d_] := Module[{weights,fastest,r},
  If[!ListQ[shape] || Length[shape] == 0 || !ListQ[spacing] || Length[shape] != Length[spacing] ||
     !AllTrue[shape,(IntegerQ[#] && 2 <= # < 2^53)&] || !AllTrue[spacing,positiveQ] || !positiveQ[d],
     Return[$Failed]];
  weights = (With[{first = d/#}, first/#]&) /@ spacing;
  If[!AllTrue[weights,positiveQ], Return[$Failed]];
  fastest = Floor[shape/2];
  r = decay[shape,weights,fastest];
  If[!positiveQ[r] || !positiveQ[2/r], Return[$Failed]];
  <|"rate" -> With[{w=weights}, Function[mode,decay[shape,w,mode]]],
    "fastest" -> fastest, "maxRate" -> r, "maxStep" -> 2/r|>
];

DiffusionGain[r_,dt_] := If[realQ[r] && realQ[dt] && r >= 0 && dt >= 0 &&
  realQ[r dt], 1-r dt, $Failed];
End[];
EndPackage[];
