(* Separable systems q' = drift[p], p' = kick[q]. See docs/symplectic.md. *)
BeginPackage["MathKit`Symplectic`"];
SymplecticEulerKickStep::usage = "SymplecticEulerKickStep[d,k,q,p,h] kicks before drifting.";
SymplecticEulerDriftStep::usage = "SymplecticEulerDriftStep[d,k,q,p,h] drifts before kicking.";
VelocityVerletStep::usage = "VelocityVerletStep[d,k,q,p,h] uses a kick, drift and kick.";
PositionVerletStep::usage = "PositionVerletStep[d,k,q,p,h] uses a drift, kick and drift.";
Ruth3Step::usage = "Ruth3Step[d,k,q,p,h] takes one third-order Ruth step.";
Yoshida4Step::usage = "Yoshida4Step[d,k,q,p,h] takes one fourth-order Yoshida step.";
Yoshida6Step::usage = "Yoshida6Step[d,k,q,p,h] takes one sixth-order Yoshida step.";
Begin["`Private`"];

realQ[x_] := NumberQ[N[x]] && TrueQ[Im[N[x]] == 0];
validQ[x_,n_] := ListQ[x] && Length[x] == n && n > 0 && VectorQ[x,realQ];
step[stages_,d_,k_,q_,p_,h_] := Module[{x=q, y=p, n=Length[q], a, dt, rate, sequence},
  If[!validQ[x,n] || !validQ[y,n] || !realQ[h], Return[$Failed]];
  If[TrueQ[h == 0], Return[<|"q" -> x, "p" -> y|>]];
  sequence = If[FreeQ[{q,p,h}, _Real], stages, N[stages]];
  Catch[
    Do[
      a = stage[[1]]; dt = stage[[2]] h;
      If[!realQ[dt] || TrueQ[dt == 0], Throw[$Failed]];
      rate = If[a == "D", d[y], k[x]];
      If[!validQ[rate,n], Throw[$Failed]];
      If[a == "D", x += dt rate, y += dt rate];
      If[!validQ[If[a == "D",x,y],n], Throw[$Failed]],
      {stage,sequence}];
    <|"q" -> x, "p" -> y|>
  ]
];

(* Combine adjacent half kicks in a composition of velocity Verlet steps. *)
triple[weights_,power_] := Module[{a = 1/(2 - 2^(1/power))},
  Join[a weights, (1-2 a) weights, a weights]];
verlet[w_] := Module[{coeff = (Prepend[w,0] + Append[w,0])/2},
  Append[Flatten[Table[{{"K",coeff[[i]]},{"D",w[[i]]}}, {i,Length[w]}],1], {"K",Last[coeff]}]];
ruth = {{"K",7/24},{"D",2/3},{"K",3/4},{"D",-2/3},{"K",-1/24},{"D",1}};
fourth = triple[{1},3];
y4 = verlet[fourth];
y6 = verlet[triple[fourth,5]];

SymplecticEulerKickStep[d_,k_,q_,p_,h_] := step[{{"K",1},{"D",1}},d,k,q,p,h];
SymplecticEulerDriftStep[d_,k_,q_,p_,h_] := step[{{"D",1},{"K",1}},d,k,q,p,h];
VelocityVerletStep[d_,k_,q_,p_,h_] := step[{{"K",1/2},{"D",1},{"K",1/2}},d,k,q,p,h];
PositionVerletStep[d_,k_,q_,p_,h_] := step[{{"D",1/2},{"K",1},{"D",1/2}},d,k,q,p,h];
Ruth3Step[d_,k_,q_,p_,h_] := step[ruth,d,k,q,p,h];
Yoshida4Step[d_,k_,q_,p_,h_] := step[y4,d,k,q,p,h];
Yoshida6Step[d_,k_,q_,p_,h_] := step[y6,d,k,q,p,h];
End[];
EndPackage[];
