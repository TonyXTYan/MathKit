(* Real vector fields f[t,y]. Uses exact arithmetic on rational inputs. *)
BeginPackage["MathKit`Ode`"];
MidpointStep::usage = "MidpointStep[f,t,y,h] takes one explicit midpoint step.";
RK4Step::usage = "RK4Step[f,t,y,h] takes one fourth-order Runge-Kutta step.";
Begin["`Private`"];
realQ[x_] := NumberQ[N[x]] && TrueQ[Im[N[x]] == 0];
validQ[y_, n_] := ListQ[y] && Length[y] == n && n > 0 && VectorQ[y, realQ];

slope[f_, t_, z_, n_] := If[validQ[z, n], f[t, z], $Failed];

advance[f_, t_, y_, h_, fourth_] := Module[{n, mid, end, a, b, c, d, z},
  n = Length[y];
  If[!validQ[y, n] || !realQ[t] || !realQ[h], Return[$Failed]];
  If[TrueQ[h == 0], Return[y]];
  mid = t + h/2; end = t + h;
  If[!realQ[end] || mid === t || mid === end, Return[$Failed]];
  a = f[t, y];
  If[!validQ[a, n], Return[$Failed]];
  b = slope[f, mid, y + h a/2, n];
  If[!validQ[b, n], Return[$Failed]];
  If[fourth,
    c = slope[f, mid, y + h b/2, n];
    If[!validQ[c, n], Return[$Failed]];
    d = slope[f, end, y + h c, n];
    If[!validQ[d, n], Return[$Failed]];
    z = y + h (a + 2 b + 2 c + d)/6,
    z = y + h b
  ];
  If[validQ[z, n], z, $Failed]
];
MidpointStep[f_, t_, y_, h_] := advance[f, t, y, h, False];
RK4Step[f_, t_, y_, h_] := advance[f, t, y, h, True];
End[];
EndPackage[];
