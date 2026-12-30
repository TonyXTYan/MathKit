Get["wolfram/Diffusion.wl"];
assert[x_] := If[!TrueQ[x],Print["Diffusion check failed ",x];Exit[1]];
g = PeriodicDiffusion[{8,6},{1,1},1];
assert[g["fastest"] == {4,3} && g["maxStep"] == 1/4];
assert[DiffusionGain[g["rate"][{0,0}],g["maxStep"]] == 1];
assert[DiffusionGain[g["maxRate"],g["maxStep"]] == -1];
p = PeriodicDiffusion[{5,4},{1,1/2},1];
Do[assert[Abs[N[p["rate"][{k,j}] - (2-2 Cos[2 Pi k/5]+4 (2-2 Cos[2 Pi j/4]))]] < 3*10^-14],
  {k,0,4},{j,0,3}];
assert[DiffusionGain[p["maxRate"],1.00001 p["maxStep"]] < -1];
assert[p["rate"][{0,4}] === $Failed];
assert[p["rate"][{0}] === $Failed];
assert[PeriodicDiffusion[{1},{1},1] === $Failed];
assert[PeriodicDiffusion[{2},{0},1] === $Failed];
assert[DiffusionGain[4,-1] === $Failed];
Print["Diffusion checks passed"];
