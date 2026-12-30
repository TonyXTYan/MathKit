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
odd = PeriodicDiffusion[{3}, {1}, 5.*^307];
assert[Abs[odd["maxRate"] / (1.5*^308) - 1] < 2*^-15];
assert[odd["rate"][{1}] == odd["rate"][{2}]];
assert[Abs[DiffusionGain[odd["maxRate"],odd["maxStep"]] + 1] < 2*^-15];
Do[even = PeriodicDiffusion[{2}, {scale}, scale];
  assert[Abs[even["maxStep"]/(scale/2) - 1] < 2*^-15], {scale, {1.*^-200, 1.*^200}}];
assert[DiffusionStepLimit[g["maxRate"], "heun"] == g["maxStep"]];
assert[DiffusionGain[1, 1, "heun"] == 1/2];
assert[DiffusionGain[1, 1, "rk4"] == 3/8];
Do[
  dt = N[DiffusionStepLimit[p["maxRate"], method]];
  assert[DiffusionGain[0, dt, method] == 1];
  assert[Abs[DiffusionGain[p["maxRate"], dt, method] - 1] < 3*^-15];
  assert[DiffusionGain[p["maxRate"], 0.999 dt, method] < 1];
  assert[DiffusionGain[p["maxRate"], 1.001 dt, method] > 1],
  {method, {"heun", "rk4"}}];
assert[DiffusionGain[1, 1, "bogus"] === $Failed];
assert[DiffusionStepLimit[1, "bogus"] === $Failed];
assert[DiffusionStepLimit[0, "rk4"] === $Failed];
Print["Diffusion checks passed"];
