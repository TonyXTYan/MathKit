Get["wolfram/Fourier.wl"];
circle = {{1, 0}, {0, -1}, {-1, 0}, {0, 1}};
terms = FourierCoefficients[circle];
nyquist = FourierCoefficients[{{1, 0}, {-1, 0}}];
odd = {{1, 2}, {-2, 4}, {3, -1}};
spectrum = FourierCoefficients[odd];
If[!TrueQ[
  Lissajous[-1/4, 1, -1] == {-1, 1} &&
  Lissajous[0, 1, 1, Pi/2] == {1, 0} &&
  terms == {{0, 0, 0}, {1, 0, 0}, {2, 0, 0}, {-1, 1, 0}} &&
  FourierPoint[{Last[terms]}, 1/8] == {Sqrt[2]/2, -Sqrt[2]/2} &&
  nyquist == {{0, 0, 0}, {1, 1, 0}} &&
  FourierPoint[nyquist, 1/4] == {0, 1} &&
  Simplify[Table[FourierPoint[spectrum, j/3], {j, 0, 2}]] == odd &&
  FourierPoint[{}, 0] == {0, 0} &&
  Max[Abs[FourierPoint[{{2^53 - 1, 1, 0}}, 0.75] - {0, 1}]] < 10^-13 &&
  Lissajous[0, 1/2, 1] === $Failed &&
  FourierCoefficients[{}] === $Failed &&
  FourierCoefficients[{{0, Infinity}}] === $Failed &&
  FourierPoint[{{1, 2}}, 0] === $Failed
], Print[{terms, nyquist, spectrum}]; Exit[1]];
Print["Fourier and Lissajous checks passed"];
