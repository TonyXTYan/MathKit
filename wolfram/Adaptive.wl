(* Explicit vector methods for y' = f[t,y]. See docs/adaptive.md. *)
BeginPackage["MathKit`Adaptive`"];
EulerStep::usage = "EulerStep[f,t,y,h] takes one explicit Euler step.";
HeunStep::usage = "HeunStep[f,t,y,h] takes one explicit trapezoidal step.";
RalstonStep::usage = "RalstonStep[f,t,y,h] takes one Ralston step of order two.";
IntegrateAdaptive::usage = "IntegrateAdaptive[f,t,y,target,method,initialStep,atol,rtol,maxSteps] uses dopri5, rkf45 or bs.";
Begin["`Private`"];

(* Stage times, strict lower triangle, advancing weights, lower-order weights. *)
euler = {{0}, {{}},
    {1}, {}};

heun = {{0, 1}, {{}, {1}},
    {1/2, 1/2}, {}};

ralston = {{0, 2/3}, {{}, {2/3}},
    {1/4, 3/4}, {}};

dopri5 = {{0, 1/5, 3/10, 4/5, 8/9, 1, 1}, {
        {},
        {1/5},
        {3/40, 9/40},
        {44/45, -56/15, 32/9},
        {19372/6561, -25360/2187, 64448/6561, -212/729},
        {9017/3168, -355/33, 46732/5247, 49/176, -5103/18656},
        {35/384, 0, 500/1113, 125/192, -2187/6784, 11/84}
    },
    {35/384, 0, 500/1113, 125/192, -2187/6784, 11/84, 0}, {5179/57600, 0, 7571/16695, 393/640, -92097/339200, 187/2100, 1/40}};

rkf45 = {{0, 1/4, 3/8, 12/13, 1, 1/2}, {
        {},
        {1/4},
        {3/32, 9/32},
        {1932/2197, -7200/2197, 7296/2197},
        {439/216, -8, 3680/513, -845/4104},
        {-8/27, 2, -3544/2565, 1859/4104, -11/40}
    },
    {16/135, 0, 6656/12825, 28561/56430, -9/50, 2/55}, {25/216, 0, 1408/2565, 2197/4104, -1/5, 0}};

require[q_] := If[!TrueQ[q], Throw[$Failed,invalid]];
realQ[x_] := NumberQ[N[x]] && TrueQ[Im[N[x]] == 0];
vector[y_,n_] := (require[ListQ[y] && Length[y] == n && n > 0 && VectorQ[y,realQ]]; y);
stageTime[t_,h_,end_,c_] := Module[{s},
  If[c == 0, Return[t]];
  If[c == 1, Return[end]];
  s = t + c h;
  require[realQ[s] && s =!= t && s =!= end];
  s
];

rk[f_,t_,y_,h_,end_,table_] := Module[
  {times,rows,high,low,k={},n=Length[y],point,z,error},
  {times,rows,high,low} = table;
  Do[
    point = If[j == 1, y, vector[y + h (rows[[j]] . k), n]];
    AppendTo[k, vector[f[stageTime[t,h,end,times[[j]]], point], n]],
    {j,Length[times]}];
  z = vector[y + h (high . k), n];
  error = If[low == {}, {}, vector[h ((high - low) . k), n]];
  {z,error}
];

fixed[f_,t_,y_,h_,table_] := Catch[Module[{end},
  vector[y,Length[y]];
  require[realQ[t] && realQ[h]];
  If[h == 0, Return[y]];
  end = t + h;
  require[realQ[end] && end =!= t];
  First[rk[f,t,y,h,end,table]]
],invalid];

EulerStep[f_,t_,y_,h_] := fixed[f,t,y,h,euler];
HeunStep[f_,t_,y_,h_] := fixed[f,t,y,h,heun];
RalstonStep[f_,t_,y_,h_] := fixed[f,t,y,h,ralston];

(* Fixed-depth Bulirsch–Stoer on increments. *)
extrapolate[f_,t_,y_,h_,end_] := Module[
  {size=Length[y],first,midpoint,a,b,c,low,error},
  first = vector[f[t,y],size];
  midpoint[n_] := Module[{d=h/n,left=0 y,right,slope,last},
    right = d first;
    Do[
      slope = vector[f[stageTime[t,h,end,j/n],vector[y+right,size]],size];
      {left,right} = {right,left+2 d slope},
      {j,n-1}];
    last = vector[f[end,vector[y+right,size]],size];
    (left + right + d last)/2
  ];
  {a,b,c} = midpoint /@ {2,4,6};
  low = c + (c-b) 4/5;
  error = vector[(low - (b + (b-a)/3))/8,size];
  {vector[y + (low + error),size],error}
];

IntegrateAdaptive[f_,start_,state_,target_,method_:"dopri5",initialStep_:Automatic,
  atol_:1.*^-9,rtol_:1.*^-6,maxSteps_:10000] := Catch[Module[
  {y,t,goal,span,size,h,end,remaining,next,error,scale,norm,good=0,bad=0},
  require[MemberQ[{"dopri5","rkf45","bs"},method] && realQ[start] && realQ[target] &&
    realQ[atol] && atol > 0 && realQ[rtol] && rtol >= 0 &&
    IntegerQ[maxSteps] && maxSteps > 0 &&
    (initialStep === Automatic || (realQ[initialStep] && initialStep > 0))];
  y = N[vector[state, Length[state]]];
  t = N[start]; goal = N[target]; span = goal - t;
  require[realQ[span]];
  size = If[initialStep === Automatic, Abs[span], N[initialStep]];
  While[t =!= goal,
    require[good+bad < maxSteps];
    remaining = goal - t;
    h = Sign[span] Min[size,Abs[remaining]];
    end = If[size >= Abs[remaining], goal, t+h];
    require[end =!= t];
    {next,error} = If[method == "bs", extrapolate[f,t,y,h,end],
      rk[f,t,y,h,end,If[method == "dopri5",dopri5,rkf45]]];
    scale = vector[atol + rtol MapThread[Max,{Abs[y],Abs[next]}],Length[y]];
    norm = Max[Abs[error]/scale];
    require[realQ[norm]];
    If[norm <= 1, t = end; y = next; good++, bad++];
    size = Abs[h] If[norm == 0, 5, Min[5,Max[0.2,0.9 norm^(-0.2)]]]
  ];
  <|"time" -> target, "state" -> y, "accepted" -> good, "rejected" -> bad|>
],invalid];
End[];
EndPackage[];
