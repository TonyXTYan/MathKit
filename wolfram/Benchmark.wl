(* Fixed-grid solver comparison. See docs/benchmark.md. *)
BeginPackage["MathKit`Benchmark`"];
StabilityResponse::usage = "StabilityResponse[step,re,im] takes a unit step on complex linear growth.";
ConvergenceOrder::usage = "ConvergenceOrder[coarse,fine,ratio] estimates the order from two positive errors.";
SymplecticDefect::usage = "SymplecticDefect[m] gives the Frobenius norm of Transpose[m].J.m-J.";
BenchmarkSolver::usage = "BenchmarkSolver[step,f,t,y,target,n,exact,observe,reverse] compares one fixed-step solver.";
Begin["`Private`"];
require[q_] := If[!TrueQ[q],Throw[$Failed,invalid]];
realQ[x_] := NumberQ[N[x]] && TrueQ[Im[N[x]] == 0];
vecQ[x_] := ListQ[x] && Length[x] > 0 && VectorQ[x,realQ];
StabilityResponse[step_,re_,im_:0] := Catch[Module[{f,z},
  require[realQ[re] && realQ[im]];
  f[t_,y_] := {re y[[1]]-im y[[2]], im y[[1]]+re y[[2]]};
  z = step[f,0,{1,0},1];
  require[vecQ[z] && Length[z] == 2];
  <|"real"->z[[1]],"imag"->z[[2]],"gain"->Norm[z]|>
],invalid];
ConvergenceOrder[a_,b_,ratio_:2] := If[vecQ[{a,b,ratio}] && a>0 && b>0 && ratio>1,
  (Log[a]-Log[b])/Log[ratio],$Failed];
SymplecticDefect[m_] := Module[{n=Length[m],j},
  If[n == 0 || !EvenQ[n] || !MatrixQ[m,realQ] || Dimensions[m] =!= {n,n},Return[$Failed]];
  j = Table[Which[b==a+n/2,1,a==b+n/2,-1,True,0],{a,n},{b,n}];
  Norm[Flatten[Transpose[m].j.m-j]]
];
BenchmarkSolver[step_,f_,t_,initial_,target_,n_,exact_,observe_:None,reverse_:False] :=
 Catch[Module[{y=initial,d=Length[initial],base={},drift={},cur,calls=0,start,h,
               counted,err,size,elapsed,back,rev=None,check},
   require[vecQ[initial] && vecQ[exact] && Length[exact] == d && vecQ[{t,target}] &&
           IntegerQ[n] && n>0 && (reverse === True || reverse === False)];
   h=(target-t)/n;
   require[realQ[h] && t+h-t != 0 && target-h-target != 0];
   check[z_] := (require[vecQ[z] && Length[z] == d]; z);
   counted[s_,x_] := (calls++; check[f[s,x]]);
   If[observe =!= None, base=observe[y]; require[vecQ[base]]; drift=0 base];
   start=AbsoluteTime[];
   Do[y=check[step[counted,t+i h,y,h]];
      If[observe =!= None,cur=observe[y];require[vecQ[cur] && Length[cur]==Length[base]];
        drift=MapThread[Max,{drift,Abs[cur-base]}]],{i,0,n-1}];
   elapsed=AbsoluteTime[]-start;
   err=Norm[y-exact]; size=Norm[exact];
   If[reverse,back=y;
     Do[back=check[step[f,target-i h,back,-h]],{i,0,n-1}];
     rev=Norm[back-initial]];
   <|"state"->y,"error"->err,"relativeError"->If[size==0,None,err/size],
     "peakDrift"->drift,"evaluations"->calls,"seconds"->elapsed,"reverseError"->rev|>
 ],invalid];
End[];
EndPackage[];
