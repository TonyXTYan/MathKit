Get[FileNameJoin[{DirectoryName[$InputFileName],"../wolfram/SolverDifferentiation.wl"}]];
nums[s_]:=ToExpression[StringReplace[#,RegularExpression["[eE]([+-]?[0-9]+)$"]->"*^$1"]]&/@StringSplit[s,","];
near[a_,b_,e_]:=TrueQ[Abs[a-b]<=Max[2 10^-12 Abs[b],e]];
check[a_,b_,e_]:=And@@MapThread[near,{a,b,e}];
lineTest[a_]:=Module[{n=ToExpression[a[[1]]],r,mat,ok=True,p,i,key},
 mat[s_]:=Partition[nums[s],n];r=DifferentiateLinearSolve[mat[a[[2]]],nums[a[[3]]],nums[a[[4]]],mat[a[[5]]],nums[a[[6]]]];
 If[r===$Failed,Return[False]];
 Do[{i,key}=item;p=r[key];If[!check[p["x"],nums[a[[i]]],ConstantArray[p["error"],n]],ok=False],{item,{{7,"primal"},{8,"adjoint"},{9,"tangent"},{10,"adjointTangent"}}}];
 ok&&check[Flatten[r["gradientA"]],nums[a[[11]]],Flatten[r["gradientAAbsoluteIndicators"]]]&&check[Flatten[r["hessianVectorA"]],nums[a[[12]]],Flatten[r["hessianVectorAAbsoluteIndicators"]]]&&
 check[{r["objective"]["value"],r["directionalObjective"]["value"]},Join[nums[a[[13]]],nums[a[[14]]]],{r["objective"]["absoluteIndicator"],r["directionalObjective"]["absoluteIndicator"]}]&&Abs[r["dualResidual"]]<=r["dualAbsoluteIndicator"]+10^-300];
(* Fixture text is repository-generated and fixed, not arbitrary user input. *)
lines=Flatten[Table[Import[FileNameJoin[{DirectoryName[$InputFileName],"solver-differentiation-"<>ToString[k]<>".txt"}],"Lines"],{k,3}]];
report=TestReport[{VerificationTest[And@@(lineTest[StringSplit[#,"|"]]&/@lines),True],VerificationTest[DifferentiateLinearSolve[{{0}},{1},{1},{{1}},{1}],$Failed],VerificationTest[DifferentiateLinearSolve[{{2}},{2},{1},{{1}},{1}],$Failed],VerificationTest[DifferentiateLinearSolve[{{1},{2}},{1},{1},{{1}},{1}],$Failed]}];
Print[report];Exit[If[TrueQ[report["ReportSucceeded"]],0,1]];
