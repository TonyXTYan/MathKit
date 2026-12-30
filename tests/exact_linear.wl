Get[FileNameJoin[{DirectoryName[$InputFileName],"..","wolfram","ExactLinear.wl"}]];
vec[s_] := If[s=="",{},StringSplit[s,","]];
rows[s_] := If[s=="",{},vec/@StringSplit[s,";"]];
ints[s_] := ToExpression/@vec[s];
opt[s_] := If[s=="-",Null,vec[s]];
(* Split with empty fields retained. *)
fields[s_] := StringDrop[#,1]& /@ StringSplit["x"<>StringReplace[s,"|"->"|x"],"|"];
lines=Import[FileNameJoin[{DirectoryName[$InputFileName],"linear-algebra","exact-fixtures.txt"}],"Lines"];
tests=Table[Module[{f=fields[line],a,b,p},
  a=ints/@StringSplit[f[[1]],";"];b=ints[f[[2]]];p=ints[f[[3]]];
  VerificationTest[ExactLinearSystem[a,b],<|"rank"->Length[p],"pivots"->p,
   "free"->Complement[Range[0,Length[First[a]]-1],p],"operations"->rows[f[[9]]],"reduced"->rows[f[[6]]],
   "left"->rows[f[[7]]],"kernel"->rows[f[[4]]],"particular"->opt[f[[5]]],"witness"->opt[f[[8]]]|>]],{line,lines}];
report=TestReport[Join[tests,{
 VerificationTest[ExactMap2[{{0,-2},{1,0}},{2,3}],<|"image"->{"-6","2"},"determinant"->"2"|>],
 VerificationTest[ExactLinearSystem[{{1001}},{1}],$Failed],
 VerificationTest[ExactLinearSystem[{{1}},{}],$Failed]}]];
Print[report];If[report["TestsFailedCount"]>0,Exit[1],Exit[0]];
