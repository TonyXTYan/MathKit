Get["wolfram/Calculus.wl"];
(* All inputs below are checked-in numeric fixture literals, not user expressions. *)
num[t_] := ToExpression[t];
nums[t_] := num /@ StringSplit[t, ","];
near[a_,b_] := TrueQ[Abs[N[a-b]] <= 10^-12 Max[1,Abs[N[b]]]];
vecnear[a_,b_] := Length[a] == Length[b] && And @@ MapThread[near,{a,b}];
check[ok_,context_] := If[!TrueQ[ok], Print["Failed: ",context]; Exit[1]];
lines = Select[StringSplit[Import["tests/calculus-fixtures.tsv","Text"],"\n"], StringLength[#] > 0 && !StringStartsQ[#,"#"]&];
Do[
  r=StringSplit[line,"\t"];
  Switch[First[r],
    "poly", c=nums[r[[2]]]; {t,lo,hi,v,d,e,q}=num /@ r[[3;;9]];
      dc=DerivativeCoefficients[c];
      check[vecnear[PolynomialJet[c,t],{v,d,e}] && near[PolynomialValue[c,t],v] &&
        near[PolynomialValue[dc,t],d] && near[PolynomialValue[DerivativeCoefficients[dc],t],e] &&
        vecnear[DerivativeCoefficients[AntiderivativeCoefficients[c]],c] &&
        near[PolynomialIntegral[c,lo,hi],q] && near[PolynomialIntegral[c,hi,lo],-q],line],
    "interp", x=nums[r[[2]]]; y=nums[r[[3]]]; c=NewtonCoefficients[x,y];
      check[vecnear[c,nums[r[[5]]]] && near[EvaluateNewton[x,c,num[r[[4]]]],num[r[[6]]]] &&
        And @@ MapThread[near[EvaluateNewton[x,c,#1],#2]&,{x,y}],line],
    "quad", c=nums[r[[2]]]; {lo,hi,n,tr,si}=num /@ r[[3;;7]];
      check[near[CompositeTrapezoid[PolynomialValue[c,#]&,lo,hi,n],tr] &&
        near[CompositeSimpson[PolynomialValue[c,#]&,lo,hi,n],si],line],
    _,check[False,line]],{line,lines}];
check[near[(CompositeTrapezoid[#^2&,0,1,8]-1/3)/(CompositeTrapezoid[#^2&,0,1,16]-1/3),4] &&
  near[(CompositeSimpson[#^4&,0,1,8]-1/5)/(CompositeSimpson[#^4&,0,1,16]-1/5),16] &&
  PolynomialIntegral[{1},10^16,10^16+2]==2 && DerivativeCoefficients[{2}]=={0} &&
  CompositeTrapezoid[Function[t,Throw["zero width sampled"]],3,3,1]==0,"refinement/scale"];
check[PolynomialJet[{},1] === $Failed && PolynomialJet[{Infinity},1] === $Failed &&
  NewtonCoefficients[{0,0},{1,2}] === $Failed && EvaluateNewton[{0,1},{1},0] === $Failed &&
  CompositeSimpson[Identity,0,1,1] === $Failed && CompositeSimpson[Identity,0,1,1000001] === $Failed &&
  CompositeTrapezoid[Function[t,Infinity],0,1,1] === $Failed,"invalid inputs"];
(* Adjacent binary64 nodes are distinct, even if approximate Equal treats them alike. *)
left=1.; right=N[1+2^-52]; delta=N[2^-52];
check[MachineNumberQ[left] && MachineNumberQ[right] && SetPrecision[right,Infinity]===1+2^-52,
  "adjacent machine node fixture"];
Do[
  {xx,yy}=pair; adjacentCoefficients=NewtonCoefficients[xx,yy];
  check[ListQ[adjacentCoefficients] && SetPrecision[Last[adjacentCoefficients],Infinity]===1 &&
    SetPrecision[EvaluateNewton[xx,adjacentCoefficients,left],Infinity]===0 &&
    SetPrecision[EvaluateNewton[xx,adjacentCoefficients,right],Infinity]===2^-52,
    "adjacent machine Newton nodes"],
  {pair,{{{left,right},{0.,delta}},{{right,left},{delta,0.}}}}];
check[NewtonCoefficients[{left,left},{0,1}]===$Failed &&
  EvaluateNewton[{left,left},{0,1},left]===$Failed &&
  NewtonCoefficients[{1,1.},{0,1}]===$Failed &&
  NewtonCoefficients[{1,1+2^-80},{0,2^-80}]==={0,1} &&
  EvaluateNewton[{1,1+2^-80},{0,1},1+2^-80]===2^-80,
  "exact duplicate and exact rational nodes"];
a=10.^16; b=a+6; exactTiny=2^-1074;
tiny=Quiet[N[exactTiny], General::munfl];
check[MachineNumberQ[tiny] && SetPrecision[tiny,Infinity]==exactTiny,"machine subnormal fixture"];
Do[
  check[rule[Function[t,t-a],a,b,2] === $Failed &&
    rule[Function[t,t-a],b,a,2] === $Failed,"unequal grid"],
  {rule,{CompositeTrapezoid,CompositeSimpson}}];
Do[
  check[rule[Function[t,tiny],0,1.*^308,8] === $Failed &&
    rule[Function[t,$MinMachineNumber],1.*^308,0,8] === $Failed,"weighted under-resolution"];
  check[near[rule[Function[t,1+t],0.,1.,10000],1.5] &&
    near[rule[Function[t,1+t],1.,0.,10000],-1.5],"ordinary grid"];
  check[rule[Function[t,0],0,1.*^308,8]==0 &&
    rule[Function[t,exactTiny],0,10^308,8]==exactTiny*10^308,"zero and exact weighting"],
  {rule,{CompositeTrapezoid,CompositeSimpson}}];
Do[
  check[AntiderivativeCoefficients[{0,v}] === $Failed &&
    PolynomialIntegral[{0,v},0,1.*^162] === $Failed &&
    PolynomialIntegral[{0,v},1.*^162,0] === $Failed,"primitive under-resolution"],
  {v,Quiet[{tiny,3 tiny,-tiny,-3 tiny}, General::munfl]}];
check[PolynomialIntegral[{0,tiny},1,1]==0 &&
  PolynomialIntegral[{0,exactTiny},0,10^162]==exactTiny*10^324/2,
  "zero width and exact primitive"];
Print[Length[lines]," shared calculus fixtures and additional checks passed"];
