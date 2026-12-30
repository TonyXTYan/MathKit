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
Print[Length[lines]," shared calculus fixtures and additional checks passed"];
