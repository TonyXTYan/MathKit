Get[FileNameJoin[{DirectoryName[$InputFileName],"GrassmannKoszul.wl"}]];
BeginPackage["MathKit`ExactHodgeStar`"];
HodgeStar::usage="HodgeStar[signature,orientation,grade,coeff] exact bounded diagonal signature Hodge star.";
HodgeMetricPairing::usage="HodgeMetricPairing[signature,orientation,grade,left,right] exact parent-wedge metric identity.";
HodgeFourDecompose::usage="HodgeFourDecompose[orientation,coeff] exact Euclidean 4D grade-2 numerator projections.";
Begin["`Private`"];
tag=Unique["HodgeError"];
fail[s_]:=Throw[Failure["HodgeDomain",<|"MessageTemplate"->s|>],tag];
bounded[x_,a_,b_]:=If[IntegerQ[x]&&a<=x<=b,x,fail["bounded integer"]];
unit[x_]:=Module[{v=bounded[x,-1,1]},If[v==0,fail["signature/orientation +/-1"]];v];
pop[x_]:=DigitCount[x,2,1];
setup[signature_,orientation_,grade_]:=Module[{sig,d,n,o,k,q,basis={},complement,metric,inversions},
 If[!ListQ[signature]||!(1<=Length[signature]<=4),fail["dimension 1..4"]];sig=unit/@signature;d=Length[sig];n=2^d;o=unit[orientation];k=bounded[grade,0,d];q=Count[sig,-1];
 Do[If[pop[m]==k,complement=BitXor[n-1,m];metric=1;inversions=0;
 Do[If[BitAnd[m,2^i]!=0,metric*=sig[[i+1]];Do[If[BitAnd[complement,2^j]!=0,inversions++],{j,0,i-1}]],{i,0,d-1}];
 AppendTo[basis,<|"mask"->m,"complement"->complement,"sign"->o metric (-1)^inversions,"metricSign"->metric|>]],{m,0,n-1}];
 <|"sig"->sig,"d"->d,"n"->n,"o"->o,"k"->k,"q"->q,"basis"->basis,"sign"->(-1)^(k(d-k)+q)|>];
coefficients[a_,g_]:=Module[{r},
 If[!ListQ[a]||Length[a]!=g["n"],fail["full mask coefficient vector"]];r=bounded[#,-16,16]&/@a;
 Do[If[r[[m+1]]!=0&&pop[m]!=g["k"],fail["inhomogeneous grade"]],{m,0,g["n"]-1}];r];
applyStar[a_,g_]:=Module[{out=ConstantArray[0,g["n"]]},Do[out[[b["complement"]+1]]=a[[b["mask"]+1]] b["sign"],{b,g["basis"]}];out];
inner[a_,b_,g_]:=Total[Map[#["metricSign"] a[[#["mask"]+1]] b[[#["mask"]+1]]&,g["basis"]]];
HodgeStar[signature_,orientation_,grade_,coeff_]:=Catch[Module[{g=setup[signature,orientation,grade],a,dual,star,square},
 a=coefficients[coeff,g];dual=setup[g["sig"],g["o"],g["d"]-g["k"]];star=applyStar[a,g];square=applyStar[star,dual];
 If[square=!=g["sign"] a,fail["Hodge square invariant"]];
 <|"star"->star,"starSquared"->square,"starSquaredSign"->g["sign"],"grade"->g["k"],"dualGrade"->(g["d"]-g["k"]),"negativeDirections"->g["q"],"basis"->g["basis"],"certificateValid"->True|>],tag];
HodgeMetricPairing[signature_,orientation_,grade_,left_,right_]:=Catch[Module[{g=setup[signature,orientation,grade],a,b,starRight,metricInner,wedge,wedgeTop,expectedTop},
 a=coefficients[left,g];b=coefficients[right,g];starRight=applyStar[b,g];metricInner=inner[a,b,g];
 wedge=MathKit`GrassmannKoszul`GrassmannAlgebra[ConstantArray[0,g["d"]],a,starRight];If[FailureQ[wedge]||!AssociationQ[wedge],fail["parent wedge failure"]];wedge=wedge["product"];wedgeTop=Last[wedge];expectedTop=g["o"] metricInner;
 If[wedgeTop=!=expectedTop||AnyTrue[Most[wedge],#!=0&],fail["metric wedge-star invariant"]];
 <|"metricInner"->metricInner,"wedgeTop"->wedgeTop,"expectedTop"->expectedTop,"wedgeProduct"->wedge,"starRight"->starRight,"certificateValid"->True|>],tag];
HodgeFourDecompose[orientation_,coeff_]:=Catch[Module[{g=setup[{1,1,1,1},orientation,2],a,star,p,m,ps,ms,dot,norm,pn,mn},
 a=coefficients[coeff,g];star=applyStar[a,g];p=a+star;m=a-star;ps=applyStar[p,g];ms=applyStar[m,g];dot=inner[p,m,g];norm=inner[a,a,g];pn=inner[p,p,g];mn=inner[m,m,g];
 If[ps=!=p||ms=!=-m||p+m=!=2a||dot!=0||pn+mn!=4norm,fail["duality invariant"]];
 <|"star"->star,"selfDualNumerator"->p,"antiSelfDualNumerator"->m,"denominator"->2,"selfStar"->ps,"antiStar"->ms,"dotNumerators"->dot,"normSquared"->norm,"selfNormNumerator"->pn,"antiNormNumerator"->mn,"normDenominator"->4,"certificateValid"->True|>],tag];
End[];EndPackage[];
