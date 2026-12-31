Get[FileNameJoin[{DirectoryName[$InputFileName],"ComplexMaps.wl"}]];
BeginPackage["MathKit`ComplexTheorems`"];
FactoredArgumentPrinciple::usage="Exact signed reduced factor winding.";
PolynomialCauchy::usage="Exact Gaussian-integer polynomial derivative and normalized Cauchy integral.";
PolygonMonodromy::usage="Closed nonzero polygon log/sqrt continuation.";
Begin["`Private`"];
require[q_]:=If[!TrueQ[q],Throw[$Failed,theoremFailure]];
countint[x_,lo_,hi_]:=(require[IntegerQ[x]&&lo<=x<=hi];x);
arr[a_,lo_,hi_]:=(require[ListQ[a]&&lo<=Length[a]<=hi];a);
point[p_,lim_:10^6]:=countint[#,-lim,lim]&/@arr[p,2,2];
polygon[v_]:=point/@arr[v,2,256];
wind[v_,q_]:=MathKit`ComplexMaps`WindingNumber[v,q];
FactoredArgumentPrinciple[vertices_,zeros_,poles_]:=Catch[Module[{v=polygon[vertices],z=arr[zeros,0,32],p=arr[poles,0,32],groups=<||>,q,m,k,g,net,w,rem,zw=0,pw=0,factors={}},
 require[Length[z]+Length[p]<=32];
 Do[Do[require[Length[arr[raw,2,2]]==2];q=point[raw[[1]]];m=countint[raw[[2]],1,16];k=ToString[q,InputForm];g=Lookup[groups,k,{q,0,0}];g[[field+1]]+=m;AssociateTo[groups,k->g],{raw,If[field==1,z,p]}],{field,1,2}];
 Do[q=g[[1]];net=g[[2]]-g[[3]];w=Null;rem=False;
 If[net!=0,w=wind[v,q];require[IntegerQ[w]];If[net>0,zw+=net w,pw-=net w],rem=wind[v,q]===$Failed];
 AppendTo[factors,<|"point"->q,"zeroMultiplicity"->g[[2]],"poleMultiplicity"->g[[3]],"canceledMultiplicity"->Min[g[[2]],g[[3]]],"netMultiplicity"->net,"winding"->w,"removableOnContour"->rem|>],{g,SortBy[Values[groups],First]}];
 <|"factors"->factors,"zerosWindingTotal"->zw,"polesWindingTotal"->pw,"argumentWinding"->zw-pw|>],theoremFailure];
mul[a_,b_]:={a[[1]] b[[1]]-a[[2]] b[[2]],a[[1]] b[[2]]+a[[2]] b[[1]]};
showpoint[a_]:=ToString/@a;
PolynomialCauchy[vertices_,coefficients_,center_,order_]:=Catch[Module[{v=polygon[vertices],a=point[center,32],coeff=point/@arr[coefficients,1,9],k=countint[order,0,8],w,shifted,old,c,derivative,normalized},
 w=wind[v,a];require[IntegerQ[w]];shifted={Last[coeff]};
 Do[old=shifted;shifted=Join[{mul[a,First[old]]+coeff[[i]]},Table[mul[a,old[[j]]]+old[[j-1]],{j,2,Length[old]}],{Last[old]}],{i,Length[coeff]-1,1,-1}];
 c=If[k<Length[shifted],shifted[[k+1]],{0,0}];derivative=k! c;normalized=w c;
 <|"winding"->w,"order"->k,"taylorCoefficients"->(showpoint/@shifted),"coefficient"->showpoint[c],"derivative"->showpoint[derivative],"integralOverTwoPiI"->showpoint[normalized],"integral"->N[2Pi {-normalized[[2]],normalized[[1]]},MachinePrecision]|>],theoremFailure];
angle[a_,b_]:=N[ArcTan[a[[1]] b[[1]]+a[[2]] b[[2]],a[[1]] b[[2]]-a[[2]] b[[1]]],MachinePrecision];
sum2[a_,b_]:=Module[{s=a+b,z},z=s-a;{s,(a-(s-z))+(b-z)}];
norm[p_]:=N[Sqrt[p.p],MachinePrecision];
valueAt[p_,phase_]:=Module[{r=norm[p],rt},rt=Sqrt[r];<|"log"->{Log[r],phase},"sqrt"->rt {Cos[phase/2],Sin[phase/2]}|>];
PolygonMonodromy[vertices_,startSheet_:0]:=Catch[Module[{v=polygon[vertices],sheet=countint[startSheet,-32,32],w,a,initial,sg,principal,phase,correction=0.,deltas={},phases,values,b,delta,e,terminal,res,sign,endSign},
 w=wind[v,{0,0}];require[IntegerQ[w]];a=First[v];initial=N[ArcTan[a[[1]],a[[2]]]+2Pi sheet,MachinePrecision];sg=(-1)^sheet;principal=MathKit`ComplexMaps`ComplexSqrt[a];require[ListQ[principal]];
 phase=initial;phases={phase};values={<|"log"->{Log[norm[a]],phase},"sqrt"->sg principal|>};
 Do[b=v[[Mod[i,Length[v]]+1]];delta=angle[v[[i]],b];{phase,e}=sum2[phase,delta];correction+=e;AppendTo[deltas,delta];AppendTo[phases,phase+correction];AppendTo[values,valueAt[b,phase+correction]],{i,Length[v]}];
 terminal=initial+N[2Pi w,MachinePrecision];res=phase+correction-terminal;require[Abs[res]<=10^-9];sign=(-1)^w;endSign=sg sign;phases[[-1]]=terminal;values[[-1]]=<|"log"->{values[[1]]["log"][[1]],terminal},"sqrt"->endSign principal|>;
 <|"winding"->w,"startSheet"->sheet,"endSheet"->sheet+w,"sqrtSignChange"->sign,"logImaginaryChange"->N[2Pi w,MachinePrecision],"deltas"->deltas,"phases"->phases,"values"->values,"closureResidual"->res|>],theoremFailure];
End[];
EndPackage[];
