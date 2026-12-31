Get[FileNameJoin[{DirectoryName[$InputFileName],"..","wolfram","BurgersSpectral.wl"}]];
rows=StringSplit[#,"|"]& /@ Flatten[Import[#,"Lines"]& /@ Sort[FileNames["burgers-spectral-*.tsv",FileNameJoin[{DirectoryName[$InputFileName],"fixtures"}]]]];
stored[x_]:=If[Head[x]===Real,SetPrecision[x,Infinity],x];
num[s_String]:=If[StringMatchQ[s,RegularExpression["[+-]?[0-9]+(\\.[0-9]+)?([eE][+-]?[0-9]+)?"]],
 Module[{parts=StringSplit[ToLowerCase[s],"e"],mant,sgn=1,dec,digits,ex,v},mant=First[parts];ex=If[Length[parts]==2,ToExpression[Last[parts]],0];If[StringStartsQ[mant,"-"],sgn=-1;mant=StringDrop[mant,1]];If[StringStartsQ[mant,"+"],mant=StringDrop[mant,1]];
 dec=StringSplit[mant,"."];digits=StringJoin[dec];v=sgn FromDigits[digits] 10^(ex-If[Length[dec]==2,StringLength[Last[dec]],0]);N[v,MachinePrecision]],$Failed];
vec[s_]:=num /@ StringSplit[s,","];
pairs[s_]:=Partition[vec[s],2];
maxabs[v_]:=Max[0,Sequence@@(Abs[stored[#]]& /@ v)];
near[a_,b_,s_,tol_:5 10^-10]:=ListQ[a]&&ListQ[b]&&Length[a]==Length[b]&&maxabs[(stored /@ a)-(stored /@ b)]<=tol Max[s,10^-300];
rowTest[q_]:=Module[{m=num[q[[2]]],n=FromDigits[q[[3]]],nu=num[q[[4]]],c,conv,r,en,z,mass,dt,steps,record,ex},
 If[q[[1]]==="R",c=pairs[q[[5]]];conv=vec[q[[6]]];r=vec[q[[7]]];en=vec[q[[8]]];z=SpectralBurgersRhs[m,c,n,nu];If[!AssociationQ[z],Return[False]];mass=2 Total[Abs[Flatten[Map[stored,c,{2}]Map[stored,z["derivative"],{2}]]]];
 near[Flatten[z["convolution"]],conv,Max[maxabs[conv],maxabs[Flatten[c]]^2]]&&near[Flatten[z["derivative"]],r,Max[maxabs[r],maxabs[Flatten[c]]^2]]&&near[Lookup[z,{"fluctuationEnergy","dissipation"}],en[[1;;2]],maxabs[en[[1;;2]]]]&&near[{z["tailFraction"]},{en[[3]]},1]&&Abs[stored[z["energyBalanceResidual"]]]<=5 10^-10 Max[mass,stored[z["dissipation"]],10^-300],
 dt=num[q[[5]]];steps=FromDigits[q[[6]]];record=FromDigits[q[[7]]];c=pairs[q[[8]]];ex=vec[q[[9]]];en=vec[q[[10]]];z=SpectralBurgersSolve[m,c,n,nu,dt,steps,record];If[!AssociationQ[z]||!TrueQ[z["resolved"]],Return[False]];z["acceptedSteps"]==steps&&z["mean"]===m&&near[Flatten[z["modes"]],ex,maxabs[ex]]&&near[Lookup[z,{"fluctuationEnergy","dissipation"}],en[[1;;2]],maxabs[en[[1;;2]]]]&&near[{z["tailFraction"]},{en[[3]]},1]&&Last[z["frames"]]["step"]==steps]];
tests=Join[{VerificationTest[Length[rows],96]},Table[VerificationTest[rowTest[rows[[i]]],True,TestID->"fixture-"<>ToString[i]],{i,Length[rows]}],{
 VerificationTest[Module[{z=SpectralBurgersSolve[4,{{0,0}},8,0,.0625,3,2]},z["resolved"]&&z["fftCalls"]==0&&z["directComponentsTotal"]==0&&z["values"]===ConstantArray[4.,8]],True],
 VerificationTest[SpectralBurgersSolve[4,{{0,0}},8,0,.06250000000000001,1]["acceptedSteps"],0],
 VerificationTest[Module[{c={{0,.125},{.11366217835321021,.06753778823351747},{-.09460031191349103,-.0520183545683928},{-.03492693727486573,-.12374906207505568}},dt=.09597407264994287,z,p},z=SpectralBurgersSolve[0,c,16,0,dt,5,5];p=SpectralBurgersSolve[0,c,16,0,dt,2,5];!z["resolved"]&&z["acceptedSteps"]==2&&z["modes"]===p["modes"]&&Last[z["frames"]]["step"]==2],True],
 VerificationTest[SpectralBurgersRhs[2^-1074,{{.1,0}},8,0],$Failed],
 VerificationTest[SpectralBurgersRhs[0,{{.1,0}},8,2^-1074],$Failed],
 VerificationTest[SpectralBurgersRhs[0,{{.1,0}},8,2^-1022],$Failed],
 VerificationTest[near[Last[SpectralBurgersRhs[1.*^-100,Join[ConstantArray[{0,0},127],{{.1,0}}],512,1.*^-100]["derivative"]],{-1.6384*^-97,-1.28*^-99},1.6384*^-97,2 10^-15],True],
 VerificationTest[SpectralBurgersRhs[0,{{1.*^-101,0}},8,0],$Failed],
 VerificationTest[SpectralBurgersRhs[0,ConstantArray[{0,0},3],8,0],$Failed],
 VerificationTest[Module[{z=SpectralBurgersSolve[1,{{1.*^-100,0}},8,0,.001,1]},z["resolved"]&&z["sampleVisibility"]===1.&&z["values"]===ConstantArray[1.,8]],True],
 VerificationTest[Module[{c=Join[ConstantArray[{0,0},15],{{1.*^-100,0}}],z},z=SpectralBurgersSolve[0,c,64,1,.001953125,286,286];z["resolved"]&&stored[z["fluctuationEnergy"]]==0&&TrueQ[z["energyUnderflow"]]&&z["tailFraction"]===1.&&stored[z["dissipation"]]==80 2^-1074&&stored[z["energyDerivative"]]==-stored[z["dissipation"]]&&stored[z["energyBalanceResidual"]]==0],True]
}];
report=TestReport[tests];Print[report];Exit[If[TrueQ[report["ReportSucceeded"]],0,1]];
