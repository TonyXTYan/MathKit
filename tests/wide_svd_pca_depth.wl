Get["wolfram/SVD.wl"];
num[s_] := If[StringMatchQ[s,RegularExpression["[+-]?[0-9]+(?:\\.[0-9]*)?(?:[eE][+-]?[0-9]+)?"]],ToExpression[StringReplace[s,{"e"->"*^","E"->"*^"}]],$Failed];
arr[s_] := num /@ StringSplit[s,","];
sc[v_] := Module[{s=Max[Abs[Flatten[v]]]},If[s==0,1.,s]];
close[a_,b_,s_] := Length[Flatten[a]]==Length[Flatten[b]]&&TrueQ[Max[Abs[Flatten[a]-Flatten[b]]]<=5*^-11 s];
nrm[v_] := Module[{m=Max[0.,Abs[Flatten[v]]]},If[m==0,0.,m Sqrt[Total[(Flatten[v]/m)^2]]]];
ortho[q_,p_] := TrueQ[Max[Abs[Flatten[Transpose[q].q-IdentityMatrix[p]]]]<1*^-10];
fixturePass[line_] := Module[{x=StringSplit[line,"|"],m,n,p,A,s,g,t,k,rt,res,target,std,v,cov,s2},
 m=num[x[[2]]];n=num[x[[3]]];p=Min[m,n];A=Partition[arr[x[[4]]],n];s=sc[A];k=num[x[[6]]];
 If[x[[1]]==="S",rt=num[x[[5]]];g=EconomySVD[A,rt];t=TruncatedEconomySVD[A,k,rt];If[!AssociationQ[g]||!AssociationQ[t],Return[False]];
 res=nrm[A/s-t["matrix"]/s];target=num[x[[10]]];
 Return[Dimensions[g["left"]]=={m,p}&&Dimensions[g["right"]]=={n,p}&&ortho[g["left"],p]&&ortho[g["right"],p]&&close[g["singularValues"],arr[x[[9]]],s]&&g["rankAmbiguous"]===(x[[8]]==="1")&&(g["rankAmbiguous"]||g["rank"]==num[x[[7]]])&&AllTrue[Drop[g["effectiveSingularValues"],g["rank"]],TrueQ[#==0]&]&&t["componentsUsed"]==Min[k,g["rank"]]&&close[{res,t["residualNorm"]/s},{target,target},1.]&&TrueQ[t["energyDiscrepancy"]<1*^-10]]];
 g=EconomyPCA[A,k,x[[5]]==="1"];If[!AssociationQ[g],Return[False]];
 std=arr[x[[9]]];v=arr[x[[11]]];cov=arr[x[[12]]];s2=num[x[[14]]];
 g["rank"]==num[x[[7]]]&&close[g["mean"],arr[x[[8]]],s]&&close[g["standardDeviation"],std,sc[std]]&&g["constantColumns"]===(#!=0&/@arr[x[[10]]])&&close[g["explainedVariance"],v,sc[v]]&&close[g["covariance"],cov,sc[cov]]&&Dimensions[g["components"]]=={n,p}&&ortho[g["components"],p]&&close[{g["residualNorm"]/s2},{num[x[[13]]]},1.]&&TrueQ[g["energyDiscrepancy"]<1*^-10]
];
lines=Flatten[Import[#,"Lines"]& /@ FileNames["wide-svd-pca-depth-*.txt","tests/fixtures"]];
capA=Table[If[j==i||j==i+16,17-i,0],{i,16},{j,128}];capS=EconomySVD[capA];capT=TruncatedEconomySVD[capA,3];z=EconomySVD[ConstantArray[0,{2,3}]];
pcaA=EconomyPCA[{{1,2,8,0},{2,6,8,1},{3,10,8,2}},1,True];
tiny=EconomyPCA[{{1.*^-160,2.*^-160,4.*^-160},{2.*^-160,3.*^-160,4.*^-160},{3.*^-160,4.*^-160,4.*^-160}},1,True];
image=Table[1+i j+i i Mod[j,7],{i,0,15},{j,0,63}];low=TruncatedEconomySVD[image,1];full=TruncatedEconomySVD[image,3];
report=TestReport[{
 VerificationTest[EconomySVD[{{2,0,0},{0,2,0}}]["basisAmbiguous"],True],
 VerificationTest[TruncatedEconomySVD[{{2,0,0},{0,2,0}},1]["selectionAmbiguous"],True],
 VerificationTest[AssociationQ[full]&&full["rank"]==3&&TrueQ[full["relativeResidual"]<1*^-10&&low["relativeResidual"]>full["relativeResidual"]+1*^-4],True],
 VerificationTest[Length[lines],93],
 VerificationTest[AllTrue[lines,fixturePass],True],
 VerificationTest[AssociationQ[capS]&&capS["rank"]==16&&capS["transposed"]&&ortho[capS["left"],16]&&ortho[capS["right"],16]&&close[capS["singularValues"],Sqrt[2] Range[16,1,-1],32],True],
 VerificationTest[AssociationQ[capT]&&TrueQ[capT["energyDiscrepancy"]<1*^-10],True],
 VerificationTest[close[EconomySVD[Transpose[capA]]["singularValues"],capS["singularValues"],32],True],
 VerificationTest[z["rank"]==0&&ortho[z["left"],2]&&ortho[z["right"],2],True],
 VerificationTest[EconomySVD[{{1,0,0},{0,1.*^-12,0}}]["rankAmbiguous"],True],
 VerificationTest[pcaA["constantColumns"],{False,False,True,False}],
 VerificationTest[close[Diagonal[pcaA["covariance"]],{1,1,0,1},1.],True],
 VerificationTest[close[Diagonal[tiny["covariance"]],{1,1,0},1.],True],
 VerificationTest[EconomySVD[{}],$Failed],
 VerificationTest[EconomySVD[{{1},{1,2}}],$Failed],
 VerificationTest[EconomySVD[{{True}}],$Failed],
 VerificationTest[EconomySVD[{{Infinity}}],$Failed],
 VerificationTest[EconomySVD[{{1.*^101}}],$Failed],
 VerificationTest[EconomySVD[{{1.*^-201}}],$Failed],
 VerificationTest[EconomySVD[{{1,1.*^-101}}],$Failed],
 VerificationTest[EconomySVD[ConstantArray[0,{17,17}]],$Failed],
 VerificationTest[EconomySVD[ConstantArray[0,{1,129}]],$Failed],
 VerificationTest[EconomySVD[{{1}},1.*^-13],$Failed],
 VerificationTest[TruncatedEconomySVD[{{1,2}},2],$Failed],
 VerificationTest[EconomyPCA[{{1,2}},0],$Failed],
 VerificationTest[EconomyPCA[{{1},{2}},1,1],$Failed],
 VerificationTest[EconomyPCA[{{1.*^-160},{2.*^-160}},1,False],$Failed]
}];Print[report];Exit[If[TrueQ[report["ReportSucceeded"]],0,1]];
