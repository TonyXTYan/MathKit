Get[FileNameJoin[{DirectoryName[$InputFileName],"..","wolfram","FiniteChannel.wl"}]];
rows=Flatten[(Select[Import[#,"Lines"],!StringStartsQ[#,"#"]&]& /@ Sort[FileNames["finite-channel-*.tsv",FileNameJoin[{DirectoryName[$InputFileName],"fixtures"}]]]),1];
rows=StringSplit[#,"\t"]& /@ rows;
num[s_String]:=If[s==="null",Null,If[StringMatchQ[s,RegularExpression["[+-]?[0-9]+(\\.[0-9]+)?([eE][+-]?[0-9]+)?"]],ToExpression[StringReplace[s,{"e"->"*^","E"->"*^"}]],$Failed]];
vec[s_]:=num /@ StringSplit[s,","];
mat[s_]:=vec /@ StringSplit[s,";"];
near[x_,y_]:=If[y===Null,x===Null,NumberQ[x]&&NumberQ[y]&&Abs[fcStored[x]-fcStored[y]]<=2/10^11 Max[1/10^20,Abs[fcStored[y]]]];
cmp[x_,y_]:=ListQ[x]&&ListQ[y]&&Length[x]==Length[y]&&And@@MapThread[near,{x,y}];
rowTest[z_]:=Module[{t=First[z],a=Rest[z],r,W,n,b,C},
 Switch[t,
 "I",r=finiteChannelInformation[vec[a[[1]]],mat[a[[2]]]];AssociationQ[r]&&r["jointTicks"]===mat[a[[3]]]&&r["outputTicks"]===vec[a[[4]]]&&r["jointTotal"]===num[a[[5]]]&&cmp[Lookup[r,{"inputEntropy","outputEntropy","conditionalEntropy","mutualInformation"}],vec[a[[6]]]]&&cmp[r["rowDivergences"],vec[a[[7]]]]&&near[r["upperBound"],First[vec[a[[8]]]]]&&r["mutualInformation"]===r["lowerBound"],
 "C",W=mat[a[[1]]];n=num[a[[2]]];r=binaryChannelCapacityGrid[W,n];b=vec[a[[3]]];C=b[[3]];AssociationQ[r]&&cmp[Lookup[r,{"lowerBound","upperBound"}],b[[1;;2]]]&&fcStored[r["lowerBound"]]<=fcStored[C]+10^-14&&fcStored[r["upperBound"]]>=fcStored[C]-10^-14&&r["examined"]===n+1&&Total[r["lowerPriorTicks"]]==n&&Total[r["upperPriorTicks"]]==n&&near[finiteChannelInformation[r["lowerPriorTicks"],W]["lowerBound"],r["lowerBound"]]&&near[finiteChannelInformation[r["upperPriorTicks"],W]["upperBound"],r["upperBound"]]&&near[r["dualGap"],N[fcStored[r["upperBound"]]-fcStored[r["lowerBound"]]]],
 "E",secdedEncode[num[a[[1]]]]===num[a[[2]]],
 "D",r=secdedDecode[num[a[[1]]]];b=vec[a[[2]]];AssociationQ[r]&&r["status"]==={"clean","correctedSingle","detectedDouble"}[[b[[1]]+1]]&&Lookup[r,{"syndrome","overallParity","corrected","correctedPosition","data"}]===b[[2;;6]],
 _,False]];
allCases=Flatten[Table[With[{w=secdedEncode[d]},Join[{VerificationTest[secdedDecode[w]["data"],d]},Table[VerificationTest[Lookup[secdedDecode[BitXor[w,2^i]],{"status","corrected","correctedPosition","data"}],{"correctedSingle",w,i+1,d}],{i,0,7}],Flatten[Table[VerificationTest[Lookup[secdedDecode[BitXor[w,2^i,2^j]],{"status","corrected","data"}],{"detectedDouble",Null,Null}],{i,0,7},{j,i+1,7}],1]]],{d,0,15}],1];
tests=Join[{VerificationTest[Length[rows],460],VerificationTest[Length[allCases],592]},
 Table[VerificationTest[rowTest[rows[[i]]],True,TestID->"fixture-"<>ToString[i]],{i,Length[rows]}],allCases,{
 VerificationTest[Lookup[finiteChannelInformation[{1,0},{{1,0},{0,1}}],{"mutualInformation","upperBound","rowDivergences"}],{0.,Null,{0.,Null}}],
 VerificationTest[fcStored[finiteChannelInformation[{999,1},{{500,500},{501,499}}]["mutualInformation"]]>0,True],
 VerificationTest[finiteChannelInformation[{1,999},{{1,999},{1,999}}]["mutualInformation"],0.],
 VerificationTest[secdedDecode[BitXor[secdedEncode[0],7]]["data"]!=0,True],
 VerificationTest[finiteChannelInformation[{1},{{0}}],$Failed],
 VerificationTest[finiteChannelInformation[{1,1},{{1,0},{1,1}}],$Failed],
 VerificationTest[finiteChannelInformation[{1000,1},{{1},{1}}],$Failed],
 VerificationTest[finiteChannelInformation[{1},{{1001}}],$Failed],
 VerificationTest[finiteChannelInformation[{True},{{1}}],$Failed],
 VerificationTest[binaryChannelCapacityGrid[{{1}},100],$Failed],
 VerificationTest[binaryChannelCapacityGrid[{{1},{1}},1],$Failed],
 VerificationTest[secdedEncode[16],$Failed],
 VerificationTest[secdedDecode[256],$Failed],
 VerificationTest[secdedDecode[1.2],$Failed]}];
report=TestReport[tests];Print[report];Exit[If[TrueQ[report["ReportSucceeded"]],0,1]];
