Get[FileNameJoin[{DirectoryName[$InputFileName],"..","wolfram","FiniteMcmc.wl"}]];
rows=Flatten[(Select[Import[#,"Lines"],!StringStartsQ[#,"#"]&]& /@ Sort[FileNames["mcmc-fixtures-*.tsv",DirectoryName[$InputFileName]]]),1];
rows=StringSplit[#,"\t"]& /@ rows;
num[s_String]:=If[s==="null",Null,If[StringMatchQ[s,RegularExpression["[+-]?[0-9]+(\\.[0-9]+)?([eE][+-]?[0-9]+)?"]],ToExpression[StringReplace[s,{"e"->"*^","E"->"*^"}]],$Failed]];
vec[s_String]:=If[s==="-",{},num /@ StringSplit[s,","]];
mat[s_String]:=vec /@ StringSplit[s,";"];
stored[x_]:=If[MachineNumberQ[x],SetPrecision[x,Infinity],x];
near[a_,b_,rel_:False]:=If[b===Null,a===Null,NumberQ[a]&&NumberQ[b]&&TrueQ[Abs[stored[a]-stored[b]]<=2/10^11 If[rel,Max[1/10^300,Abs[stored[b]]],Max[1,Abs[stored[b]]]]]];
cmp[a_,b_]:=ListQ[a]&&ListQ[b]&&Length[a]==Length[b]&&And@@MapThread[near,{a,b}];
matrix[a_,b_]:=ListQ[a]&&ListQ[b]&&Length[a]==Length[b]&&And@@MapThread[cmp,{a,b}];
grid[a_,b_,n_]:=ListQ[a]&&ListQ[b]&&Length[a]==Length[b]&&And@@MapThread[(#1==#2||(n>0&&Abs[#1-#2]<=1))&,{a,b}];
grids[a_,b_,n_]:=ListQ[a]&&ListQ[b]&&Length[a]==Length[b]&&And@@MapThread[grid[#1,#2,n]&,{a,b}];
conditional[a_,s_,n_]:=Module[{b=StringSplit[s,";"]},Length[a]==Length[b]&&And@@MapThread[If[#2==="-",#1===Null,grid[#1,vec[#2],n]]&,{a,b}]];
cls[r_,s_,n_]:=Module[{v={Boole[r["irreducible"]],If[r["period"]===Null,-1,r["period"]],If[r["aperiodic"]===Null,-1,Boole[r["aperiodic"]]]}},v===vec[s]||n>0];
flag[s_]:=s==="1";
rowTest[z_]:=Module[{t=First[z],a=Rest[z],r,q},
 Switch[t,
 "M",r=MhKernel[vec[a[[1]]],mat[a[[2]]]];AssociationQ[r]&&cmp[r["target"],vec[a[[3]]]]&&matrix[r["proposal"],mat[a[[4]]]]&&matrix[r["kernel"],mat[a[[5]]]]&&matrix[r["acceptance"],mat[a[[6]]]]&&grids[r["proposalGridCounts"],mat[a[[7]]],r["nearProposalGridBoundaries"]]&&grids[r["acceptGridCounts"],mat[a[[8]]],r["nearAcceptanceGridBoundaries"]]&&matrix[r["gridKernel"],mat[a[[9]]]]&&cls[r["idealClass"],a[[10]],r["nearBalancePairs"]]&&cls[r["gridClass"],a[[11]],r["nearProposalGridBoundaries"]+r["nearAcceptanceGridBoundaries"]],
 "H",r=MhSample[vec[a[[1]]],mat[a[[2]]],Sequence@@(num /@ a[[3;;5]])];AssociationQ[r]&&r["states"]===vec[a[[6]]]&&r["proposals"]===vec[a[[7]]]&&(Boole /@ r["accepted"])===vec[a[[8]]]&&Lookup[r,{"acceptCount","moveCount","seed"}]===(num /@ a[[9;;11]]),
 "G",r=GibbsKernel[mat[a[[1]]]];AssociationQ[r]&&cmp[r["target"],vec[a[[2]]]]&&matrix[r["kernel"],mat[a[[3]]]]&&matrix[r["gridKernel"],mat[a[[4]]]]&&cls[r["idealClass"],a[[5]],0]&&cls[r["gridClass"],a[[6]],r["nearConditionalGridBoundaries"]]&&conditional[r["conditionalYGridCounts"],a[[7]],r["nearConditionalGridBoundaries"]]&&conditional[r["conditionalXGridCounts"],a[[8]],r["nearConditionalGridBoundaries"]],
 "T",r=GibbsSample[mat[a[[1]]],Sequence@@(num /@ a[[2;;4]])];AssociationQ[r]&&r["states"]===vec[a[[5]]]&&r["updates"]===vec[a[[6]]]&&Lookup[r,{"moveCount","seed"}]===(num /@ a[[7;;8]]),
 "R",r=RejectionReference[vec[a[[1]]],vec[a[[2]]]];q=RejectionSamples[vec[a[[1]]],vec[a[[2]]],Sequence@@(num /@ a[[3;;5]])];AssociationQ[r]&&AssociationQ[q]&&cmp[r["target"],vec[a[[6]]]]&&cmp[r["proposal"],vec[a[[7]]]]&&near[r["envelope"],num[a[[8]]],True]&&cmp[r["acceptance"],vec[a[[9]]]]&&grid[r["proposalGridCounts"],vec[a[[10]]],r["nearProposalGridBoundaries"]]&&grid[r["acceptGridCounts"],vec[a[[11]]],r["nearAcceptanceGridBoundaries"]]&&near[r["gridAcceptance"],num[a[[12]]]]&&q["complete"]===flag[a[[13]]]&&q["values"]===vec[a[[14]]]&&Lookup[q,{"seed","attempts","acceptedBeforeExhaustion"}]===(num /@ a[[15;;17]]),
 "X",r=ExactKernelCertificate[vec[a[[1]]],mat[a[[2]]],num[a[[3]]]];AssociationQ[r]&&r["detailedBalance"]===flag[a[[4]]]&&r["invariant"]===flag[a[[5]]]&&Lookup[r,{"maxBalanceNumerator","maxInvarianceNumerator"}]===(num /@ a[[6;;7]]),
 "A",ExactMhAcceptance[vec[a[[1]]],mat[a[[2]]],num[a[[3]]],num[a[[4]]]]===(num /@ a[[5;;6]]),
 "D",r=McmcDiagnostics[vec[a[[1]]],Sequence@@(num /@ a[[2;;4]])];AssociationQ[r]&&r["count"]===num[a[[5]]]&&near[r["mean"],num[a[[6]]],True]&&near[r["variance"],num[a[[7]]],True]&&cmp[r["autocorrelation"],vec[a[[8]]]]&&cmp[Lookup[r,{"tau","ess"}],vec[a[[9]]]]&&r["usedLags"]===num[a[[10]]]&&r["windowExhausted"]===flag[a[[11]]]&&r["negativeCorrelation"]===flag[a[[12]]]&&r["constant"]===flag[a[[13]]],
 _,False]];
q={{0,1},{1,0}};
tests=Join[{VerificationTest[Length[rows],285]},Table[VerificationTest[rowTest[rows[[i]]],True,TestID->"fixture-"<>ToString[i]],{i,Length[rows]}],{
 VerificationTest[Module[{r=MhKernel[{1.,N[2^-399]},q]},stored[r["kernel"][[1,2]]]>0&&stored[r["gridKernel"][[1,2]]]==0&&r["idealClass"]["irreducible"]&&!r["gridClass"]["irreducible"]],True],
 VerificationTest[Module[{r=MhKernel[{1.,N[1+2^-52]},q]},stored[r["kernel"][[2,2]]]>0&&stored[r["gridKernel"][[2,2]]]==0&&r["idealClass"]["period"]==1&&r["gridClass"]["period"]==2&&r["lostHolds"]>0&&r["nearBalancePairs"]>0&&r["lostRejectionBins"]>0],True],
 VerificationTest[MhKernel[{4,6},{{3,2},{0,1}}]["kernel"],{{1.,0.},{0.,1.}}],
 VerificationTest[MhKernel[{1.,N[2^-401]},q],$Failed],
 VerificationTest[MhSample[{1,0},q,1,42,1],$Failed],
 VerificationTest[Module[{w={1,2,3},p={{1,2,3},{3,1,2},{1,1,1}},a,b,c},a=MhSample[w,p,0,42,30];b=MhSample[w,p,0,42,10];c=MhSample[w,p,Last[b["states"]],b["seed"],20];Join[b["states"],Rest[c["states"]]]===a["states"]&&Join[b["proposals"],c["proposals"]]===a["proposals"]&&c["seed"]===a["seed"]],True],
 VerificationTest[Module[{w={{1,2},{3,4}},a,b,c},a=GibbsSample[w,0,42,30];b=GibbsSample[w,0,42,10];c=GibbsSample[w,Last[b["states"]],b["seed"],20];Join[b["states"],Rest[c["states"]]]===a["states"]&&Join[b["updates"],c["updates"]]===a["updates"]&&c["seed"]===a["seed"]],True],
 VerificationTest[RejectionSamples[{1,1},{1,1},42,4,2],<|"complete"->False,"values"->{},"seed"->42,"attempts"->2,"acceptedBeforeExhaustion"->2|>],
 VerificationTest[RejectionReference[{1,1},{1,0}],$Failed],
 VerificationTest[ExactKernelCertificate[{1,1,1},{{0,4,0},{0,0,4},{4,0,0}},4],<|"detailedBalance"->False,"invariant"->True,"maxBalanceNumerator"->4,"maxInvarianceNumerator"->0|>],
 VerificationTest[ExactKernelCertificate[{1,1},{{2,3},{2,2}},4],$Failed],
 VerificationTest[ExactMhAcceptance[{0,1},{{1,1},{1,1}},0,1],$Failed],
 VerificationTest[McmcDiagnostics[{0,1,0,1,0,1},0,4]["ess"],6.],
 VerificationTest[McmcDiagnostics[{.1,.1,.1},0,2]["ess"],Null],
 VerificationTest[McmcDiagnostics[{1,2},0,2],$Failed]
 }];
report=TestReport[tests];Print[report];Exit[If[TrueQ[report["ReportSucceeded"]],0,1]];
