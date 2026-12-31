Get[FileNameJoin[{DirectoryName[$InputFileName],"..","wolfram","ShortestPath.wl"}]];
spVec[s_]:=(If[#=="-",Null,FromDigits[#]]&)/@StringSplit[s,","];
rows=Import[FileNameJoin[{DirectoryName[$InputFileName],"fixtures","shortest-path.tsv"}],"Lines"];
spFixture[l_]:=Module[{ns,es,ds,ps,os,n,s,e,r}, {ns,es,ds,ps,os}=StringSplit[l,"\t"];{n,s}=spVec[ns];e=If[es=="-",{},spVec/@StringSplit[es,";"]];r=ShortestPathCertificate[n,e,s];
 r["distances"]===spVec[ds]&&r["parents"]===spVec[ps]&&r["settledOrder"]===spVec[os]&&VerifyShortestPathCertificate[n,e,s,r["distances"],r["parents"]]];
report=TestReport[Join[Map[VerificationTest[spFixture[#],True]&,rows],
 {VerificationTest[ShortestPathCertificate[2,{{0,1,-1}},0],$Failed],
 VerificationTest[VerifyShortestPathCertificate[4,{{0,1,0},{0,2,0},{1,2,0},{2,1,0}},0,{0,0,0,Null},{Null,3,2,Null}],False],
 VerificationTest[VerifyShortestPathCertificate[4,{{0,1,0},{0,2,0},{1,2,0},{2,1,0}},0,{0,0,0,Null},{Null,0,2,Null}],True]}]];
Print[report];Exit[If[TrueQ[report["ReportSucceeded"]],0,1]];
