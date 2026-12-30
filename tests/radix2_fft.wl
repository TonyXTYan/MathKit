Get[FileNameJoin[{DirectoryName[$InputFileName],"..","wolfram","Radix2FFT.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName],"..","wolfram","Fourier.wl"}]];
unsignedInt[s_]:=If[s==="",0,FromDigits[s]];
signedInt[s_]:=Which[StringStartsQ[s,"-"],-unsignedInt[StringDrop[s,1]],StringStartsQ[s,"+"],unsignedInt[StringDrop[s,1]],True,unsignedInt[s]];
decimal[s_]:=Module[{a,body,sign=1,m,e=0,frac=0},
 If[!StringMatchQ[s,RegularExpression["[+-]?[0-9]+(\\.[0-9]+)?([eE][+-]?[0-9]+)?"]],Return[$Failed]];
 a=StringSplit[ToLowerCase[s],"e"];body=a[[1]];If[Length[a]==2,e=signedInt[a[[2]]]];
 If[StringStartsQ[body,"-"],sign=-1;body=StringDrop[body,1]];If[StringStartsQ[body,"+"],body=StringDrop[body,1]];
 m=StringSplit[body,"."];If[Length[m]==2,frac=StringLength[m[[2]]]];
 N[sign unsignedInt[StringJoin[m]] 10^(e-frac),MachinePrecision]];
pairs[s_]:=Partition[decimal/@StringSplit[s,","],2];
err[a_,b_,scale_]:=Max[Abs[Flatten[a-b]]]/scale;
lines=Flatten[Table[Import[FileNameJoin[{DirectoryName[$InputFileName],"fixtures","radix2-fft-"<>ToString[f]<>".txt"}],"Lines"],{f,4}]];
checks=Table[Module[{a=StringSplit[line,"|"],inv,x,y,b,scale,main},inv=a[[1]]=="1";x=pairs[a[[2]]];b=pairs[a[[3]]];
 scale=Max[Abs[Flatten[x]]] If[inv,Length[x],1];If[scale==0,scale=1];y=Radix2FFT[x,inv];
 VerificationTest[If[y===$Failed,False,err[y,b,scale]<2*10^-12&&If[inv,True,main=FourierCoefficients[x];err[y,main[[All,{2,3}]],scale]<2*10^-12]],True]],{line,lines}];
report=TestReport[Join[checks,{
 VerificationTest[Length[lines],84],VerificationTest[Radix2FFT[{}],$Failed],VerificationTest[Radix2FFT[{{1,0},{2,0},{3,0}}],$Failed],
 VerificationTest[Radix2FFT[{{1.*^101,0}}],$Failed],VerificationTest[Radix2FFT[{{1,0}},1],$Failed],
 VerificationTest[Radix2FFT[{{3.*^100,0}},True],$Failed],
 VerificationTest[Max[Abs[Flatten[Radix2FFT[{{1,0},{0,1},{-1,0},{0,-1}}]-{{0,0},{1,0},{0,0},{0,0}}]]],0.,SameTest->Equal]
}]];Print[report];Exit[If[TrueQ[report["ReportSucceeded"]],0,1]];
