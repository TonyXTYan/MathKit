Get["wolfram/TimeFrequency.wl"];
num[s_] := If[StringMatchQ[s,RegularExpression["[+-]?[0-9]+(?:\\.[0-9]*)?(?:[eE][+-]?[0-9]+)?"]],ToExpression[StringReplace[s,{"e"->"*^","E"->"*^"}]],$Failed];
arr[s_] := num /@ StringSplit[s,","];
sc[v_] := With[{s=Max[Abs[Flatten[v]]]},If[s==0,1.,s]];
close[a_,b_,s_] := Length[Flatten[a]]==Length[Flatten[b]]&&TrueQ[Max[Abs[Flatten[a]-Flatten[b]]]<=3*^-10 s];
fixturePass[line_] := Module[{x=StringSplit[line,"|"],a,b,g,l,hop,f,fs,kind,boundary,center,power,density,inv},
 If[x[[1]]==="C",a=arr[x[[3]]];b=arr[x[[4]]];g=If[x[[2]]==="1",CircularConvolution[a,b],LinearConvolution[a,b]];
  Return[AssociationQ[g]&&close[g["samples"],arr[x[[5]]],sc[a] sc[b]]]];
 a=arr[x[[2]]];{l,hop,f,fs}=num/@x[[3;;6]];kind=x[[7]];boundary=x[[8]];center=x[[9]]==="1";
 g=STFT[a,l,hop,f,fs,kind,boundary,center];If[!AssociationQ[g],Return[False]];
 power=arr[x[[13]]];density=arr[x[[14]]];
 If[!(g["starts"]==arr[x[[11]]]&&close[g["frames"],arr[x[[12]]],sc[a]]&&close[g["power"],power,sc[power]]&&close[g["density"],density,sc[density]]),Return[False]];
 inv=InverseSTFT[g["frames"],Length[a],l,hop,f,fs,kind,boundary,center];
 If[x[[10]]==="1",AssociationQ[inv]&&close[inv["samples"],a,sc[a]]&&close[inv["coverage"],arr[x[[15]]],sc[arr[x[[15]]]]],inv===$Failed]];
lines=Flatten[Import[#,"Lines"]& /@ FileNames["time-frequency-*.txt","tests/fixtures"]];
s=STFT[{1,-1,1,-1},4,4,4,16,"rectangular","valid",False];
tiny=STFT[{1.*^-150},1,1,4096,1.*^-12,"rectangular"];
cancel=LinearConvolution[{1.*^100,1,-1.*^100},{1,1,1}];
large=LinearConvolution[ConstantArray[1,300],ConstantArray[1,300]];
tm=STFT[{1,2,3,4,5},4,2,8,10];
report=TestReport[{
 VerificationTest[tm["starts"],{-2,0,2}],
 VerificationTest[close[tm["times"],{-.05,.15,.35},1.]&&close[tm["frequencyHz"],{0,1.25,2.5,3.75,5},5.],True],
 VerificationTest[Length[lines],111],
 VerificationTest[AllTrue[lines,fixturePass],True],
 VerificationTest[close[s["frames"][[1]],{{0,0},{0,0},{1,0},{0,0}},1.],True],
 VerificationTest[close[s["power"][[1]],{0,0,1},1.]&&close[s["density"][[1]],{0,0,.25},1.]&&s["frequencyHz"]=={0,4,8},True],
 VerificationTest[close[{tiny["density"][[1,1]]},{1.*^-288},1.*^-288],True],
 VerificationTest[close[InverseSTFT[tiny["frames"],1,1,1,4096,1.*^-12,"rectangular"]["samples"],{1.*^-150},1.*^-150],True],
 VerificationTest[STFT[{1.*^100,1,-1.*^100},3,3,3,1,"rectangular","valid",False]["frames"][[1,1,1]],1./3],
 VerificationTest[AssociationQ[cancel]&&cancel["samples"][[3]]==1&&cancel["directReference"]&&cancel["corrections"]>0,True],
 VerificationTest[AssociationQ[large]&&!large["directReference"]&&large["referenceResidual"]===Null&&close[{large["samples"][[300]]},{300},300],True],
 VerificationTest[FrameWindow[1],{1.}],
 VerificationTest[STFT[{},1,1],$Failed],
 VerificationTest[STFT[{Infinity},1,1],$Failed],
 VerificationTest[STFT[{True},1,1],$Failed],
 VerificationTest[STFT[{1.*^-151},1,1],$Failed],
 VerificationTest[STFT[{1},0,1],$Failed],
 VerificationTest[STFT[{1},1,0],$Failed],
 VerificationTest[STFT[{1},2,1,1],$Failed],
 VerificationTest[STFT[{1},1,1,257],$Failed],
 VerificationTest[STFT[{1},1,1,1,Infinity],$Failed],
 VerificationTest[STFT[{1},1,1,1,1,"bad"],$Failed],
 VerificationTest[STFT[{1},1,1,1,1,"hann","valid",True],$Failed],
 VerificationTest[STFT[ConstantArray[1,1000],2048,1,4096],$Failed],
 VerificationTest[CircularConvolution[{1},{1,2}],$Failed],
 VerificationTest[CircularConvolution[ConstantArray[1,257],ConstantArray[1,257]],$Failed],
 VerificationTest[InverseSTFT[{},2,2,1],$Failed],
 VerificationTest[InverseSTFT[{{{1,1}}},1,1,1],$Failed]
}];Print[report];Exit[If[TrueQ[report["ReportSucceeded"]],0,1]];
