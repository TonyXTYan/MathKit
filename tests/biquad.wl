Get[FileNameJoin[{DirectoryName[$InputFileName],"..","wolfram","Biquad.wl"}]];
num[s_] := If[StringMatchQ[s,RegularExpression["[+-]?[0-9]+(\\.[0-9]*)?([eE][+-]?[0-9]+)?"]],N[ToExpression[StringReplace[s,{"e"->"*^","E"->"*^"}]]],$Failed];
lines=Import[FileNameJoin[{DirectoryName[$InputFileName],"fixtures-biquad.txt"}],"Lines"];
checks[row_] := Module[{v=StringSplit[row],x,r,re,im,g},
 If[Length[v]!=7,Return[False]];x=num/@v[[2;;6]];If[MemberQ[x,$Failed],Return[False]];
 r=BiquadResponse[v[[1]],x[[1]],x[[2]],x[[3]]];If[!AssociationQ[r],Return[False]];{re,im}=x[[4;;5]];
 TrueQ[Abs[(r["re"]-re)+I(r["im"]-im)]<=10^-10 Max[10^-290,Abs[re+I im]]]&&
 If[Last[v]=="null",r["phase"]===Null&&r["groupDelay"]===Null,g=num[Last[v]];TrueQ[Abs[r["groupDelay"]-g]<=10^-9 Max[1,Abs[g]]]]];
s={"lowpass",.025,.707};
m=BiquadMetrics[Sequence@@s,2048];
l=FilteredLockIn[Table[2 Cos[2 Pi .125 j+.3],{j,0,2047}],.125,0.,{s,s}];
det=FilteredLockIn[Table[Cos[2 Pi (.125+1/256) j],{j,0,2047}],.125,0.,{s,s}];
report=TestReport[Join[(VerificationTest[checks[#],True]&/@lines),{
 VerificationTest[m["settled"],True],
 VerificationTest[Abs[m["noiseGain"]-Total[m["impulse"]^2]]<10^-10,True],
 VerificationTest[Abs[Last[FilterCascade[ConstantArray[1.,2048],{s,s}]]-1]<10^-10,True],
 VerificationTest[Abs[CascadeResponse[{s,s},.1]["groupDelay"]-2 BiquadResponse[Sequence@@s,.1]["groupDelay"]]<10^-10,True],
 VerificationTest[Abs[l["coherent"]["x"]-2 Cos[.3]]<10^-10,True],
 VerificationTest[Abs[l["coherent"]["y"]-2 Sin[.3]]<10^-10,True],
 VerificationTest[Abs[Last[l["filtered"]]["amplitude"]-2]<2 10^-4,True],
 VerificationTest[Abs[Cos[det["filtered"][[1601]]["phase"]-det["filtered"][[1537]]["phase"]]]<10^-3,True],
 VerificationTest[BiquadResponse["notch",.1,16.,N[SetPrecision[.1,Infinity]+2^-56]]["magnitude"]>0,True],
 VerificationTest[Biquad["lowpass",.001,1],$Failed],
 VerificationTest[FilterCascade[{1.},{}],$Failed],
 VerificationTest[BiquadMetrics[Sequence@@s,2],$Failed],
 VerificationTest[FilteredLockIn[{1.},0,0,{s}],$Failed]}]];
Print[report];Exit[If[TrueQ[report["ReportSucceeded"]],0,1]];
