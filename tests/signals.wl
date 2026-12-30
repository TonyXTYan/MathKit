Get[FileNameJoin[{DirectoryName[$InputFileName],"..","wolfram","Signals.wl"}]];
num[s_] := ToExpression[StringReplace[s,{"e"->"*^","E"->"*^"}]];
q[v_] := Lookup[v,{"x","y","amplitude"}];
eval[k_,args_] := Module[{a,r,s},
 If[k=="spectrum",
  s=RealSpectrum[num/@Drop[args,3],num[args[[2]]],args[[1]],num[args[[3]]]];
  Return[Join[Lookup[s,{"coherentGain","meanSquare"}],Flatten[Lookup[#,{"frequency","x","y","amplitude","power"}]&/@s["bins"]]]]];
 a=num/@args;
 Switch[k,
 "filter",Join[LowPass[Drop[a,2],a[[1]],a[[2]]],HighPass[Drop[a,2],a[[1]]]],
 "alias",{AliasFrequency@@a},
 "response", r=FilterResponse@@a;Join[Lookup[r["low"],{"x","y"}],Lookup[r["high"],{"x","y"}],{r["noiseGain"]}],
 "lockin",r=LockIn[Drop[a,3],a[[1]],a[[2]],a[[3]]];Join[r["mixedX"],r["mixedY"],Flatten[q/@r["filtered"]],q[r["coherent"]]],
 _, $Failed]];
near[a_,b_] := Length[a]==Length[b]&&And@@MapThread[Abs[#1-#2]<=3 10^-12 Max[1,Abs[#2]]&,{a,b}];
lines=Import[FileNameJoin[{DirectoryName[$InputFileName],"analysis","signal-fixtures.txt"}],"Lines"];
tests=Table[Module[{f=StringSplit[line,"|"],got,want},
 got=eval[f[[1]],StringSplit[f[[2]],","]];want=num/@StringSplit[f[[3]],","];
 VerificationTest[near[got,want],True]],{line,lines}];
relative[v_,w_] := TrueQ[Abs[v/w-1]<3 10^-12];
sameStored[v_,w_] := TrueQ[SetPrecision[v,Infinity]==SetPrecision[w,Infinity]];
big=1.*^100;alphaNearOne=N[1-2^-53];pole=1-alphaNearOne;
s3=RealSpectrum[{big,1,-big},1,"rectangular",3]["bins"][[1]];
s8=RealSpectrum[{big,1,-big},1,"rectangular",8]["bins"][[1]];
small=RealSpectrum[{1.*^-150,-1.*^-150},2];
r=FilterResponse[alphaNearOne,.5];
qc=LockIn[{big,0,-1,0,-big,0,0,0},.25,0,.5]["coherent"];
report=TestReport[Join[tests,{
 VerificationTest[relative[First[HighPass[{big},alphaNearOne]],pole big],True],
 VerificationTest[relative[Last[HighPass[ConstantArray[big,128],.5]],big 2^-128],True],
 VerificationTest[relative[Last[HighPass[{big,0},10.^-12]],-(1-10.^-12)10.^-12 big],True],
 VerificationTest[relative[Last[HighPass[{big,0},alphaNearOne]],-pole alphaNearOne big],True],
 VerificationTest[relative[r["high"]["x"],2 pole/(1+pole)]&&r["high"]["y"]==0,True],
 VerificationTest[relative[FilterResponse[alphaNearOne,.125]["high"]["x"],3.25176795283269*^-17],True],
 VerificationTest[Module[{tiny=FilterResponse[10.^-12,1.*^-162],neg=FilterResponse[10.^-12,-1.*^-162],t},
   t=(1-10.^-12)2 N[Pi] 1.*^-162/10.^-12;
   relative[tiny["high"]["x"],t^2+(2(1-10.^-12)N[Pi] 1.*^-162/10.^-12)(N[Pi] 1.*^-162)]&&
   relative[tiny["high"]["y"],t]&&relative[neg["high"]["y"],-t]&&
   relative[tiny["low"]["y"],-t]&&relative[neg["low"]["y"],t]],True],
 VerificationTest[Module[{ny=N[1/2-2^-54],expected=.2*.8*2 N[Pi] 2^-54/1.8^2},
   relative[FilterResponse[.2,ny]["high"]["y"],expected]&&relative[FilterResponse[.2,-ny]["high"]["y"],-expected]&&
   relative[FilterResponse[.2,ny]["low"]["y"],-expected]&&relative[FilterResponse[.2,-ny]["low"]["y"],expected]&&
   relative[LockIn[{0,1},N[1/4+2^-54],0,.5]["mixedX"][[2]],-4 N[Pi] 2^-54]],True],
 VerificationTest[Module[{f=N[1/12],step=N[2^-56],sample},
   sample[freq_,j_]:=LockIn[Append[ConstantArray[0.,j],big],freq,0.,.5];
   And@@Table[
     relative[sample[sign f,3]["mixedX"][[4]],2 big Sin[2 N[Pi] step]]&&
     relative[sample[sign f,6]["mixedY"][[7]],-sign 2 big Sin[2 N[Pi] 2 step]]&&
     relative[sample[sign f,9]["mixedX"][[10]],-2 big Sin[2 N[Pi] 3 step]]&&
     relative[sample[sign f,12]["mixedY"][[13]],sign 2 big Sin[2 N[Pi] 4 step]]&&
     relative[sample[sign (f+step),3]["mixedX"][[4]],-2 big Sin[2 N[Pi] 2 step]]&&
     sameStored[sample[sign .25,3]["mixedX"][[4]],0.]&&
     sameStored[sample[sign .25,4]["mixedY"][[5]],0.]&&
     relative[sample[sign .125,1]["mixedX"][[2]],N[Sqrt[2]] big],
     {sign,{-1,1}}]],True],
 VerificationTest[relative[s3["x"],1/3]&&relative[s3["amplitude"],1/3]&&relative[s3["power"],1/9],True],
 VerificationTest[relative[s8["x"],1/8]&&relative[s8["amplitude"],1/3]&&relative[s8["power"],1/24],True],
 VerificationTest[relative[small["meanSquare"],10.^-300]&&relative[small["bins"][[2]]["power"],10.^-300]&&relative[small["bins"][[2]]["amplitude"],10.^-150],True],
 VerificationTest[relative[LockIn[{big,1,-big},0,0,.5]["coherent"]["x"],2/3],True],
 VerificationTest[relative[qc["x"],1/4]&&qc["y"]==0,True],
 VerificationTest[relative[LockIn[{1.*^-200},0,0,.5]["coherent"]["amplitude"],2.*^-200],True],
 VerificationTest[sameStored[AliasFrequency[N[1/2+2^-53],1],N[-1/2+2^-53]],True],
 VerificationTest[sameStored[AliasFrequency[N[-1/2+2^-54],1],N[-1/2+2^-54]],True],
 VerificationTest[sameStored[AliasFrequency[N[-1/2-2^-53],1],N[1/2-2^-53]],True],
 (* Tiny stored fractional turns must survive the inherited Fourier phase reduction. *)
 VerificationTest[Module[{t=N[2^-120],z,ref,amplitude=1.*^100},
   sameStored[t,2^-120]&&
   And@@Flatten[Table[
     z=MathKit`Fourier`FourierPoint[{{k,amplitude,0.}},sign t];
     ref=N[SetPrecision[amplitude,Infinity] Sin[2 Pi k sign 2^-120],80];
     relative[z[[2]],ref]&&
     relative[MathKit`Fourier`Lissajous[sign t,k,k][[1]],N[Sin[2 Pi k sign 2^-120],80]],
     {sign,{-1,1}},{k,{-1,1}}]]],True],
 VerificationTest[Module[{k=2^53-1,z},
   z=MathKit`Fourier`FourierPoint[{{k,1.,0.}},.75];
   near[z,{0.,1.}]&&
   And@@Table[near[MathKit`Fourier`FourierPoint[{{1,1.,0.}},sign 1.125],
      MathKit`Fourier`FourierPoint[{{1,1.,0.}},sign .125]],{sign,{-1,1}}]&&
   MathKit`Fourier`FourierPoint[{{1,1,0}},1/4]==={0,1}&&
   MathKit`Fourier`Lissajous[1/4,1,-1]==={1,-1}&&
   MathKit`Fourier`FourierPoint[{{1,1,0}},-2^-120]==={Cos[-2 Pi 2^-120],Sin[-2 Pi 2^-120]}],True],
 VerificationTest[FilterResponse[N[1+2^-52],0],$Failed],
 VerificationTest[WindowWeights[0],$Failed],
 VerificationTest[RealSpectrum[{1,2},8,"hann",1],$Failed],
 VerificationTest[LowPass[{1},0],$Failed],
 VerificationTest[AliasFrequency[2^31,1],$Failed],
 VerificationTest[AliasFrequency[-10.^-100,1],-10.^-100],
 VerificationTest[AliasFrequency[-4,8],4.],
 VerificationTest[LockIn[{1},.2,4,.2],$Failed],
 VerificationTest[FilterResponse[10^-13,0],$Failed]}]];
Print[report];If[report["TestsFailedCount"]>0,Exit[1],Exit[0]];
