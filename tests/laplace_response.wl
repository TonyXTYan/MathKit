Get[FileNameJoin[{DirectoryName[$InputFileName],"..","wolfram","LaplaceResponse.wl"}]];
parseInt[s_]:=If[StringStartsQ[s,"-"],-FromDigits[StringDrop[s,1]],FromDigits[StringDelete[s,StartOfString~~"+"]]];
number[s_]:=Module[{parts,e=0,x,sg=1,p,frac=0},
 If[!StringMatchQ[s,RegularExpression["[+-]?[0-9]+(\\.[0-9]+)?([eE][+-]?[0-9]+)?"]],Return[$Failed]];
 parts=StringSplit[ToLowerCase[s],"e"];x=First[parts];
 If[Length[parts]==2,e=parseInt[parts[[2]]]];
 If[StringStartsQ[x,"-"],sg=-1;x=StringDrop[x,1],If[StringStartsQ[x,"+"],x=StringDrop[x,1]]];
 p=StringSplit[x,"."];If[Length[p]==2,frac=StringLength[p[[2]]]];
 N[sg FromDigits[StringJoin[p]] 10^(e-frac)]];
vals[s_]:=number/@StringSplit[s,","];
errors=0;
close[x_,y_,scale_]:=If[!NumberQ[x]||!TrueQ[Abs[x-y]<=5 10^-12 scale+4 10^-324],errors++];
Do[
 {k,a,w}=StringSplit[line,"\t"];v=vals[a];
 Which[
  MemberQ[{"poly","cos","sin"},k],
   got=If[k==="poly",LaplaceExponentialPolynomial[v[[1]],Round[v[[2]]],v[[3]],v[[4]]],LaplaceOscillation[k,Sequence@@v]];
   y=vals[w];scale=Max[Abs[y]];If[got===$Failed,errors++,Do[close[got[[i]],y[[i]],scale],{i,2}]],
  k==="grid",
   {head,contractive,ts,ys,zs}=StringSplit[w,";"];{h,q}=vals[head];
   g=VolterraExponentialGrid[v[[1]],v[[2]],v[[3]],v[[4]],Round[v[[5]]]];
   If[g===$Failed,errors++,
    close[g["step"],h,Abs[h]];close[g["homogeneousMultiplier"],q,Max[1,Abs[q]]];
    If[g["contractive"]=!=(contractive==="1"),errors++];
    Do[y=vals[pair[[2]]];arr=g[pair[[1]]];If[Length[arr]!=Length[y],errors++,Do[close[arr[[i]],y[[i]],Max[1,Abs[y[[i]]]]],{i,Length[y]}]],
     {pair,{{"times",ts},{"values",ys},{"auxiliary",zs}}}]],
  True,
   got=Switch[k,"green",CausalGreen@@v,"conv",ExponentialConvolution@@v,
    "ode",FirstOrderResponse@@v,"volterra",VolterraExponentialResponse@@v,_,$Failed];
   {y,scale}=vals[w];close[got,y,scale]],
 {line,StringSplit[Import[FileNameJoin[{DirectoryName[$InputFileName],"laplace-response.tsv"}],"Text"],"\n"]}];
If[LaplaceExponentialPolynomial[0,0,0,1]=!=$Failed||LaplaceExponentialPolynomial[0,0,10^-13,0]=!=$Failed||
 VolterraExponentialGrid[0,0,1,0,4]=!=$Failed||CausalGreen[1,10,-10]=!=$Failed,errors++];
If[LaplaceTransformInfo["poly",2,3]["poles"] =!= {<|"point"->{2,0},"order"->4|>}||
 LaplaceTransformInfo["sin",2,0]["roc"]=!="all-complex",errors++];
If[errors>0,Print[errors," failed"];Exit[1],Print["Laplace response fixtures passed"];Exit[0]];
