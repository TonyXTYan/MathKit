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

(* Strict relative checks for previously hidden components/results; stored-machine inputs. *)
Do[{a,b,y,t,w}=v;close[FirstOrderResponse[a,b,y,t],w,Abs[w]],{v,{
 {20.,4.,-1./16,10.,-1.471157917731375*^16},{20.,4.,-1./16+2.^-57,10.,5.014026532944131*^69},
 {20.,4.,-1./16-2.^-56,10.,-1.002805306588826*^70},{50.,50.,-10.+2.^-49,10.,2.493280635911854*^202},
 {1.,1.+2.^-52,-1.,1.,3.0178990733754025*^-16}}}];
close[VolterraExponentialResponse[0.,-1./3,-1./3,3.],2.042141129373855*^-17,2.042141129373855*^-17];
close[VolterraExponentialResponse[2.^-52,-1./3,-1./3,3.],-1.0210705646869279*^-16,1.0210705646869279*^-16];
Do[{n,w}=v;g=VolterraExponentialGrid[20.,20.,-20.,10.,n];close[Last[g["values"]],w,Abs[w]];
 If[g["contractive"]=!=(n!=128),errors++],{v,{{128,7.491690182865752*^54},{512,5.246002563402891*^-24},{4096,.006423346627642164}}}];
g=VolterraExponentialGrid[0.,0.,-1./3,3.,1];close[g["homogeneousMultiplier"],2.^-54,2.^-54];close[Last[g["values"]],2.^-54,2.^-54];
g=VolterraExponentialGrid[0.,0.,-.3,10.,3];close[g["homogeneousMultiplier"],3.700743415417188*^-17,3.700743415417188*^-17];
close[Last[g["values"]],5.068353820619274*^-50,5.068353820619274*^-50];
g=VolterraExponentialGrid[-1.,-1.,-2.,3.,4];If[!TrueQ[g["contractive"]&&g["homogeneousMultiplier"]<0],errors++];close[Last[g["values"]],.003111691772991496,.003111691772991496];
Do[{k,a,v,s,w,im}=row;close[LaplaceOscillation[k,a,v,s,w][[2]],im,Abs[im]],{row,{
 {"cos",0.,1.,2.,10.^-16,-1.2*^-17},{"sin",0.,1.,1.,10.^-100,-5.*^-101},
 {"cos",0.,1.,1.,10.^-100,-2.5*^-301},{"cos",10.^-100,1.,1.,10.^-100,5.*^-201},
 {"sin",0.,10.^-12,10.^-12,N[2^-1074,MachinePrecision],-2.4703282292062327*^-300},{"cos",0.,1.,10.^-12,1.,-.25}}}];
adj=20.+2.^-48;close[LaplaceExponentialPolynomial[20.,0,adj,1.][[1]],2.^-48,2.^-48];
If[LaplaceExponentialPolynomial[20.,0,adj,0.]=!=$Failed||CausalGreen[1.,10.,-10.^-100]=!=$Failed,errors++];
If[errors>0,Print[errors," failed"];Exit[1],Print["Laplace response fixtures passed"];Exit[0]];
