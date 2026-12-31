(* Exact bounded strict convex quadratic KKT optimization. *)
Get[FileNameJoin[{DirectoryName[$InputFileName],"ExactLinear.wl"}]];
BeginPackage["MathKit`ExactQP`"];
BoxQuadraticProgram::usage="BoxQuadraticProgram[Q,b,lo,hi] solves exact bounded box QP.";
SimplexQuadraticProgram::usage="SimplexQuadraticProgram[Q,b,mass] solves exact bounded simplex QP.";
BoxQuadraticCertificate::usage="BoxQuadraticCertificate[Q,b,lo,hi,x] checks exact rational-string candidate.";
SimplexQuadraticCertificate::usage="SimplexQuadraticCertificate[Q,b,mass,x,lambda] checks exact rational-string candidate.";
Begin["`Private`"];
fail[]:=Throw[$Failed,qpTag];
valid[x_,a_,b_]:=IntegerQ[x]&&a<=x<=b;
vec[v_,n_,a_,b_]:=If[ListQ[v]&&Length[v]==n&&AllTrue[v,valid[#,a,b]&],v,fail[]];
str[z_]:=ToString[z,InputForm];
parseq[s_]:=Module[{parts,a,b,z},If[!StringQ[s]||StringLength[s]>36||!StringMatchQ[s,RegularExpression["-?(0|[1-9][0-9]*)(/[1-9][0-9]*)?"]],fail[]];
 parts=StringSplit[s,"/"];a=If[StringStartsQ[parts[[1]],"-"],-FromDigits[StringDrop[parts[[1]],1]],FromDigits[parts[[1]]]];b=If[Length[parts]==1,1,FromDigits[parts[[2]]]];
 If[Abs[a]>10^13||b>10^9,fail[]];z=a/b;If[str[z]!=s,fail[]];z];
capacity[x_]:=If[Apply[LCM,Denominator/@x]>10^9,fail[]];
candidate[x_,n_]:=Module[{v},If[!ListQ[x]||Length[x]!=n,fail[]];v=parseq/@x;If[!AllTrue[v,Abs[#]<=64&],fail[]];capacity[v];v];
problem[q_,b_]:=Module[{n,a,bb,margin,i,j},
 If[!ListQ[q]||!valid[Length[q],1,5],fail[]];n=Length[q];a=vec[#,n,-16,16]&/@q;bb=vec[b,n,-64,64];If[a!=Transpose[a],fail[]];
 margin=Min[Table[a[[i,i]]-Sum[If[i==j,0,Abs[a[[i,j]]]],{j,n}],{i,n}]];If[margin<=0,fail[]];{n,a,bb,margin}];
bounds[p_,l_,h_]:=Module[{n=p[[1]],lo,hi,bad},lo=vec[l,n,-8,8];hi=vec[h,n,-8,8];bad=SelectFirst[Range[n],lo[[#]]>hi[[#]]&,Missing[]];{lo,hi,bad}];
unique[a_,b_]:=Module[{r=MathKit`ExactLinear`ExactLinearSystem[a,b]},
 If[r===$Failed||r["rank"]!=Length[a]||r["particular"]===Null||r["kernel"]=!={},fail[]];parseq/@r["particular"]];
gradient[p_,x_]:=p[[2]].x+p[[3]];
energies[p_,x_,g_]:=Module[{lin=p[[3]].x,quad=x.(g-p[[3]])/2},<|"objective"->str[quad+lin],"quadraticEnergy"->str[quad],"linearEnergy"->str[lin]|>];
boxcheck[p_,lo_,hi_,x_]:=Module[{n=p[[1]],g,atL,atU,low,up,feasible,stationary,state,i},
 g=gradient[p,x];atL=MapThread[Equal,{x,lo}];atU=MapThread[Equal,{x,hi}];
 feasible=And@@Table[lo[[i]]<=x[[i]]<=hi[[i]],{i,n}];
 low=Table[If[atL[[i]]&&g[[i]]>0,g[[i]],0],{i,n}];up=Table[If[atU[[i]]&&g[[i]]<0,-g[[i]],0],{i,n}];
 stationary=AllTrue[g-low+up,#==0&]&&AllTrue[low (x-lo),#==0&]&&AllTrue[up (hi-x),#==0&];
 state=Table[Which[atL[[i]]&&atU[[i]],"fixed",atL[[i]],"lower",atU[[i]],"upper",True,"free"],{i,n}];
 Join[<|"certificateValid"->(feasible&&stationary),"feasible"->feasible,"stationary"->stationary,"convexityMargin"->p[[4]],"x"->(str/@x),"gradient"->(str/@g),"lowerMultipliers"->(str/@low),"upperMultipliers"->(str/@up),"activeState"->state|>,energies[p,x,g]]];
simplexcheck[p_,mass_,x_,lambda_:Automatic]:=Module[{g,lam=lambda,mu,feasible,stationary,state,k},
 g=gradient[p,x];feasible=mass>=0&&AllTrue[x,#>=0&]&&Total[x]==mass;
 If[lam===Automatic,k=SelectFirst[Range[Length[x]],x[[#]]>0&,Missing[]];lam=If[MissingQ[k],-Min[g],-g[[k]]]];
 mu=g+lam;stationary=AllTrue[mu,#>=0&]&&AllTrue[mu x,#==0&];
 state=Map[Which[#==0,"zero",#>0,"positive",True,"negative"]&,x];
 Join[<|"certificateValid"->(feasible&&stationary),"feasible"->feasible,"stationary"->stationary,"convexityMargin"->p[[4]],"x"->(str/@x),"gradient"->(str/@g),"lambda"->str[lam],"nonnegativeMultipliers"->(str/@mu),"activeState"->state|>,energies[p,x,g]]];
BoxQuadraticCertificate[q_,b_,l_,h_,x_]:=Catch[Module[{p=problem[q,b],lo,hi,bad},{lo,hi,bad}=bounds[p,l,h];boxcheck[p,lo,hi,candidate[x,p[[1]]]]],qpTag];
SimplexQuadraticCertificate[q_,b_,mass_,x_,lambda_:Automatic]:=Catch[Module[{p=problem[q,b],v,lam=Automatic},
 If[!valid[mass,-16,16],fail[]];v=candidate[x,p[[1]]];If[lambda=!=Automatic,lam=parseq[lambda];If[Abs[lam]>10000,fail[]];capacity[Append[v,lam]]];simplexcheck[p,mass,v,lam]],qpTag];
BoxQuadraticProgram[q_,b_,l_,h_]:=Catch[Module[{p=problem[q,b],n,a,bb,margin,lo,hi,bad,movable,solves=0,word,state,fixed,free,digit,x,rhs,v,c,code,i,j,k},
 {n,a,bb,margin}=p;{lo,hi,bad}=bounds[p,l,h];
 If[!MissingQ[bad],Return[<|"status"->"infeasible","reason"->"lower exceeds upper","index"->bad-1,"convexityMargin"->margin,"certificateValid"->True|>]];
 movable=Select[Range[n],lo[[#]]<hi[[#]]&];
 Do[word=code;state=ConstantArray["fixed",n];fixed=lo;free={};
  Do[digit=Mod[word,3];word=Quotient[word,3];state[[i]]={"free","lower","upper"}[[digit+1]];
   If[digit==0,AppendTo[free,i],If[digit==2,fixed[[i]]=hi[[i]]]],{i,movable}];
  x=fixed;
  If[free=!={},rhs=Table[-bb[[i]]-Sum[If[state[[j]]=="free",0,a[[i,j]]fixed[[j]]],{j,n}],{i,free}];
   v=unique[a[[free,free]],rhs];solves++;Do[x[[free[[k]]]]=v[[k]],{k,Length[free]}]];
  c=boxcheck[p,lo,hi,x];If[TrueQ[c["certificateValid"]],Throw[Join[<|"status"->"optimal","patternsChecked"->code+1,"systemsSolved"->solves,"searchPattern"->state|>,c],qpTag]],{code,0,3^Length[movable]-1}];
 fail[]],qpTag];
SimplexQuadraticProgram[q_,b_,mass_]:=Catch[Module[{p=problem[q,b],n,a,bb,margin,c,mask,free,m,rhs,v,x,k,sys},
 {n,a,bb,margin}=p;If[!valid[mass,-16,16],fail[]];
 If[mass<0,Return[<|"status"->"infeasible","reason"->"negative simplex mass","convexityMargin"->margin,"certificateValid"->True|>]];
 If[mass==0,c=simplexcheck[p,mass,ConstantArray[0,n]];If[!TrueQ[c["certificateValid"]],fail[]];
  Return[Join[<|"status"->"optimal","patternsChecked"->1,"systemsSolved"->0,"searchSupport"->{}|>,c]]];
 Do[free=Select[Range[n],Mod[Quotient[mask,2^(#-1)],2]==1&];m=Length[free];
  sys=Append[Append[#,1]&/@a[[free,free]],Append[ConstantArray[1,m],0]];rhs=Append[-bb[[free]],mass];v=unique[sys,rhs];
  x=ConstantArray[0,n];Do[x[[free[[k]]]]=v[[k]],{k,m}];c=simplexcheck[p,mass,x,Last[v]];
  If[TrueQ[c["certificateValid"]],Throw[Join[<|"status"->"optimal","patternsChecked"->mask,"systemsSolved"->mask,"searchSupport"->(free-1)|>,c],qpTag]],{mask,1,2^n-1}];fail[]],qpTag];
End[];EndPackage[];
