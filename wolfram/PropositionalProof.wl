BeginPackage["MathKit`PropositionalProof`"];
CheckPropositionalProof::usage="Check fixed constructive proof AST; emit closed Lean theorem only on acceptance.";
PropositionalCounterexample::usage="Separate exact Boolean valuation counterexample checker.";
Begin["`Private`"];
require[q_]:=If[!TrueQ[q],Throw[$Failed,syntaxFailure]];
arr[x_,lo_,hi_]:=(require[ListQ[x]&&lo<=Length[x]<=hi];x);
countint[x_,lo_,hi_]:=(require[IntegerQ[x]&&lo<=x<=hi];x);
formula[raw_,depth_:0]:=Module[{a,tag},formulas++;require[depth<=32&&formulas<=512];a=arr[raw,1,3];tag=First[a];
 Which[tag==="false"&&Length[a]==1,{tag},tag==="atom"&&Length[a]==2,{tag,countint[a[[2]],0,7]},MemberQ[{"and","or","imp"},tag]&&Length[a]==3,{tag,formula[a[[2]],depth+1],formula[a[[3]],depth+1]},True,Throw[$Failed,syntaxFailure]]];
proof[raw_,depth_:0]:=Module[{a,tag,p,f},proofs++;require[depth<=32&&proofs<=128];a=arr[raw,2,4];tag=First[a];p[i_]:=proof[a[[i+1]],depth+1];f[i_]:=formula[a[[i+1]]];
 Which[tag==="assume"&&Length[a]==2,{tag,countint[a[[2]],0,47]},MemberQ[{"impI","orR","falseE"},tag]&&Length[a]==3,{tag,f[1],p[2]},MemberQ[{"impE","andI"},tag]&&Length[a]==3,{tag,p[1],p[2]},MemberQ[{"andL","andR"},tag]&&Length[a]==2,{tag,p[1]},tag==="orL"&&Length[a]==3,{tag,p[1],f[2]},tag==="orE"&&Length[a]==4,{tag,p[1],p[2],p[3]},True,Throw[$Failed,syntaxFailure]]];
formulaSize[f_,depth_:0]:=Module[{n},require[depth<=32];n=If[Length[f]==3,1+formulaSize[f[[2]],depth+1]+formulaSize[f[[3]],depth+1],1];require[n<=256];n];
render[f_]:=Switch[First[f],"false","False","atom","P"<>ToString[f[[2]]],_,"("<>render[f[[2]]]<>" "<>Switch[First[f],"and","∧","or","∨","imp","→"]<>" "<>render[f[[3]]]<>")"];
english[f_]:=Switch[First[f],"false","False","atom","P"<>ToString[f[[2]]],"imp","(if "<>english[f[[2]]]<>" then "<>english[f[[3]]]<>")",_,"("<>english[f[[2]]]<>" "<>First[f]<>" "<>english[f[[3]]]<>")"];
reject[k_,path_,expected_:Null,actual_:Null]:=Throw[<|"kind"->k,"path"->path,"expected"->expected,"actual"->actual|>,proofRuleFailure];
typed[t_,f_]:="("<>t<>" : "<>render[f]<>")";
infer[p_,ctx_,names_,path_]:=Module[{tag=First[p],f,t,child,branch,binder,a,b,h,l,r,at,bt,lt,rt,d,dt},
 child[i_]:=infer[p[[i+1]],ctx,names,Append[path,i]];
 branch[i_,hyp_]:=infer[p[[i+1]],Prepend[ctx,hyp],Prepend[names,"h"<>ToString[Length[ctx]]],Append[path,i]];
 binder[hyp_]:="(h"<>ToString[Length[ctx]]<>" : "<>render[hyp]<>")";
 Switch[tag,
 "assume",If[p[[2]]>=Length[ctx],reject["assumptionOutOfScope",path]];f=ctx[[p[[2]]+1]];t=names[[p[[2]]+1]],
 "impI",h=p[[2]];{b,bt}=branch[2,h];f={"imp",h,b};t="(fun "<>binder[h]<>" => "<>bt<>")",
 "impE",{a,at}=child[1];{b,bt}=child[2];If[First[a]=!="imp",reject["expectedImplication",path,Null,a]];If[a[[2]]=!=b,reject["argumentMismatch",path,a[[2]],b]];f=a[[3]];t="("<>at<>" "<>bt<>")",
 "andI",{l,lt}=child[1];{r,rt}=child[2];f={"and",l,r};t="(And.intro "<>lt<>" "<>rt<>")",
 "andL"|"andR",{a,at}=child[1];If[First[a]=!="and",reject["expectedConjunction",path,Null,a]];f=a[[If[tag==="andL",2,3]]];t="(And."<>If[tag==="andL","left","right"]<>" "<>at<>")",
 "orL"|"orR",{a,at}=child[If[tag==="orL",1,2]];f=If[tag==="orL",{"or",a,p[[3]]},{"or",p[[2]],a}];t="(Or."<>If[tag==="orL","inl","inr"]<>" "<>at<>")",
 "orE",{d,dt}=child[1];If[First[d]=!="or",reject["expectedDisjunction",path,Null,d]];{l,lt}=branch[2,d[[2]]];{r,rt}=branch[3,d[[3]]];If[l=!=r,reject["branchMismatch",path,l,r]];f=l;t="(Or.elim "<>dt<>" (fun "<>binder[d[[2]]]<>" => "<>lt<>") (fun "<>binder[d[[3]]]<>" => "<>rt<>"))",
 _,{a,at}=child[2];If[First[a]=!="false",reject["expectedFalse",path,{"false"},a]];f=p[[2]];t="(False.elim "<>at<>")"
 ];
 formulaSize[f];t=typed[t,f];require[StringLength[t]<=65536];AppendTo[steps,<|"path"->path,"rule"->tag,"contextDepth"->Length[ctx],"formula"->f,"notation"->render[f]|>];{f,t}];
inputs[hyp_,goal_]:=Module[{ctx,target},ctx=formula/@arr[hyp,0,16];target=formula[goal];Scan[formulaSize,ctx];formulaSize[target];{ctx,target}];
CheckPropositionalProof[hyp_,goal_,derivation_]:=Catch[Block[{formulas=0,proofs=0,steps={}},Module[{ctx,target,p,names,r,vars,hyps,lean,term,f},
 {ctx,target}=inputs[hyp,goal];p=proof[derivation];names=Table["h"<>ToString[i],{i,0,Length[ctx]-1}];
 r=Catch[Module[{}, {f,term}=infer[p,ctx,names,{}];If[f=!=target,reject["goalMismatch",{},target,f]];{f,term}],proofRuleFailure];
 If[AssociationQ[r],Return[<|"valid"->False,"witness"->r,"steps"->{},"lean"->Null,"notation"->render[target],"english"->english[target]|>]];
 vars="(P0 P1 P2 P3 P4 P5 P6 P7 : Prop)";hyps=StringRiffle[MapThread["("<>#1<>" : "<>render[#2]<>")"&,{names,ctx}]," "];
 lean="theorem checkedProof "<>vars<>If[hyps==="",""," "<>hyps]<>" : "<>render[target]<>" := "<>r[[2]];require[StringLength[lean]<=65536];
 <|"valid"->True,"witness"->Null,"steps"->steps,"lean"->lean,"notation"->render[target],"english"->english[target]|>]],syntaxFailure];
evaluate[f_,bits_]:=Switch[First[f],"false",False,"atom",bits[[f[[2]]+1]],"and",evaluate[f[[2]],bits]&&evaluate[f[[3]],bits],"or",evaluate[f[[2]],bits]||evaluate[f[[3]],bits],_,!evaluate[f[[2]],bits]||evaluate[f[[3]],bits]];
PropositionalCounterexample[hyp_,goal_]:=Catch[Block[{formulas=0,proofs=0},Catch[Module[{ctx,target,bits},{ctx,target}=inputs[hyp,goal];
 Do[bits=Table[BitGet[mask,i]==1,{i,0,7}];If[AllTrue[ctx,evaluate[#,bits]&]&&!evaluate[target,bits],Throw[<|"classicallyValid"->False,"counterexample"->bits,"testedAssignments"->mask+1|>,counterexampleFound]],{mask,0,255}];<|"classicallyValid"->True,"counterexample"->Null,"testedAssignments"->256|>],counterexampleFound]],syntaxFailure];
End[];
EndPackage[];
