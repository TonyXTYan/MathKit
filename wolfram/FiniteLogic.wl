(* Bounded controlled English. No ToExpression, evaluation of input, or external services. *)
ClearAll[AnalyseFiniteStatement, CheckFiniteCertificate];
AnalyseFiniteStatement[source_] := Module[
 {ts,i=1,peek,take,expect,integer,term,formula,cost,render,eval,ast,
  ops={"and","or","implies"},vars={"x","y","z","w"},
  sym=<|"eq"->"=","lt"->"<","le"->"≤","and"->"∧","or"->"∨","implies"->"→"|>,
  en=<|"eq"->"equals","lt"->"is less than","le"->"is at most"|>,fail,tag=Unique[]},
 fail[msg_] := Throw[Failure["ControlledEnglish",<|"Message"->msg|>],tag];
 Catch[
  If[!StringQ[source] || StringLength[source]>2048 ||
     !AllTrue[ToCharacterCode[source], MemberQ[{9,10,13},#] || 32<=#<=126&],fail["bounded ASCII"]];
  ts=StringSplit[StringReplace[source,(punct:RegularExpression["[(){},:]"]):>" "<>punct<>" "]];
  If[Length[ts]>256,fail["token bound"]];
  peek[]:=If[i<=Length[ts],ts[[i]],""];
  take[]:=If[i>Length[ts],fail["unexpected end"],ts[[i++]]];
  expect[t_]:=If[take[]=!=t,fail["unexpected token"]];
  integer[t_]:=If[StringMatchQ[t,RegularExpression["0|-?[1-9][0-9]{0,5}"]],
    If[StringStartsQ[t,"-"],-FromDigits[StringDrop[t,1]],FromDigits[t]],fail["canonical bounded integer"]];
  term[scope_]:=Module[{t=take[]},If[MemberQ[vars,t],
    If[!MemberQ[scope,t],fail["unbound variable"]];{"var",t},{"int",integer[t]}]];
  formula[scope_,depth_]:=Module[{t=peek[],v,d={},n,a,b,op},
   If[depth>12,fail["nesting bound"]];
   Which[
    MemberQ[{"for","there"},t],
     take[];expect[If[t==="for","every","exists"]];v=take[];
     If[!MemberQ[vars,v]||MemberQ[scope,v],fail["fresh variable"]];
     expect["in"];expect["{"];
     If[peek[]=!="}",While[True,n=integer[take[]];
       If[Length[d]>=8||MemberQ[d,n],fail["domain bound or duplicate"]];AppendTo[d,n];
       If[peek[]=!=",",Break[]];take[]]];
     expect["}"];expect[":"];{If[t==="for","all","any"],v,d,formula[Append[scope,v],depth+1]},
    t==="not",take[];expect["("];a=formula[scope,depth+1];expect[")"];{"not",a},
    t==="(",take[];a=formula[scope,depth+1];op=take[];
     If[!MemberQ[ops,op],fail["expected connective"]];
     b=formula[scope,depth+1];expect[")"];{op,a,b},
    True,a=term[scope];
     If[peek[]==="equals",take[];op="eq",
       expect["is"];If[peek[]==="less",take[];expect["than"];op="lt",
        expect["at"];expect["most"];op="le"]];
     {op,a,term[scope]}]];
  cost[a_]:=Switch[First[a],"all"|"any",1+Length[a[[3]]] cost[a[[4]]],"not",1+cost[a[[2]]],
    "and"|"or"|"implies",1+cost[a[[2]]]+cost[a[[3]]],_,1];
  render[a_,mode_]:=Module[{op=First[a],v,d,b,x,y,rt,r,ds,scoped},
   rt[t_]:=If[t[[1]]==="int",If[mode==="lean","("<>ToString[t[[2]]]<>" : Int)",ToString[t[[2]]]],
      If[mode==="lean","v_"<>t[[2]],t[[2]]]];
   Which[MemberQ[{"all","any"},op],
    {v,d,b}=Rest[a];r=render[b,mode];ds="{"<>StringRiffle[ToString/@d,", "]<>"}";
    Switch[mode,"english",If[op==="all","for every ","there exists "]<>v<>" in "<>ds<>": "<>r,
      "lean","((["<>StringRiffle[("("<>ToString[#]<>" : Int)")&/@d,", "]<>"] : List Int)."<>op<>" (fun v_"<>v<>" => "<>r<>"))",
      _,If[op==="all","∀ ","∃ "]<>v<>" ∈ "<>ds<>", ("<>r<>")"],
    op==="not",Switch[mode,"english","not (","lean","(!",_,"¬("]<>render[a[[2]],mode]<>")",
    MemberQ[ops,op],x=render[a[[2]],mode];y=render[a[[3]],mode];
     If[mode==="lean",If[op==="implies","((!"<>x<>") || "<>y<>")","("<>x<>If[op==="and"," && "," || "]<>y<>")"],
     scoped[child_,txt_]:=If[mode==="notation"&&MemberQ[{"all","any"},First[child]],"("<>txt<>")",txt];
     "("<>scoped[a[[2]],x]<>" "<>If[mode==="english",op,sym[op]]<>" "<>scoped[a[[3]],y]<>")"],
    True,r=rt[a[[2]]]<>" "<>If[mode==="english",en[op],sym[op]]<>" "<>rt[a[[3]]];
      If[mode==="lean","(decide ("<>r<>"))",r]]];
  eval[a_,env_]:=Module[{op=First[a],v,d,b,cs,x,y,val},
   Which[MemberQ[{"all","any"},op],
    {v,d,b}=Rest[a];cs=(<|"value"->#,"proof"->eval[b,Append[env,v->#]]|>&/@d);
    <|"truth"->If[op==="all",AllTrue[cs,#["proof"]["truth"]&],AnyTrue[cs,#["proof"]["truth"]&]],"variable"->v,"cases"->cs|>,
    op==="not",x=eval[a[[2]],env];<|"truth"->!x["truth"],"children"->{x}|>,
    MemberQ[ops,op],x=eval[a[[2]],env];y=eval[a[[3]],env];
    <|"truth"->Switch[op,"and",x["truth"]&&y["truth"],"or",x["truth"]||y["truth"],_,!x["truth"]||y["truth"]],"children"->{x,y}|>,
    True,val[t_]:=If[t[[1]]==="int",t[[2]],env[t[[2]]]];
    x=val[a[[2]]];y=val[a[[3]]];
    <|"truth"->Switch[op,"eq",x==y,"lt",x<y,"le",x<=y],"operands"->{x,y}|>]];
  ast=formula[{},0];If[i=!=Length[ts]+1,fail["trailing text"]];
  If[cost[ast]>8192,fail["node bound"]];
  <|"ast"->ast,"english"->render[ast,"english"],"notation"->render[ast,"notation"],"lean"->render[ast,"lean"],
    "certificate"->eval[ast,<||>],"evidence"->"exact finite model only"|>,tag]
];
CheckFiniteCertificate[source_,certificate_] := Module[{a=AnalyseFiniteStatement[source]},
 If[FailureQ[a],a,SameQ[a["certificate"],certificate]]];
