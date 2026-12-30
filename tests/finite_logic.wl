Get[FileNameJoin[{DirectoryName[$InputFileName],"..","wolfram","FiniteLogic.wl"}]];
fixtures = StringSplit[Import[FileNameJoin[{DirectoryName[$InputFileName],"logic-fixtures.tsv"}],"Text"],"\n"];
errors=0;
Do[
 fields=StringSplit[line,"\t"];
 a=AnalyseFiniteStatement[fields[[2]]];
 If[fields[[1]]==="invalid",If[!FailureQ[a],errors++],
  If[FailureQ[a]||a["certificate"]["truth"]=!=(fields[[1]]==="true")||
    a["notation"]=!=fields[[3]]||a["lean"]=!=fields[[4]]||
    AnalyseFiniteStatement[a["english"]]["ast"]=!=a["ast"]||
    !TrueQ[CheckFiniteCertificate[fields[[2]],a["certificate"]]],errors++]
 ],{line,fixtures}];
s="there exists x in {1,2}: x equals 2";
a=AnalyseFiniteStatement[s];
If[CheckFiniteCertificate[s,Join[a["certificate"],<|"truth"->False|>]]=!=False,errors++];
signature[c_] := Module[{t=If[TrueQ[c["truth"]],"1","0"]},
 Which[KeyExistsQ[c,"operands"],"A"<>t<>":"<>StringRiffle[ToString/@c["operands"],","],
  KeyExistsQ[c,"cases"],"Q"<>t<>":"<>c["variable"]<>"["<>
   StringRiffle[(ToString[#["value"]]<>":"<>signature[#["proof"]])&/@c["cases"],","]<>"]",
  True,"C"<>t<>"["<>StringRiffle[signature/@c["children"],","]<>"]"]];
Do[
 fields=StringSplit[line,"\t"];
 a=AnalyseFiniteStatement[fields[[2]]];
 If[FailureQ[a]||a["certificate"]["truth"]=!=(fields[[1]]==="true")||
  signature[a["certificate"]]=!=fields[[3]],errors++],
 {line,StringSplit[Import[FileNameJoin[{DirectoryName[$InputFileName],"logic-oracle.tsv"}],"Text"],"\n"]}];
If[errors>0,Print[errors," failed"];Exit[1],Print["finite logic fixtures passed"];Exit[0]];
