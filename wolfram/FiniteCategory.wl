BeginPackage["MathKit`FiniteCategory`"];
CheckFiniteCategory::usage="Check all laws of a bounded complete finite category table.";
CheckFiniteFunctor::usage="Check a finite functor on validated category tables.";
CheckFiniteNaturality::usage="Check natural transformation and componentwise invertibility.";
CheckParallelPaths::usage="Check equality of chronological paths from a common object.";
CheckFiniteProductCone::usage="Check all finite product cone universal mediators.";
Begin["`Private`"];
require[q_]:=If[!TrueQ[q],Throw[$Failed,categoryFailure]];
countint[x_,lo_,hi_]:=(require[IntegerQ[x]&&lo<=x<=hi];x);
arr[x_,lo_,hi_]:=(require[ListQ[x]&&lo<=Length[x]<=hi];x);
field[x_,k_]:=(require[AssociationQ[x]&&KeyExistsQ[x,k]];x[k]);
success[]:=<|"valid"->True,"witness"->Null|>;
fail[k_,inds___]:=<|"valid"->False,"witness"-><|"kind"->k,"indices"->{inds}|>|>;
invalid[k_,inds___]:=Throw[fail[k,inds],lawFailure];
prefix[r_,name_]:=If[r["valid"],r,fail[name<>"."<>r["witness"]["kind"],Sequence@@r["witness"]["indices"]]];
category[c_]:=Module[{n,m,arrows,ids,composition,optional},
 n=countint[field[c,"objectCount"],0,8];arrows=Map[Function[a,countint[#,0,n-1]&/@arr[a,2,2]],arr[field[c,"arrows"],0,32]];m=Length[arrows];
 optional[x_]:=If[x===Null,Null,countint[x,0,m-1]];
 ids=optional/@arr[field[c,"identities"],n,n];composition=(optional/@arr[#,m,m]&/@arr[field[c,"composition"],m,m]);
 <|"n"->n,"m"->m,"arrows"->arrows,"identities"->ids,"composition"->composition|>];
src[c_,f_]:=c["arrows"][[f+1,1]];
tgt[c_,f_]:=c["arrows"][[f+1,2]];
comp[c_,g_,f_]:=c["composition"][[g+1,f+1]];
composable[c_,g_,f_]:=tgt[c,f]===src[c,g];
id[c_,o_]:=c["identities"][[o+1]];
validCategory[c_]:=Catch[Module[{n=c["n"],m=c["m"],f,g,h,o,can,k,left,right},
 Do[f=id[c,o];If[f===Null,invalid["identityMissing",o]];If[src[c,f]=!=o||tgt[c,f]=!=o,invalid["identityEndpoint",o,f]],{o,0,n-1}];
 Do[k=comp[c,g,f];can=composable[c,g,f];If[can&&k===Null,invalid["compositionMissing",g,f]];If[!can&&k=!=Null,invalid["compositionUnexpected",g,f,k]];If[can&&(src[c,k]=!=src[c,f]||tgt[c,k]=!=tgt[c,g]),invalid["compositionEndpoint",g,f,k]],{g,0,m-1},{f,0,m-1}];
 Do[left=comp[c,id[c,tgt[c,f]],f];right=comp[c,f,id[c,src[c,f]]];If[left=!=f,invalid["leftIdentity",f,left]];If[right=!=f,invalid["rightIdentity",f,right]],{f,0,m-1}];
 Do[If[composable[c,h,g]&&composable[c,g,f],left=comp[c,h,comp[c,g,f]];right=comp[c,comp[c,h,g],f];If[left=!=right,invalid["associativity",h,g,f,left,right]]],{h,0,m-1},{g,0,m-1},{f,0,m-1}];success[]],lawFailure];
CheckFiniteCategory[c_]:=Catch[validCategory[category[c]],categoryFailure];
maps[c_,d_,ff_]:=<|"objects"->(countint[#,0,d["n"]-1]&/@arr[field[ff,"objects"],c["n"],c["n"]]),"arrows"->(countint[#,0,d["m"]-1]&/@arr[field[ff,"arrows"],c["m"],c["m"]])|>;
validFunctor[c_,d_,ff_]:=Catch[Module[{o=ff["objects"],a=ff["arrows"],f,g,x,actual,expected},
 Do[If[src[d,a[[f+1]]]=!=o[[src[c,f]+1]]||tgt[d,a[[f+1]]]=!=o[[tgt[c,f]+1]],invalid["functorEndpoint",f,a[[f+1]]]],{f,0,c["m"]-1}];
 Do[actual=a[[id[c,x]+1]];expected=id[d,o[[x+1]]];If[actual=!=expected,invalid["functorIdentity",x,actual,expected]],{x,0,c["n"]-1}];
 Do[If[composable[c,g,f],actual=a[[comp[c,g,f]+1]];expected=comp[d,a[[g+1]],a[[f+1]]];If[actual=!=expected,invalid["functorComposition",g,f,actual,expected]]],{g,0,c["m"]-1},{f,0,c["m"]-1}];success[]],lawFailure];
pair[c0_,d0_]:=Module[{c=category[c0],d=category[d0],s,t},s=validCategory[c];If[!s["valid"],Return[{c,d,prefix[s,"source"]}]];t=validCategory[d];If[!t["valid"],Return[{c,d,prefix[t,"target"]}]];{c,d,success[]}];
CheckFiniteFunctor[c0_,d0_,f0_]:=Catch[Module[{c,d,r},{c,d,r}=pair[c0,d0];If[!r["valid"],r,validFunctor[c,d,maps[c,d,f0]]]],categoryFailure];
CheckFiniteNaturality[c0_,d0_,f0_,g0_,components_]:=Catch[Catch[Module[{c,d,r,ff,gg,fr,gr,alpha,o,i,a,left,right,inverses,iso},
 {c,d,r}=pair[c0,d0];If[!r["valid"],Return[r]];ff=maps[c,d,f0];gg=maps[c,d,g0];fr=validFunctor[c,d,ff];gr=validFunctor[c,d,gg];
 If[!fr["valid"],Return[prefix[fr,"leftFunctor"]]];If[!gr["valid"],Return[prefix[gr,"rightFunctor"]]];
 alpha=(countint[#,0,d["m"]-1]&/@arr[components,c["n"],c["n"]]);
 Do[a=alpha[[o+1]];If[src[d,a]=!=ff["objects"][[o+1]]||tgt[d,a]=!=gg["objects"][[o+1]],invalid["componentEndpoint",o,a]],{o,0,c["n"]-1}];
 Do[left=comp[d,gg["arrows"][[i+1]],alpha[[src[c,i]+1]]];right=comp[d,alpha[[tgt[c,i]+1]],ff["arrows"][[i+1]]];If[left=!=right,invalid["naturality",i,left,right]],{i,0,c["m"]-1}];
 inverses=Table[SelectFirst[Range[0,d["m"]-1],Function[b,src[d,b]===tgt[d,a]&&tgt[d,b]===src[d,a]&&comp[d,b,a]===id[d,src[d,a]]&&comp[d,a,b]===id[d,tgt[d,a]]],Null],{a,alpha}];iso=FreeQ[inverses,Null];
 Join[success[],<|"isNaturalIsomorphism"->iso,"componentInverses"->If[iso,inverses,Null]|>]],lawFailure],categoryFailure];
CheckParallelPaths[c0_,start0_,left0_,right0_]:=Catch[Catch[Module[{c=category[c0],r,start,paths,composites={},at,h,f,i,k,left,right},
 r=validCategory[c];If[!r["valid"],Return[prefix[r,"category"]]];start=countint[start0,0,c["n"]-1];paths=Map[Function[p,countint[#,0,c["m"]-1]&/@arr[p,0,64]],{left0,right0}];
 Do[at=start;h=id[c,start];Do[f=paths[[i,k]];If[src[c,f]=!=at,invalid["pathNotComposable",i-1,k-1,f,at]];h=comp[c,f,h];at=tgt[c,f],{k,Length[paths[[i]]]}];AppendTo[composites,h],{i,2}];
 {left,right}=composites;If[tgt[c,left]=!=tgt[c,right],invalid["pathsNotParallel",left,right,tgt[c,left],tgt[c,right]]];If[left=!=right,invalid["pathsNotEqual",left,right]];Join[success[],<|"composite"->left|>]],lawFailure],categoryFailure];
CheckFiniteProductCone[c0_,a0_,b0_,p0_,pa0_,pb0_]:=Catch[Catch[Module[{c=category[c0],r,a,b,p,pa,pb,f,g,x,can,mediators={}},
 r=validCategory[c];If[!r["valid"],Return[prefix[r,"category"]]];{a,b,p}=countint[#,0,c["n"]-1]&/@{a0,b0,p0};{pa,pb}=countint[#,0,c["m"]-1]&/@{pa0,pb0};
 If[src[c,pa]=!=p||tgt[c,pa]=!=a,invalid["projectionEndpoint",0,pa]];If[src[c,pb]=!=p||tgt[c,pb]=!=b,invalid["projectionEndpoint",1,pb]];
 Do[If[tgt[c,f]===a&&tgt[c,g]===b&&src[c,f]===src[c,g],x=src[c,f];can=Select[Range[0,c["m"]-1],Function[h,src[c,h]===x&&tgt[c,h]===p&&comp[c,pa,h]===f&&comp[c,pb,h]===g]];If[Length[can]=!=1,invalid["productUniqueMediator",x,f,g,Length[can],Sequence@@can]];AppendTo[mediators,{x,f,g,First[can]}]],{f,0,c["m"]-1},{g,0,c["m"]-1}];Join[success[],<|"mediators"->mediators|>]],lawFailure],categoryFailure];
End[];
EndPackage[];
