(* Bounded native-callable safeguarded numerical methods. No string evaluation. *)
BeginPackage["MathKit`Safeguarded`"];
RootBracket::usage="RootBracket[f,lo,hi,method,derivative,xTolerance,relativeTolerance,maxIterations] returns evaluated sign bracket and status.";
BarycentricInterpolate::usage="BarycentricInterpolate[x,y,t] returns bounded interpolated value and conditioning.";
PiecewiseLinear::usage="PiecewiseLinear[x,y,t] returns piecewise interpolated value.";
AdaptiveSimpson::usage="AdaptiveSimpson[f,lo,hi,tolerance,maxEvaluations,maxDepth,minDepth] returns practical adaptive estimate/status.";
Begin["`Private`"];
stored[x_] := If[InexactNumberQ[x],SetPrecision[x,Infinity],x];
mx=10.^100;normal=2.^-1022;
req[q_] := If[!TrueQ[q],Throw[$Failed,invalid]];
valid[x_] := NumberQ[x]&&TrueQ[Im[x]==0]&&TrueQ[-stored[mx]<=stored[x]<=stored[mx]]&&Module[{v=N[x,MachinePrecision]},NumberQ[v]&&TrueQ[stored[x]==0||stored[v]!=0]];
bounded[x_,l_:-mx,h_:mx] := Module[{v},req[NumberQ[x]&&TrueQ[Im[x]==0]&&TrueQ[stored[l]<=stored[x]<=stored[h]]];v=N[x,MachinePrecision];req[NumberQ[v]&&TrueQ[stored[l]<=stored[v]<=stored[h]]&&TrueQ[stored[x]==0||stored[v]!=0]];If[stored[v]==0,0.,v]];
count[x_,l_,h_] := (req[IntegerQ[x]&&l<=x<=h];x);
callable[f_] := MemberQ[{Symbol,Function},Head[f]];
total[xs_] := Module[{s=0.,c=0.,t},Do[t=s+x;c+=If[Abs[s]>=Abs[x],(s-t)+x,(x-t)+s];s=t,{x,xs}];s+c];
midpoint[a_,b_] := a+(b-a)/2;
opposite[a_,b_] := TrueQ[stored[a]<0<stored[b]||stored[b]<0<stored[a]];
RootBracket[f_,lo_,hi_,method_:"bisection",derivative_:None,xTolerance_:10.^-10,relativeTolerance_:0.,maxIterations_:128] := Catch[Catch[Module[
 {a=bounded[lo],b=bounded[hi],at=bounded[xTolerance,0,mx],rt=bounded[relativeTolerance,0,1],n=count[maxIterations,1,256],
 evaluations=0,de=0,fa=Null,fb=Null,trace={},evaluate,finish,width,m,x,used,candidate,p,y,d,aa,bb},
 req[callable[f]&&MemberQ[{"bisection","newton","secant"},method]&&(method!="newton"||(callable[derivative]&&derivative=!=None))&&stored[a]<stored[b]];
 evaluate[z_] := Module[{r},evaluations++;r=f[z];If[valid[r],N[r,MachinePrecision],Null]];
 finish[status_] := Module[{i,est,value,mm},i=fa=!=Null&&(fb===Null||Abs[stored[fa]]<=Abs[stored[fb]]);est=If[i,a,If[fb===Null,Null,b]];value=If[i,fa,fb];mm=midpoint[a,b];
 <|"status"->status,"lo"->a,"hi"->b,"fLo"->fa,"fHi"->fb,"estimate"->est,"residual"->If[value===Null,Null,Abs[value]],
 "midpoint"->mm,"radius"->Max[mm-a,b-mm],"signBracket"->(fa=!=Null&&fb=!=Null&&(stored[fa]==0||stored[fb]==0||opposite[fa,fb])),
 "evaluations"->evaluations,"derivativeEvaluations"->de,"trace"->trace|>];
 fa=evaluate[a];fb=evaluate[b];If[fa===Null||fb===Null,Throw[finish["invalidEvaluation"],done]];
 If[stored[fa]==0,b=a;fb=fa;Throw[finish["sampledZero"],done]];If[stored[fb]==0,a=b;fa=fb;Throw[finish["sampledZero"],done]];
 If[!opposite[fa,fb],Throw[finish["noSignChange"],done]];
 Do[width=b-a;If[stored[width]<=stored[at+rt Max[Abs[a],Abs[b]]],Throw[finish["widthReached"],done]];
 m=midpoint[a,b];If[!TrueQ[stored[a]<stored[m]<stored[b]],Throw[finish["stagnated"],done]];x=m;used="bisection";candidate=Null;
 If[method=="newton",{p,y}=If[Abs[stored[fa]]<=Abs[stored[fb]],{a,fa},{b,fb}];de++;d=derivative[p];
 If[valid[d]&&stored[d]!=0,candidate=p-y/N[d,MachinePrecision]],If[method=="secant",aa=Abs[fa];bb=Abs[fb];candidate=a+width(aa/(aa+bb))]];
 If[NumberQ[candidate]&&TrueQ[stored[a]<stored[candidate]<stored[b]]&&TrueQ[stored[candidate-a]>=stored[width/4]&&stored[b-candidate]>=stored[width/4]],x=candidate;used=method];
 y=evaluate[x];AppendTo[trace,<|"lo"->a,"hi"->b,"fLo"->fa,"fHi"->fb,"x"->x,"fx"->y,"used"->used|>];
 If[y===Null,Throw[finish["invalidEvaluation"],done]];If[stored[y]==0,a=b=x;fa=fb=y;Throw[finish["sampledZero"],done]];
 If[opposite[fa,y],b=x;fb=y,a=x;fa=y],{n}];
 finish[If[stored[b-a]<=stored[at+rt Max[Abs[a],Abs[b]]],"widthReached","iterationLimit"]]],done],invalid];
samples[x_,y_,l_,h_] := Module[{rows},req[ListQ[x]&&ListQ[y]&&Length[x]==Length[y]&&l<=Length[x]<=h];rows=SortBy[MapThread[{bounded[#1],bounded[#2]}&,{x,y}],stored[First[#]]&];
 req[And@@Table[stored[rows[[i,1]]]>stored[rows[[i-1,1]]],{i,2,Length[rows]}]];rows];
point[rows_,t_] := bounded[t,rows[[1,1]],rows[[-1,1]]];
product[a_,b_] := Module[{v=a b},req[stored[a]==0||stored[b]==0||(NumberQ[v]&&TrueQ[Abs[stored[v]]>=stored[normal]])];v];
ratio[a_,b_] := Module[{v=a/b},req[stored[a]==0||(NumberQ[v]&&TrueQ[Abs[stored[v]]>=stored[normal]])];v];
twoSum[a_,b_] := Module[{s=a+b,z},z=s-a;{s,(a-(s-z))+(b-z)}];
twoProduct[a_,b_] := Module[{p},If[stored[a]==0||stored[b]==0,Return[{0.,0.}]];p=a b;req[NumberQ[p]&&TrueQ[Abs[stored[p]]>=2^-900]];
 {p,N[stored[a] stored[b]-stored[p],MachinePrecision]}];
grow[expansion_,v_] := Module[{q=v,nxt={},s,r},Do[{s,r}=twoSum[q,e];If[stored[r]!=0,AppendTo[nxt,r]];q=s,{e,expansion}];If[stored[q]!=0,AppendTo[nxt,q]];nxt];
exactLinear[a_,b_,fa_,fb_,t_] := Module[{span=b-a,scale,ex={},num,val},scale=N[2^(Last[MantissaExponent[stored[span],2]]-1),MachinePrecision];
 Do[Do[Do[ex=grow[ex,z],{z,twoProduct[ratio[d,scale],row[[3]]]}],{d,twoSum[row[[1]],-row[[2]]]}],{row,{{b,t,fa},{t,a,fb}}}];
 num=total[ex];val=num/(span/scale);req[NumberQ[val]&&TrueQ[stored[num]==0||Abs[stored[val]]>=stored[normal]]];val];
linearPair[left_,right_,t_] := Module[{a,fa,b,fb,w,v,p,q,num,mass,c,value,recovered},
 {a,fa}=left;{b,fb}=right;w=ratio[b-t,b-a];v=ratio[t-a,b-a];p=product[w,fa];q=product[v,fb];num=total[{p,q}];mass=Abs[p]+Abs[q];
 c=If[stored[mass]==0,1.,If[stored[num]==0,Infinity,mass/Abs[num]]];value=If[c>10^4,exactLinear[a,b,fa,fb,t],num];
 recovered=If[stored[mass]==0,1.,If[stored[value]==0,Null,mass/Abs[value]]];
 <|"value"->value,"weights"->{w,v},"numeratorCondition"->recovered|>];
BarycentricInterpolate[x_,y_,t_] := Catch[Module[{rows=samples[x,y,1,32],tt,i,span,weights,factors,sign,d,scale,delta,nearest,terms,den,condition,weighted,num,mass,nc,value,r},
 tt=point[rows,t];i=FirstPosition[rows,row_/;stored[row[[1]]]==stored[tt],Missing[],{1}];
 If[i=!=Missing[],Return[<|"value"->rows[[i[[1]],2]],"condition"->1.,"numeratorCondition"->1.,"nodeIndex"->i[[1]]-1|>]];
 If[Length[rows]==2,r=linearPair[rows[[1]],rows[[2]],tt];Return[<|"value"->r["value"],"condition"->1.,"numeratorCondition"->r["numeratorCondition"],"nodeIndex"->Null|>]];
 span=rows[[-1,1]]-rows[[1,1]];
 weights=Table[factors={};sign=1.;Do[If[i!=j,d=(rows[[i,1]]-rows[[j,1]])/span;req[Abs[stored[d]]>=stored[10.^-8]];sign*=Sign[d];AppendTo[factors,Abs[d]]],{j,Length[rows]}];sign/(Times@@Sort[factors]),{i,Length[rows]}];
 scale=Max[Abs[weights]];delta=tt-rows[[All,1]];nearest=Min[Abs[delta]];terms=MapThread[product[ratio[#1,scale],ratio[nearest,#2]]&,{weights,delta}];
 den=total[terms];req[stored[den]!=0];condition=total[Abs[terms]]/Abs[den];req[NumberQ[condition]&&stored[condition]<=10^8];
 weighted=MapThread[product,{terms,rows[[All,2]]}];num=total[weighted];mass=total[Abs[weighted]];nc=If[stored[mass]==0,1.,If[stored[num]==0,Infinity,mass/Abs[num]]];req[NumberQ[nc]&&stored[nc]<=10^8];
 value=num/den;req[NumberQ[value]&&TrueQ[stored[num]==0||Abs[stored[value]]>=stored[normal]]];
 <|"value"->value,"condition"->condition,"numeratorCondition"->nc,"nodeIndex"->Null|>],invalid];
PiecewiseLinear[x_,y_,t_] := Catch[Module[{rows=samples[x,y,2,512],tt,i,j,r},
 tt=point[rows,t];i=FirstPosition[rows,row_/;stored[row[[1]]]==stored[tt],Missing[],{1}];
 If[i=!=Missing[],Return[<|"value"->rows[[i[[1]],2]],"nodeIndex"->i[[1]]-1,"segment"->Null,"weights"->Null,"numeratorCondition"->1.|>]];
 j=FirstPosition[rows,row_/;stored[row[[1]]]>stored[tt],Missing[],{1}][[1]];r=linearPair[rows[[j-1]],rows[[j]],tt];
 Join[r,<|"nodeIndex"->Null,"segment"->{j-2,j-1}|>]],invalid];
grid[a_,b_] := Module[{m=midpoint[a,b],w=b-a},If[TrueQ[stored[a]<stored[m]<stored[b]]&&Abs[(m-a)/w-.5]<=5 10.^-9&&Abs[(b-m)/w-.5]<=5 10.^-9,m,Null]];
panel[a_,b_,fa_,fm_,fb_] := Module[{s=total[{fa,4 fm,fb}],avg,v},avg=s/6;If[stored[s]!=0&&Abs[stored[avg]]<stored[normal],Return[Null]];v=(b-a) avg;
 If[stored[avg]!=0&&(!NumberQ[v]||Abs[stored[v]]<stored[normal]),Null,v]];
AdaptiveSimpson[f_,lo_,hi_,absoluteTolerance_:10.^-8,maxEvaluations_:8193,maxDepth_:20,minDepth_:0] := Catch[Catch[Module[
 {a=bounded[lo],b=bounded[hi],tol=bounded[absoluteTolerance,10.^-250,10.^200],ne=count[maxEvaluations,3,8193],nd=count[maxDepth,0,24],md,sign=1.,evaluations=0,deepest=0,accepted={},errors={},trace={},stack={},evaluate,finish,m,fa,fm,fb,s,z,l,r,fl,fr,sl,sr,refined,delta,err,corrected,nxt,depth,local},
 req[callable[f]];md=count[minDepth,0,nd];If[stored[a]>stored[b],{a,b}={b,a};sign=-1.];
 evaluate[x_] := Module[{y},evaluations++;y=f[x];If[valid[y],N[y,MachinePrecision],Null]];
 finish[status_,known_:True,extra_:{}] := <|"status"->status,"value"->If[known,sign total[Join[accepted,extra,If[Length[stack]==0,{},stack[[All,7]]]]],Null],
 "estimatedError"->If[status=="estimatedConverged",total[errors],Null],"evaluations"->evaluations,"acceptedPanels"->Length[accepted],
 "unresolvedPanels"->Length[extra]+Length[stack],"maxDepthReached"->deepest,"trace"->trace|>;
 If[stored[a]==stored[b],Throw[finish["estimatedConverged"],done]];m=grid[a,b];If[m===Null,Throw[finish["stagnated",False],done]];
 {fa,fm,fb}={evaluate[a],evaluate[m],evaluate[b]};If[MemberQ[{fa,fm,fb},Null],Throw[finish["invalidEvaluation",False],done]];
 s=panel[a,b,fa,fm,fb];If[s===Null,Throw[finish["numericFailure",False],done]];AppendTo[stack,{a,b,m,fa,fm,fb,s,0,tol}];
 While[Length[stack]>0,z=Last[stack];stack=Most[stack];{a,b,m,fa,fm,fb,s,depth,local}=z;deepest=Max[deepest,depth];l=grid[a,m];r=grid[m,b];
 If[l===Null||r===Null,Throw[finish["stagnated",True,{s}],done]];
 If[evaluations+2>ne,Throw[finish["evaluationLimit",True,{s}],done]];fl=evaluate[l];fr=evaluate[r];If[fl===Null||fr===Null,Throw[finish["invalidEvaluation",False,{s}],done]];
 sl=panel[a,m,fa,fl,fm];sr=panel[m,b,fm,fr,fb];If[sl===Null||sr===Null,Throw[finish["numericFailure",False,{s}],done]];
 refined=total[{sl,sr}];delta=total[{sl,sr,-s}];err=Abs[delta/15];corrected=total[{refined,delta/15}];
 If[depth>=md&&stored[err]<=stored[local],AppendTo[accepted,corrected];AppendTo[errors,err];AppendTo[trace,<|"lo"->a,"hi"->b,"depth"->depth,"estimatedError"->err,"value"->corrected|>],
 If[depth>=nd,Throw[finish["depthLimit",True,{refined}],done]];nxt=local/2;If[stored[nxt]==0,Throw[finish["numericFailure",True,{refined}],done]];
 AppendTo[stack,{m,b,r,fm,fr,fb,sr,depth+1,nxt}];AppendTo[stack,{a,m,l,fa,fl,fm,sl,depth+1,nxt}]]];
 finish["estimatedConverged"]],done],invalid];
End[];EndPackage[];
