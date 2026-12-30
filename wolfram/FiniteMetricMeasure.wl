(* Exact bounded finite metric and atomic measure. Atom and metric indices are zero based. *)
FmmIntQ[x_,lo_,hi_] := IntegerQ[x]&&lo<=x<=hi;
FmmVecQ[x_,n_,lo_,hi_] := ListQ[x]&&Length[x]===n&&AllTrue[x,FmmIntQ[#,lo,hi]&];
FmmMetricQ[n_,d_] := FmmIntQ[n,1,64]&&FmmVecQ[d,n^2,0,1000000];
FmmFailure[n_,d_] := Catch[Module[{i,j,k},
  Do[If[d[[i n+i+1]]!=0,Throw[{1,i,i,-1}]],{i,0,n-1}];
  Do[If[d[[i n+j+1]]==0||d[[j n+i+1]]==0,Throw[{2,i,j,-1}]];
    If[d[[i n+j+1]]!=d[[j n+i+1]],Throw[{3,i,j,-1}]],{i,0,n-1},{j,i+1,n-1}];
  Do[If[d[[i n+k+1]]>d[[i n+j+1]]+d[[j n+k+1]],Throw[{4,i,j,k}]],{i,0,n-1},{j,0,n-1},{k,0,n-1}];
  {0,-1,-1,-1}
]];
FiniteMetricCheck[n_,d_] := If[FmmMetricQ[n,d],FmmFailure[n,d],$Failed];
FmmCheckedMetricQ[n_,d_] := FmmMetricQ[n,d]&&First[FmmFailure[n,d]]==0;
FmmRatioQ[num_,den_,positive_:False] := FmmIntQ[num,If[positive,1,0],1000000]&&FmmIntQ[den,1,1000000];
FiniteMetricBall[n_,d_,center_,num_,den_,closed_] :=
  If[FmmCheckedMetricQ[n,d]&&FmmIntQ[center,0,n-1]&&FmmRatioQ[num,den]&&MemberQ[{True,False},closed],
    Select[Range[0,n-1],If[closed,den d[[center n+#+1]]<=num,den d[[center n+#+1]]<num]&],$Failed];
FiniteMetricContraction[n_,d_,f_,start_,num_,den_] := Catch[Module[{i,j,orbit,x,next,fuel},
  If[!And[FmmCheckedMetricQ[n,d],FmmVecQ[f,n,0,n-1],FmmIntQ[start,0,n-1],FmmRatioQ[num,den],num<den],Throw[$Failed]];
  Do[If[den d[[f[[i+1]] n+f[[j+1]]+1]]>num d[[i n+j+1]],Throw[<|"valid"->False,"witness"->{i,j},"fixed"->Null,"orbit"->{},"distances"->{}|>]],{i,0,n-1},{j,0,n-1}];
  orbit={start};x=start;fuel=d[[start n+f[[start+1]]+1]]+1;
  Do[next=f[[x+1]];If[next==x,Throw[<|"valid"->True,"witness"->{},"fixed"->x,"orbit"->orbit,"distances"->(d[[# n+x+1]]& /@ orbit)|>]];
    AppendTo[orbit,next];x=next,{fuel}];$Failed
]];
FiniteMetricCauchyTail[n_,d_,seq_,num_,den_] := Module[{m=Length[seq],i,j,v,diameters,first},
  If[!And[FmmCheckedMetricQ[n,d],FmmIntQ[m,1,128],FmmVecQ[seq,m,0,n-1],FmmRatioQ[num,den,True]],Return[$Failed]];
  diameters=ConstantArray[0,m];first=m;
  Do[v=If[i<m,diameters[[i+1]],0];Do[v=Max[v,d[[seq[[i]] n+seq[[j]]+1]]],{j,i+1,m}];
    diameters[[i]]=v;If[den v<num,first=i-1],{i,m,1,-1}];
  <|"first"->first,"diameters"->diameters|>
];
FmmWeightsQ[w_,cap_:1000000,max_:64] := ListQ[w]&&FmmIntQ[Length[w],1,max]&&FmmVecQ[w,Length[w],0,cap];
FmmSubsetQ[s_,n_] := ListQ[s]&&Length[s]<=n&&FmmVecQ[s,Length[s],0,n-1]&&DuplicateFreeQ[s];
FiniteAtomicMeasure[w_,subset_] :=
  If[FmmWeightsQ[w]&&FmmSubsetQ[subset,Length[w]],Total[w[[subset+1]]],$Failed];
FiniteAtomicIntegral[w_,v_,subset_] := Module[{n=Length[w],groups,levels},
  If[!And[FmmWeightsQ[w],FmmVecQ[v,n,-1000000,1000000],FmmSubsetQ[subset,n]],Return[$Failed]];
  groups=GatherBy[Sort[subset],v[[#+1]]&];
  levels=SortBy[Map[<|"value"->v[[First[#]+1]],"mass"->Total[w[[#+1]]],"indices"->#|>&,groups],#["value"]&];
  <|"mass"->Total[w[[subset+1]]],"integral"->Total[w[[subset+1]] v[[subset+1]]],"l1"->Total[w[[subset+1]] Abs[v[[subset+1]]]],"levels"->levels|>
];
FiniteAtomicDeviation[w_,r_,v_,num_,den_] := Module[{n=Length[w],diff,bad,positive},
  If[!And[FmmWeightsQ[w],FmmVecQ[r,n,-1000000,1000000],FmmVecQ[v,n,-1000000,1000000],FmmRatioQ[num,den,True]],Return[$Failed]];
  diff=Abs[v-r];bad=Select[Range[0,n-1],den diff[[#+1]]>=num&];positive=Select[Range[0,n-1],w[[#+1]]>0&];
  <|"badMass"->Total[w[[bad+1]]],"l1"->Total[w diff],"essentialMax"->Max[Prepend[diff[[positive+1]],0]],"pointwiseMax"->Max[diff],"bad"->bad|>
];
FiniteObservedTailBelow[v_,threshold_] := Module[{m=Length[v],first,i},
  If[!And[FmmIntQ[m,1,128],FmmVecQ[v,m,0,10^15],FmmIntQ[threshold,1,10^15+1]],Return[$Failed]];
  first=m;Do[If[v[[i]]>=threshold,Break[]];first=i-1,{i,m,1,-1}];first
];
FiniteAtomicProductIntegral[a_,b_,v_] := Module[{n=Length[a],m=Length[b],matrix,rows,columns,direct},
  If[!And[FmmWeightsQ[a,1000,32],FmmWeightsQ[b,1000,32],FmmVecQ[v,n m,-1000000,1000000]],Return[$Failed]];
  matrix=Partition[v,m];rows=matrix.b;columns=a.matrix;
  direct=Total[Flatten[Outer[Times,a,b] matrix]];
  <|"direct"->direct,"rowTotal"->a.rows,"colTotal"->columns.b,"rows"->rows,"columns"->columns|>
];
