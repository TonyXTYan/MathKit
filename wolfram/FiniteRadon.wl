(* Finite prime modular lines, exact integer projections. *)
ClearAll[frIntegerQ,frPrimeQ,frVecQ,frDirsQ,frBin,RadonForward,RadonAdjoint,RadonSlice,RadonReconstruct,RadonDisk];
frIntegerQ[x_,lo_,hi_] := IntegerQ[x]&&TrueQ[lo<=x<=hi];
frPrimeQ[p_] := IntegerQ[p]&&MemberQ[{2,3,5,7},p];
frVecQ[a_,n_,cap_] := ListQ[a]&&Length[a]==n&&AllTrue[a,frIntegerQ[#,-cap,cap]&];
frDirsQ[p_,d_] := frPrimeQ[p]&&ListQ[d]&&TrueQ[1<=Length[d]<=p+1]&&AllTrue[d,frIntegerQ[#,0,p]&]&&Length[DeleteDuplicates[d]]==Length[d];
frBin[p_,d_,x_,y_] := If[d==p,x,Mod[y-d x,p]];
RadonForward[p_,image_,directions_] := Module[{row},
 If[!frDirsQ[p,directions]||!frVecQ[image,p p,10000],Return[$Failed]];
 Table[row=ConstantArray[0,p];Do[row[[frBin[p,d,Mod[i,p],Quotient[i,p]]+1]]+=image[[i+1]],{i,0,p p-1}];row,{d,directions}]];
RadonAdjoint[p_,rays_,directions_] := Module[{},
 If[!frDirsQ[p,directions]||!ListQ[rays]||Length[rays]!=Length[directions]||!AllTrue[rays,frVecQ[#,p,1000000]&],Return[$Failed]];
 Table[Sum[rays[[j,frBin[p,directions[[j]],Mod[i,p],Quotient[i,p]]+1]],{j,Length[directions]}],{i,0,p p-1}]];
RadonSlice[p_,image_,direction_,k_] := Module[{proj,frequency,pb,ib},
 If[!frDirsQ[p,{direction}]||!frIntegerQ[k,0,p-1],Return[$Failed]];
 proj=RadonForward[p,image,{direction}];If[proj===$Failed,Return[$Failed]];proj=First[proj];
 frequency=If[direction==p,{k,0},{Mod[-k direction,p],k}];pb=ib=ConstantArray[0,p];
 Do[pb[[Mod[k b,p]+1]]+=proj[[b+1]],{b,0,p-1}];
 Do[ib[[Mod[frequency[[1]] Mod[i,p]+frequency[[2]] Quotient[i,p],p]+1]]+=image[[i+1]],{i,0,p p-1}];
 <|"frequency"->frequency,"projectionBuckets"->pb,"imageBuckets"->ib|>];
RadonReconstruct[p_,rays_,ridge_:0] := Module[{back,a,n,den,nums,totalN,res},
 If[!frPrimeQ[p]||!frIntegerQ[ridge,0,100],Return[$Failed]];
 back=RadonAdjoint[p,rays,Range[0,p]];If[back===$Failed,Return[$Failed]];
 a=p+ridge;n=p p;den=a (a+n);nums=(a+n) back-Total[back];totalN=Total[nums];res=a nums+totalN-den back;
 <|"numerators"->nums,"denominator"->den,"normalResidual"->res,"backprojection"->back|>];
RadonDisk[radius_,offset_,scale_] := Module[{s,product},
 If[!frIntegerQ[radius,1,10000]||!frIntegerQ[offset,-10000,10000]||!frIntegerQ[scale,1,10000],Return[$Failed]];
 s=Abs[offset];product=If[s>=radius,0,(radius-s)(radius+s)];
 <|"chordSquared"->{4 product,scale scale},"chord"->N[2 Sqrt[product]/scale]|>];
