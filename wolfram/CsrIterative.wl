(* Explicit #115 topology validation; real iterative reference. *)
Begin["Global`"];Get[FileNameJoin[{DirectoryName[$InputFileName],"CsrSpectral.wl"}]];End[];
BeginPackage["MathKit`CsrIterative`"];
CanonicalRealCSR::usage="CanonicalRealCSR[a] validates real CSR using the integer topology validator.";
CSRMatvecReal::usage="CSRMatvecReal[a,x] gives stored-real sparse product.";
CSRGmres::usage="CSRGmres[a,b,restart,maxIterations,tolerance,preconditioner] computes restarted GMRES.";
CSRStationary::usage="CSRStationary[a,b,method,maxIterations,tolerance] computes Jacobi or Gauss-Seidel.";
Begin["`Private`"];
stored[x_] := If[InexactNumberQ[x],SetPrecision[x,Infinity],x];
mn=10.^-100;mx=10.^100;normal=2.^-1022;eps=2.^-52;
req[q_] := If[!TrueQ[q],Throw[$Failed,invalid]];
numreq[q_] := If[!TrueQ[q],Throw[$Failed,numeric]];
real[x_] := Module[{v},req[NumberQ[x]&&TrueQ[Im[x]==0]&&TrueQ[Abs[stored[x]]<=stored[mx]]];v=N[x,MachinePrecision];
 req[NumberQ[v]&&TrueQ[Abs[stored[v]]<=stored[mx]]&&TrueQ[stored[x]==0||Abs[stored[v]]>=stored[mn]]];If[stored[v]==0,0.,v]];
count[x_,l_,h_] := (req[IntegerQ[x]&&l<=x<=h];x);
vec[x_,n_] := (req[ListQ[x]&&Length[x]==n];real/@x);
canonical[a_] := Module[{values,pat},req[AssociationQ[a]&&KeyExistsQ[a,"values"]&&ListQ[a["values"]]&&Length[a["values"]]<=4096];
 values=real/@a["values"];req[AllTrue[values,stored[#]!=0&]];
 pat=Global`CanonicalCSR[Join[a,<|"values"->ConstantArray[1,Length[values]]|>]];req[AssociationQ[pat]];Join[pat,<|"values"->values|>]];
CanonicalRealCSR[a_] := Catch[canonical[a],invalid];
(* Exact stored product sum, with same nonzero product guard as executable ports. *)
acc[base_,pairs_] := Module[{v=stored[base],a,b,p,y},
 Do[{a,b}=row;If[stored[a]!=0&&stored[b]!=0,p=a b;numreq[NumberQ[p]&&TrueQ[Abs[stored[p]]>=2^-900]];v+=stored[a] stored[b]],{row,pairs}];
 y=N[v,MachinePrecision];numreq[NumberQ[y]&&TrueQ[v==0||stored[y]!=0]];If[stored[y]==0,0.,y]];
maxabs[x_] := Max[Prepend[Abs[x],0.]];
norm[x_] := Module[{m=maxabs[x]},If[stored[m]==0,0.,m Sqrt[Total[(x/m)^2]]]];
dot[x_,y_] := acc[0.,Transpose[{x,y}]];
row[m_,i_,x_,base_:0.,sgn_:1.,off_:False] := acc[base,Table[If[off&&m["columns"][[k]]==i-1,Nothing,{sgn m["values"][[k]],x[[m["columns"][[k]]+1]]}],{k,m["rowPtr"][[i]]+1,m["rowPtr"][[i+1]]}]];
matvec[m_,x_] := Table[row[m,i,x],{i,m["rows"]}];
residual[m_,b_,x_] := Table[row[m,i,x,b[[i]],-1.],{i,m["rows"]}];
CSRMatvecReal[a_,x_] := Catch[Catch[Module[{m=canonical[a]},matvec[m,vec[x,m["cols"]]]],numeric],invalid];
scale[x_] := Module[{a=maxabs[x]},If[stored[a]==0,1.,N[2^(Last[MantissaExponent[stored[a],2]]-1),MachinePrecision]]];
checked[x_,cap_:mx] := (numreq[NumberQ[x]&&TrueQ[Abs[stored[x]]<=stored[cap]]&&TrueQ[stored[x]==0||Abs[stored[x]]>=stored[normal]]];x);
divide[a_,b_] := Module[{x},numreq[stored[b]!=0];x=a/b;numreq[NumberQ[x]&&TrueQ[stored[a]==0||stored[x]!=0]];checked[x]];
prepare[input_,rhs_,tol_,maxit_,diagonal_] := Module[{m=canonical[input],b,a,as,bs,bn,diag,anorm=0.,s,t},
 req[m["rows"]==m["cols"]];b=vec[rhs,m["cols"]];count[maxit,0,256];req[NumberQ[tol]&&TrueQ[stored[10.^-12]<=stored[tol]<=1]];t=N[tol,MachinePrecision];
 as=scale[m["values"]];bs=scale[b];a=Join[m,<|"values"->m["values"]/as|>];bn=b/bs;diag=ConstantArray[0.,m["rows"]];
 Do[s=0.;Do[s+=Abs[m["values"][[k]]];If[m["columns"][[k]]==i-1,diag[[i]]=a["values"][[k]]],{k,m["rowPtr"][[i]]+1,m["rowPtr"][[i+1]]}];anorm=Max[anorm,s],{i,m["rows"]}];
 If[diagonal,req[AllTrue[diag,Abs[stored[#]]>=stored[10.^-12]&]]];
 <|"m"->m,"b"->b,"a"->a,"bn"->bn,"bs"->bs,"factor"->bs/as,"diag"->diag,"anorm"->anorm,"bnorm"->norm[b],"bnormN"->norm[bn],"bmax"->maxabs[b],"tol"->t|>];
triangular[rr_,g_,j_] := Module[{y=ConstantArray[0.,j],sc},
 Catch[Do[sc=Max[Abs[rr[[# ,i]]]&/@Range[i,j]];If[!(Abs[stored[rr[[i,i]]]]>64 stored[eps] stored[sc]),Throw[Null,singular]];
 y[[i]]=divide[acc[g[[i]],Table[{-rr[[k,i]],y[[k]]},{k,i+1,j}]],rr[[i,i]]],{i,j,1,-1}];y,singular]];
solve[input_,rhs_,method_,restart_,maxit_,tol_,pre_] := Catch[Module[
 {p,n,restartN,x,z,r,mv=0,trace,first,iterations=0,restarts=0,started=False,basis={},zb={},hs={},rr={},cs={},sn={},g={},finish,commit,base,beta,w,w0,h,dd,col,u,v,rho,c,ss,old,y,candidate,cycle,happy,nx,relative,den,backward,rv,normalized,estimated},
 req[MemberQ[{"gmres","jacobi","gauss-seidel"},method]&&MemberQ[{"none","diagonal"},pre]];
 p=prepare[input,rhs,tol,maxit,method!="gmres"||pre=="diagonal"];n=p["m"]["rows"];restartN=Min[count[restart,1,32],n];
 x=ConstantArray[0.,n];z=x;r=p["b"];first=If[stored[p["bnorm"]]==0,0.,1.];
 trace={<|"residual"->p["bnorm"],"relativeResidual"->first,"backwardError"->first,"estimatedRelativeResidual"->first,"cycle"->0,"inner"->0|>};
 finish[status_] := <|"status"->status,"iterations"->iterations,"restarts"->restarts,"solution"->x,"residualVector"->r,"matvecs"->mv,"trace"->trace,
 "arnoldi"->If[started,<|"basis"->basis,"preconditionedBasis"->zb,"hessenberg"->hs|>,Null]|>;
 commit[ca_,est_,cy_,in_] := Module[{out,nr,rn,rel,de,bw,ww},
 out=Table[checked[ca[[i]]];ww=ca[[i]] p["factor"];numreq[NumberQ[ww]&&TrueQ[stored[ca[[i]]]==0||stored[ww]!=0]];checked[ww,10.^200],{i,n}];
 mv++;nr=residual[p["m"],p["b"],out];rn=norm[nr];rel=rn/p["bnorm"];de=p["anorm"] maxabs[out]+p["bmax"];bw=If[stored[de]==0,0.,maxabs[nr]/de];numreq[NumberQ[rel]&&NumberQ[bw]];
 x=out;z=ca;r=nr;AppendTo[trace,<|"residual"->rn,"relativeResidual"->rel,"backwardError"->bw,"estimatedRelativeResidual"->est,"cycle"->cy,"inner"->in|>];
 TrueQ[stored[rel]<=stored[p["tol"]]*(1-64 stored[eps])]];
 If[stored[p["bnorm"]]==0||stored[p["tol"]]==1,Return[finish["converged"]]];
 Catch[Catch[
 If[method!="gmres",
 While[iterations<maxit,iterations++;nx=z;Do[nx[[i]]=divide[row[p["a"],i,If[method=="jacobi",z,nx],p["bn"][[i]],-1.,True],p["diag"][[i]]],{i,n}];
 If[commit[nx,Null,1,iterations],Throw[finish["converged"],done]]],
 While[iterations<maxit,
 normalized=Table[rv=r[[i]]/p["bs"];numreq[NumberQ[rv]&&TrueQ[stored[r[[i]]]==0||stored[rv]!=0]];checked[rv],{i,n}];beta=norm[normalized];If[!(stored[beta]>0),Throw[finish["breakdown"],done]];
 base=z;basis={normalized/beta};zb={};hs={};rr={};cs={};sn={};g={beta};cycle=restarts+1;started=True;
 Do[If[iterations>=maxit,Break[]];iterations++;
 nx=If[pre=="diagonal",MapThread[divide,{basis[[j]],p["diag"]}],basis[[j]]];mv++;w=matvec[p["a"],nx];w0=norm[w];h=ConstantArray[0.,j+1];
 Do[dd=dot[basis[[i]],w];h[[i]]=acc[h[[i]],{{1.,dd}}];w=MapThread[acc[#1,{{-dd,#2}}]&,{w,basis[[i]]}],{2},{i,j}];
 h[[j+1]]=norm[w];AppendTo[zb,nx];AppendTo[hs,h];happy=TrueQ[stored[h[[j+1]]]<=64 stored[eps] n stored[w0]];If[!happy,AppendTo[basis,w/h[[j+1]]]];col=h;
 Do[{u,v}=col[[{i,i+1}]];col[[i]]=acc[0.,{{cs[[i]],u},{sn[[i]],v}}];col[[i+1]]=acc[0.,{{-sn[[i]],u},{cs[[i]],v}}],{i,j-1}];
 rho=norm[col[[{j,j+1}]]];If[!(stored[rho]>64 stored[eps] stored[w0]),Throw[finish["breakdown"],done]];
 c=col[[j]]/rho;ss=col[[j+1]]/rho;AppendTo[cs,c];AppendTo[sn,ss];col[[j]]=rho;col[[j+1]]=0.;AppendTo[rr,col];
 old=g[[j]];g[[j]]=acc[0.,{{c,old}}];AppendTo[g,acc[0.,{{-ss,old}}]];y=triangular[rr,g,j];
 If[y===Null,Throw[finish["breakdown"],done]];candidate=Table[acc[base[[k]],Table[{y[[i]],zb[[i,k]]},{i,j}]],{k,n}];
 estimated=Abs[g[[j+1]]]/p["bnormN"];If[commit[candidate,estimated,cycle,j],Throw[finish["converged"],done]];
 If[happy,Throw[finish["breakdown"],done]],{j,restartN}];If[iterations<maxit,restarts++]]];
 finish["iterationLimit"],done],numeric,Function[{value,tag},finish["numericalBreakdown"]]]],invalid];
CSRGmres[a_,b_,restart_:20,maxIterations_:128,tolerance_:10.^-8,preconditioner_:"none"] := solve[a,b,"gmres",restart,maxIterations,tolerance,preconditioner];
CSRStationary[a_,b_,method_:"jacobi",maxIterations_:128,tolerance_:10.^-8] := If[MemberQ[{"jacobi","gauss-seidel"},method],solve[a,b,method,1,maxIterations,tolerance,"none"],$Failed];
End[];EndPackage[];
