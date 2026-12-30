BeginPackage["MathKit`FinitePolynomial`"];
PolynomialDivision::usage="Exact bounded graded-lex bivariate division over F_p.";
BuchbergerCertificate::usage="Bounded Buchberger completion with provenance and all-pair certificates.";
QuadraticExtension::usage="Exact irreducible quadratic F_p quotient arithmetic.";
Begin["`Private`"];
primes={2,3,5,7,11,13,17,19,23,29,31};cap=12;size=91;maxBasis=8;
mon=Flatten[Table[Table[{x,d-x},{x,0,d}],{d,0,cap}],1];
valid[x_,lo_,hi_]:=IntegerQ[x]&&lo<=x<=hi;
primeOK[p_]:=IntegerQ[p]&&MemberQ[primes,p];
listing[a_,lo_,hi_]:=ListQ[a]&&lo<=Length[a]<=hi;
zeroPoly[]:=ConstantArray[0,size];
idx[x_,y_]:=If[x+y>cap,Throw[$Failed,polyFailure],Quotient[(x+y)(x+y+1),2]+x+1];
inverseMod[a_,p_]:=Module[{r=SelectFirst[Range[1,p-1],Mod[a #,p]==1&,$Failed]},If[r===$Failed,Throw[$Failed,polyFailure],r]];
parsePoly[a_,p_]:=Module[{r=zeroPoly[],x,y,c,j},
 If[!listing[a,0,32],Throw[$Failed,polyFailure]];
 Do[If[!listing[t,3,3],Throw[$Failed,polyFailure]];{x,y,c}=t;
  If[!valid[x,0,6]||!valid[y,0,6]||x+y>6||!valid[c,1-p,p-1],Throw[$Failed,polyFailure]];
  j=idx[x,y];r[[j]]=Mod[r[[j]]+c,p],{t,a}];r];
terms[a_]:=Table[Append[mon[[i]],a[[i]]],{i,Reverse[Select[Range[size],a[[#]]!=0&]]}];
lead[a_]:=SelectFirst[Range[size,1,-1],a[[#]]!=0&,0];
addShift[a_,b_,x_,y_,c_,p_]:=Module[{r=a,u,v,j},
 Do[If[b[[i]]!=0,{u,v}=mon[[i]];j=idx[x+u,y+v];r[[j]]=Mod[r[[j]]+c b[[i]],p]],{i,size}];r];
scale[a_,c_,p_]:=Mod[c a,p];
divide[f_,basis_,p_]:=Module[{h=f,r=zeroPoly[],q=Table[zeroPoly[],{Length[basis]}],steps=0,k,x,y,c,used,l,u,v,s,i,check},
 If[AnyTrue[basis,lead[#]==0&],Throw[$Failed,polyFailure]];
 While[(k=lead[h])>0,{x,y}=mon[[k]];c=h[[k]];used=False;
  Do[l=lead[basis[[j]]];{u,v}=mon[[l]];
   If[u<=x&&v<=y,s=Mod[c inverseMod[basis[[j,l]],p],p];i=idx[x-u,y-v];
    q[[j,i]]=Mod[q[[j,i]]+s,p];h=addShift[h,basis[[j]],x-u,y-v,-s,p];used=True;Break[]],{j,Length[basis]}];
  If[!used,r[[k]]=c;h[[k]]=0];steps++;If[lead[h]>=k||steps>size,Throw[$Failed,polyFailure]]];
 check=r;Do[If[q[[j,i]]!=0,check=addShift[check,basis[[j]],mon[[i,1]],mon[[i,2]],q[[j,i]],p]],{j,Length[q]},{i,size}];
 If[check=!=f||AnyTrue[terms[r],Function[t,AnyTrue[basis,Function[g,With[{u=mon[[lead[g]]]},u[[1]]<=t[[1]]&&u[[2]]<=t[[2]]]]]]],Throw[$Failed,polyFailure]];
 {q,r,steps}];
divResult[d_]:=<|"quotients"->(terms/@d[[1]]),"remainder"->terms[d[[2]]],"steps"->d[[3]]|>;
PolynomialDivision[p_,f_,gs_]:=Catch[Module[{a,b,d},
 If[!primeOK[p]||!listing[gs,1,6],Throw[$Failed,polyFailure]];a=parsePoly[f,p];b=parsePoly[#,p]&/@gs;d=divide[a,b,p];
 Join[<|"normalizedDividend"->terms[a],"normalizedDivisors"->(terms/@b)|>,divResult[d]]],polyFailure];
sPoly[a_,b_,p_]:=Module[{x,y,u,v,xx,yy,s=zeroPoly[]},{x,y}=mon[[lead[a]]];{u,v}=mon[[lead[b]]];xx=Max[x,u];yy=Max[y,v];idx[xx,yy];
 s=addShift[s,a,xx-x,yy-y,inverseMod[a[[lead[a]]],p],p];addShift[s,b,xx-u,yy-v,-inverseMod[b[[lead[b]]],p],p]];
pairCert[i_,j_,s_,d_]:=Join[<|"pair"->{i-1,j-1},"sPolynomial"->terms[s]|>,divResult[d]];
BuchbergerCertificate[p_,gs_,target_]:=Catch[Module[{f,initial,initialScales,basis,queue={},construction={},pairs={},next=1,i,j,s,d,r,factor,added},
 If[!primeOK[p]||!listing[gs,1,4],Throw[$Failed,polyFailure]];f=parsePoly[target,p];initial=parsePoly[#,p]&/@gs;
 If[AnyTrue[initial,lead[#]==0&],Throw[$Failed,polyFailure]];initialScales=inverseMod[#[[lead[#]]],p]&/@initial;basis=MapThread[scale[#1,#2,p]&,{initial,initialScales}];
 Do[AppendTo[queue,{i,j}],{j,1,Length[basis]},{i,1,j-1}];
 While[next<=Length[queue],{i,j}=queue[[next]];next++;s=sPoly[basis[[i]],basis[[j]],p];d=divide[s,basis,p];r=d[[2]];
  If[lead[r]>0,If[Length[basis]>=maxBasis,Throw[$Failed,polyFailure]];factor=inverseMod[r[[lead[r]]],p];added=Length[basis];
   AppendTo[construction,Join[pairCert[i,j,s,d],<|"scaleFactor"->factor,"addedIndex"->added|>]];
   AppendTo[basis,scale[r,factor,p]];Do[AppendTo[queue,{a,added+1}],{a,1,added}]]];
 Do[s=sPoly[basis[[i]],basis[[j]],p];d=divide[s,basis,p];If[lead[d[[2]]]>0,Throw[$Failed,polyFailure]];AppendTo[pairs,pairCert[i,j,s,d]],{j,1,Length[basis]},{i,1,j-1}];
 d=divide[f,basis,p];
 <|"normalizedGenerators"->(terms/@initial),"initialScales"->initialScales,"basis"->(terms/@basis),"construction"->construction,"pairs"->pairs,"normalizedTarget"->terms[f],
 "targetQuotients"->(terms/@d[[1]]),"targetRemainder"->terms[d[[2]]],"targetSteps"->d[[3]],"member"->(lead[d[[2]]]==0)|>],polyFailure];
QuadraticExtension[p_,modulus_,left_,right_]:=Catch[Module[{v,u,a,b,read,mul,conjugate,norm,trace,inverse,power,product,ca,cb,fa,fb,na,nb,np},
 If[!primeOK[p],Throw[$Failed,polyFailure]];
 read[x_]:=If[listing[x,2,2]&&AllTrue[x,valid[#,1-p,p-1]&],Mod[x,p],Throw[$Failed,polyFailure]];
 {v,u}=read[modulus];a=read[left];b=read[right];
 If[AnyTrue[Range[0,p-1],Mod[#^2+u #+v,p]==0&],Throw[$Failed,polyFailure]];
 mul[{x_,y_},{c_,d_}]:=Mod[{x c-v y d,x d+y c-u y d},p];
 conjugate[{x_,y_}]:=Mod[{x-u y,-y},p];norm[{x_,y_}]:=Mod[x^2-u x y+v y^2,p];trace[{x_,y_}]:=Mod[2 x-u y,p];
 inverse[x_]:=If[x==={0,0},Null,With[{r=Mod[inverseMod[norm[x],p] conjugate[x],p]},If[mul[x,r]=!={1,0},Throw[$Failed,polyFailure]];r]];
 power[x_,k_]:=Nest[mul[#,x]&,{1,0},k];
 product=mul[a,b];ca=conjugate[a];cb=conjugate[b];fa=power[a,p];fb=power[b,p];na=norm[a];nb=norm[b];np=norm[product];
 If[ca=!=fa||cb=!=fb||np!=Mod[na nb,p]||mul[a,ca]=!={na,0}||mul[b,cb]=!={nb,0},Throw[$Failed,polyFailure]];
 <|"modulus"->{v,u,1},"left"->a,"right"->b,"sum"->Mod[a+b,p],"product"->product,"leftConjugate"->ca,"rightConjugate"->cb,
 "leftFrobenius"->fa,"rightFrobenius"->fb,"traces"->{trace[a],trace[b]},"norms"->{na,nb,np},"leftInverse"->inverse[a],"rightInverse"->inverse[b]|>],polyFailure];
End[];EndPackage[];
