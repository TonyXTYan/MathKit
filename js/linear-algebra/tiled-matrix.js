// Deterministic bounded tiled dense product and fixed-tree/accurate scans.
const MIN=2**-450,MAX=2**450;
function scalar(x){if(!Number.isFinite(x)||Math.abs(x)>MAX||(x!==0&&Math.abs(x)<MIN))throw new RangeError('Outside safe product domain');return x===0?0:x;}
function count(x,l,h){if(!Number.isSafeInteger(x)||x<l||x>h)throw new RangeError('Invalid bounded dimension');return x;}
function vector(x,n){if(!(Array.isArray(x)||x instanceof Float64Array)||x.length!==n)throw new RangeError('Invalid vector shape');return Float64Array.from(x,scalar);}
function split(x){const t=134217729*x,h=t-(t-x);return [h,x-h];}
function product(a,b){const p=a*b,[ah,al]=split(a),[bh,bl]=split(b);return [p,al*bl-(((p-ah*bh)-al*bh)-ah*bl)];}
function accumulate(s,c,i,v){const t=s[i]+v;c[i]+=Math.abs(s[i])>=Math.abs(v)?(s[i]-t)+v:(v-t)+s[i];s[i]=t;}
function addExpansion(partials,v){let j=0;for(let y of partials){if(Math.abs(v)<Math.abs(y))[v,y]=[y,v];const h=v+y,l=y-(h-v);if(l!==0)partials[j++]=l;v=h;}partials.length=j;partials.push(v);}
function expansionValue(xs){let s=0,c=0;for(const x of xs){const t=s+x;c+=Math.abs(s)>=Math.abs(x)?(s-t)+x:(x-t)+s;s=t;}const v=s+c;return v===0?0:v;}
function exactDot(a,b,m,k,n,i,j){const e=[];for(let h=0;h<k;h++){const[p,q]=product(a[i*k+h],b[h*n+j]);addExpansion(e,p);addExpansion(e,q);}return expansionValue(e);}
export function tiledMatmul(a,b,m,k,n,tile=32){
 count(m,1,512);count(k,1,512);count(n,1,512);count(tile,1,64);
 const A=vector(a,m*k),B=vector(b,k*n),s=new Float64Array(m*n),c=new Float64Array(m*n),mass=new Float64Array(m*n);
 // All modes preserve increasing k order for each output cell.
 const ah=new Float64Array(A.length),al=new Float64Array(A.length),bh=new Float64Array(B.length),bl=new Float64Array(B.length);
 for(let i=0;i<A.length;i++){[ah[i],al[i]]=split(A[i]);}for(let i=0;i<B.length;i++){[bh[i],bl[i]]=split(B[i]);}
 for(let ii=0;ii<m;ii+=tile)for(let jj=0;jj<n;jj+=tile)for(let kk=0;kk<k;kk+=tile)
  for(let i=ii;i<Math.min(ii+tile,m);i++)for(let h=kk;h<Math.min(kk+tile,k);h++){
   const ai=i*k+h,av=A[ai],x=ah[ai],y=al[ai];
   for(let j=jj;j<Math.min(jj+tile,n);j++){
    const bi=h*n+j,o=i*n+j,p=av*B[bi],u=bh[bi],v=bl[bi],e=y*v-(((p-x*u)-y*u)-x*v);
    accumulate(s,c,o,p);accumulate(s,c,o,e);mass[o]+=Math.abs(p);
   }
  }
 let recovered=0;const values=Array.from(s,(v,o)=>{
   let x=v+c[o];if(mass[o]>0&&Math.abs(x)<=mass[o]*1e-8){x=exactDot(A,B,m,k,n,Math.floor(o/n),o%n);recovered++;}
   return x===0?0:x;
 });
 return {values,rows:m,cols:n,products:m*k*n,recovered,mode:'scalar',workers:1};
}
function input(x){if(!(Array.isArray(x)||x instanceof Float64Array))throw new RangeError('Expected vector');count(x.length,1,1048576);return vector(x,x.length);}
function tree(x){let length=1;while(length<x.length)length*=2;const v=new Float64Array(length);v.set(x);
 for(let step=1;step<length;step*=2)for(let j=2*step-1;j<length;j+=2*step)v[j]=v[j-step]+v[j];return v;
}
export function deterministicReduction(values){
 const x=input(values),v=tree(x),partials=[];let sequential=0;for(const t of x){sequential+=t;addExpansion(partials,t);}
 return {sequential:sequential===0?0:sequential,tree:v.at(-1)===0?0:v.at(-1),accurate:expansionValue(partials),treeAdds:v.length-1};
}
export function deterministicScan(values){
 const x=input(values),v=tree(x),length=v.length;v[length-1]=0;
 for(let step=length/2;step>=1;step/=2)for(let j=2*step-1;j<length;j+=2*step){
  const t=v[j-step];v[j-step]=v[j];v[j]=v[j]+t;
 }
 const partials=[],accurate=[],result=[];
 for(let i=0;i<x.length;i++){const t=v[i]+x[i];result.push(t===0?0:t);addExpansion(partials,x[i]);accurate.push(expansionValue(partials));}
 return {tree:result,accurate,treeAdds:2*(length-1)+x.length};
}
