const RADIUS=25, RBOUND=255193;
const S=10n**18n,Z=[0n,0n],O=[S,S];
const f=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b), C=(a,b)=>-f(-a,b);
const I=(a,b=1)=>[f(BigInt(a)*S,BigInt(b)),C(BigInt(a)*S,BigInt(b))],add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b));
const mm=a=>[a.reduce((x,y)=>x<y?x:y),a.reduce((x,y)=>x>y?x:y)];
const mul=(a,b)=>{let [l,h]=mm(a.flatMap(x=>b.map(y=>x*y)));return [f(l,S),C(h,S)]};
const div=(a,b)=>{if(b[0]<=0n)throw Error('div');let l=[],h=[];for(let x of a)for(let y of b){l.push(f(x*S,y));h.push(C(x*S,y));}return [mm(l)[0],mm(h)[1]]};
const sqr=a=>mul(a,a), isq=n=>{let l=0n,h=n+1n;while(h-l>1n){let m=(l+h)/2n;if(m*m<=n)l=m;else h=m;}return l;},sqrt=a=>[isq(a[0]*S),isq(a[1]*S)+1n];
const err=[-100n,100n];
function exp(a){if(a[0]<-S||a[1]>S)throw Error('exp');let t=O,y=O;for(let n=1;n<=24;n++){t=div(mul(t,a),I(n));y=add(y,t);}return add(y,err);}
function smalllog(a){let u=div(sub(a,O),add(a,O));if(u[0]<-3n*S/4n||u[1]>3n*S/4n)throw Error('log');let y=Z,t=u;for(let n=0;n<90;n++){y=add(y,div(t,I(2*n+1)));t=mul(t,sqr(u));}return add(mul(I(2),y),err);}
function log(a){if(a[0]<S/4n)return sub(log(mul(I(2),a)),smalllog(I(2)));return smalllog(a);}
const pi=[3141592653589793238n,3141592653589793239n],twoPi=mul(I(2),pi),root=sqrt(twoPi),half=I(1,2);
function phi(a){return div(exp(neg(mul(half,sqr(a)))),root);}
function Phi(a){let t=a,y=Z;for(let n=0;n<20;n++){y=add(y,div(t,I(2*n+1)));t=div(neg(mul(t,sqr(a))),I(2*(n+1)));}return add(half,add(div(y,root),err));}
function asin(x){let y=Z,t=x;for(let n=0;n<25;n++){y=add(y,div(t,I(2*n+1)));t=mul(mul(t,sqr(x)),I(2*n+1,2*n+2));}return add(y,err);}
const vary=(n,d)=>[I(n-d,10000000)[0],I(n+d,10000000)[1]];
const a=vary(3275115,RADIUS),x=vary(1312141,RADIUS),y=vary(1312141,RADIUS),w=add(sub(O,mul(I(2),a)),x);
const abs=a=>mm([a[0]<0n?-a[0]:a[0],a[1]<0n?-a[1]:a[1]])[1];
function deriv(t,r){return div(exp(div(neg(sqr(t)),add(O,r))),mul(twoPi,sqrt(sub(O,sqr(r)))));}
function g(t,r,p){let b=sqrt(div(sub(O,r),add(O,r))),bt=mul(b,t),P=Phi(bt);
 let val=add(add(neg(mul(a,sqr(t))),mul(x,add(neg(mul(half,log(sub(O,sqr(r))))),div(mul(r,sqr(t)),add(O,r))))),add(mul(mul(I(2),sub(a,x)),log(P)),mul(w,log(p))));
 let d=add(add(neg(mul(I(2),mul(a,t))),div(mul(I(2),mul(x,mul(r,t))),add(O,r))),add(mul(mul(I(2),sub(a,x)),div(mul(b,phi(bt)),P)),mul(w,div(mul(I(2),mul(phi(t),P)),p))));
 return [val,d];}
function grid(t,R,N,upper){let p=sqr(Phi(t)),d=div(R,I(N)),best=null;
for(let i=0;i<N;i++){let lo=mul(d,I(i)),hi=mul(d,I(i+1)),r=[lo[0],hi[1]],q=add(p,mul(d,deriv(t,r)));
 if(upper){let [v,v1]=g(t,r,[p[0],q[1]]),m=abs(v1),u=add(v,div(sqr([m,m]),mul(I(2),a)));if(best===null||u[1]>best)best=u[1];}
 p=q;
}return upper?best:p;}

const size=6; const vec=fn=>Array.from({length:size},(_,i)=>fn(i));
function jet(v,k=-1){return [v,vec(i=>i===k?O:Z),vec(()=>vec(()=>Z))];}
const ja=(a,b)=>[add(a[0],b[0]),vec(i=>add(a[1][i],b[1][i])),vec(i=>vec(j=>add(a[2][i][j],b[2][i][j])))];
function fun(a,v,d,e){return [v,vec(i=>mul(d,a[1][i])),vec(i=>vec(j=>add(mul(d,a[2][i][j]),mul(e,mul(a[1][i],a[1][j])))))];}
const jm=(a,b)=>[mul(a[0],b[0]),vec(i=>add(mul(a[1][i],b[0]),mul(a[0],b[1][i]))),vec(i=>vec(j=>add(add(mul(a[2][i][j],b[0]),mul(a[0],b[2][i][j])),add(mul(a[1][i],b[1][j]),mul(a[1][j],b[1][i])))))];
const J=(a,b=1)=>jet(I(a,b)),jn=a=>jm(J(-1),a),js=(a,b)=>ja(a,jn(b));
function ji(a){let v=div(O,a[0]);return fun(a,v,neg(sqr(v)),mul(I(2),mul(sqr(v),v)));}
const jd=(a,b)=>jm(a,ji(b));
function jl(a){let d=div(O,a[0]);return fun(a,log(a[0]),d,neg(sqr(d)));}
function jroot(a){let q=sqrt(a[0]),d=div(half,q);return fun(a,q,d,neg(div(d,mul(I(2),a[0]))));}
function jasin(a){let q=sub(O,sqr(a[0])),d=div(O,sqrt(q));return fun(a,asin(a[0]),d,div(mul(d,a[0]),q));}
function jPhi(a){let d=phi(a[0]);return fun(a,Phi(a[0]),d,neg(mul(a[0],d)));}
function jp2(R,T,p){let r=R[0],t=T[0],b=sqrt(div(sub(O,r),add(O,r))),bt=mul(b,t),A=Phi(bt),ph=phi(t),phbt=phi(bt),pr=deriv(t,r),pt=mul(I(2),mul(ph,A)),dt=neg(div(mul(I(2),mul(t,pr)),add(O,r))),rr=mul(pr,add(div(sqr(t),sqr(add(O,r))),div(r,sub(O,sqr(r))))),tt=mul(I(2),mul(ph,sub(mul(b,phbt),mul(t,A))));return [p,vec(i=>i===0?pr:i===1?pt:Z),vec(i=>vec(j=>i===0&&j===0?rr:i===1&&j===1?tt:i+j===1?dt:Z))];}
function GJ(r,t,p){const R=jet(r,0),T=jet(t,1),TT=jm(T,T),B=jroot(jd(js(J(1),R),ja(J(1),R)));
return ja(ja(jm(jn(jet(a,3)),TT),jm(jet(x,4),ja(jn(jm(J(1,2),jl(js(J(1),jm(R,R))))),jd(jm(R,TT),ja(J(1),R))))),ja(jm(jm(J(2),js(jet(a,3),jet(x,4))),jl(jPhi(jm(T,B)))),jm(ja(js(J(1),jm(J(2),jet(a,3))),jet(x,4)),jl(jp2(R,T,p)))));}
function jDual(r,s){let R=jet(r,0),A=jet(s,2),q=ja(J(1),jm(A,R)),z=jd(A,q),ac=jd(ja(jet(mul(half,pi)),jasin(z)),jroot(js(J(1),jm(z,z))));return js(jm(jet(a,3),jl(q)),jm(jet(y,5),jl(jm(jet(div(I(2),pi)),ac))));}
function hull(a,b){return [a[0],b[1]];}
function pbound(t,r){let v=sqr(Phi(t)),q=div(r,I(256));for(let i=0;i<256;i++)v=add(v,mul(q,deriv(t,hull(mul(q,I(i)),mul(q,I(i+1))))));return v;}

const nd=(a,b)=>neg(div(a,neg(b)));
const Sch=(H,k,sign)=>vec(i=>vec(j=>i===k||j===k?Z:sub(H[i][j],(sign>0?div:nd)(mul(H[i][k],H[k][j]),H[k][k]))));
function prof(r,t,s,p){const G=GJ(r,t,p)[2],D=jDual(r,s)[2];return Sch(Sch(Sch(vec(i=>vec(j=>sub(G[i][j],D[i][j]))),2,1),1,-1),0,-1);}
function entropy(x,ind){let A=jet(a,3),X=jet(x,ind),P=js(A,X),W=ja(js(J(1),jm(J(2),A)),X),L=z=>jm(z,jl(z));return jn(ja(ja(L(X),jm(J(2),L(P))),L(W)));}
const T=hull(I(7677,10000),I(7682,10000)),B=vec(()=>vec(()=>null));
for(let i=2830;i<2850;i++){let r=hull(I(i,10000),I(i+1,10000)),p=pbound(T,r);for(let j=148;j<163;j++){let s=hull(I(j,1000),I(j+1,1000)),H=prof(r,T,s,p);for(let k=3;k<6;k++)for(let l=3;l<6;l++){let b=B[k][l],z=H[k][l];B[k][l]=b?[mm([b[0],z[0]])[0],mm([b[1],z[1]])[1]]:z;}}}
const E=ja(entropy(x,4),entropy(y,5))[2],m=[3,5,4];
const H=m.map((_,i)=>m.map((_,j)=>add(E[i+3][j+3],add(B[i+3][j+3],B[m[i]][m[j]]))));
console.log(H.map(a=>a.map(b=>b.map(String))));

for(let i=2830;i<2850;i++){let R=hull(I(i,10000),I(i+1,10000)),tl=I(7677,10000),th=I(7682,10000);
if(GJ(R,tl,pbound(tl,R))[1][1][0]<=0n||GJ(R,th,pbound(th,R))[1][1][1]>=0n||jDual(R,I(148,1000))[1][2][0]<=0n||jDual(R,I(163,1000))[1][2][1]>=0n)throw Error('narrow t/s bracket');}
for(let v of [2830,2850]){let r=I(v,10000),g=GJ(r,T,pbound(T,r)),l=null,u=null;for(let j=1480;j<=1630;j++){let z=I(j,10000),d=jDual(r,z)[1][2];if(d[0]>0n)l=z;if(u===null&&d[1]<0n)u=z;}let R=sub(g[1][0],jDual(r,hull(l,u))[1][0]);if(v===2830?R[0]<=0n:R[1]>=0n)throw Error('narrow rho bracket');console.log(R.map(String));}

