const S=10n**18n,Z=[0n,0n],O=[S,S];
const f=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b), C=(a,b)=>-f(-a,b);
const I=(a,b=1)=>[f(BigInt(a)*S,BigInt(b)),C(BigInt(a)*S,BigInt(b))],add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b));
const mm=a=>[a.reduce((x,y)=>x<y?x:y),a.reduce((x,y)=>x>y?x:y)];
const mul=(a,b)=>{let [l,h]=mm(a.flatMap(x=>b.map(y=>x*y)));return [f(l,S),C(h,S)]};
const div=(a,b)=>{if(b[0]<=0n)throw Error('div');let l=[],h=[];for(let x of a)for(let y of b){l.push(f(x*S,y));h.push(C(x*S,y));}return [mm(l)[0],mm(h)[1]]};
const sqr=a=>mul(a,a), isq=n=>{let l=0n,h=n+1n;while(h-l>1n){let m=(l+h)/2n;if(m*m<=n)l=m;else h=m;}return l;},sqrt=a=>[isq(a[0]*S),isq(a[1]*S)+1n];
const err=[-100n,100n];
function smallexp(a){if(a[0]<-S||a[1]>S)throw Error('exp');let t=O,y=O;for(let n=1;n<=24;n++){t=div(mul(t,a),I(n));y=add(y,t);}return add(y,err);}
function exp(a){if(a[0]<-S||a[1]>S)return sqr(exp(div(a,I(2))));return smallexp(a);}
function smalllog(a){let u=div(sub(a,O),add(a,O));if(u[0]<-3n*S/4n||u[1]>3n*S/4n)throw Error('log');let y=Z,t=u;for(let n=0;n<90;n++){y=add(y,div(t,I(2*n+1)));t=mul(t,sqr(u));}return add(mul(I(2),y),err);}
function log(a){if(a[0]<S/4n)return sub(log(mul(I(2),a)),smalllog(I(2)));if(a[1]>2n*S)return add(log(div(a,I(2))),smalllog(I(2)));return smalllog(a);}
const pi=[3141592653589793238n,3141592653589793239n],twoPi=mul(I(2),pi),root=sqrt(twoPi),half=I(1,2);
function Phi(a){let t=a,y=Z;for(let n=0;n<40;n++){y=add(y,div(t,I(2*n+1)));t=div(neg(mul(t,sqr(a))),I(2*(n+1)));}return add(half,add(div(y,root),err));}
function asin(x){let y=Z,t=x;for(let n=0;n<90;n++){y=add(y,div(t,I(2*n+1)));t=mul(mul(t,sqr(x)),I(2*n+1,2*n+2));}return add(y,err);}

const two=I(2),halfpi=mul(half,pi);
const abs=a=>a[1]>-a[0]?a[1]:-a[0],upAbs=a=>[abs(a),abs(a)];
function pow(a,n){let q=O;for(let i=0;i<n;i++)q=mul(q,a);return q;}
function angle(r){return sub(halfpi,mul(two,asin(sqrt(mul(half,sub(O,r))))));}
function trig(t){let ss=t,cc=O,s=t,c=O,z=neg(sqr(t));
for(let i=1;i<=18;i++){ss=div(mul(ss,z),I((2*i)*(2*i+1)));cc=div(mul(cc,z),I((2*i-1)*(2*i)));s=add(s,ss);c=add(c,cc);}return [add(s,err),add(c,err)];}
function P2(r,t){if(r[1]===0n)return sqr(Phi(t));let A=angle(r),L=12,M=14,h=div(A,I(2*L)),v=Z,t2=neg(sqr(t));const hh=sqr(h),err0=div(pow(mul(I(4),h),M+1),sub(O,mul(I(4),h)));
for(let i=0;i<L;i++){let theta=mul(h,I(2*i+1)),[sn,cs]=trig(theta),S0=[sn,cs,neg(sn),neg(cs)],d=[add(O,sn)],inv=[],F=[],E=[],f=O;
for(let j=1;j<=M;j++){f=mul(f,I(j));d.push(div(S0[j%4],f));}
inv.push(div(O,d[0]));for(let j=1;j<=M;j++){let s=Z;for(let k=1;k<=j;k++)s=add(s,mul(d[k],inv[j-k]));inv.push(neg(div(s,d[0])));}
for(let j=0;j<=M;j++)F.push(mul(t2,inv[j]));
E.push(exp(F[0]));for(let j=1;j<=M;j++){let s=Z;for(let k=1;k<=j;k++)s=add(s,mul(I(k),mul(F[k],E[j-k])));E.push(div(s,I(j)));}
let y=E[0],hpow=O;for(let j=2;j<=M;j+=2){hpow=mul(hpow,hh);y=add(y,div(mul(E[j],hpow),I(j+1)));}v=add(v,mul(mul(two,h),y));}
v=add(v,mul(A,[-err0[1],err0[1]]));return add(sqr(Phi(t)),div(v,twoPi));}

const a=I(3275115,10000000),x=I(1312141,10000000),w=add(sub(O,mul(two,a)),x),r=I(283805135,1000000000),t=I(767949123,1000000000),s=I(154544338,1000000000);
const P=P2(r,t),rhoE=sub(O,sqr(r)),b=sqrt(div(sub(O,r),add(O,r))),pts=Phi(mul(b,t)),quat=add(neg(mul(half,log(rhoE))),div(mul(r,sqr(t)),add(O,r)));
const G=add(add(neg(mul(a,sqr(t))),mul(x,quat)),add(mul(mul(two,sub(a,x)),log(pts)),mul(w,log(P))));
function dual(s){let q=add(O,mul(s,r)),v=div(s,q),D=sub(O,sqr(v)),ac=div(add(halfpi,angle(v)),sqrt(D)),Lp=div(add(div(O,ac),v),D);return [sub(mul(a,log(q)),mul(x,log(div(mul(two,ac),pi)))),sub(div(mul(a,r),q),div(mul(x,Lp),sqr(q)))];}
const d=dual(s);if(dual(I(154,1000))[1][0]<=0n||dual(I(155,1000))[1][1]>=0n)throw Error('tilt bracket');
const J=add(d[0],mul(I(1,1000),upAbs(d[1]))),c=[x,sub(a,x),sub(a,x),w].reduce((t,z)=>sub(t,mul(z,log(z))),Z);
const LB=mul(two,add(sub(c,mul(mul(two,a),log(two))),sub(G,J)));
const h=I(7,10),tc=div(O,mul(h,root)),RH=add(Phi(tc),mul(h,exp(neg(mul(half,sqr(tc))))));
const TH=add(O,mul(I(3,2),exp(I(-9,2))));
const target=exp(I(571578,2000000));
if(LB[0]<=I(571578,1000000)[1]||RH[1]>=target[0]||TH[1]>=target[0])throw Error('margin');
console.log(JSON.stringify({LB:LB.map(String),rhoTail:RH.map(String),tTail:TH.map(String),target:target.map(String)}));

