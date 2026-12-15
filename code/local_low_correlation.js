const RADIUS=500, RBOUND=255193;
const S=10n**18n,Z=[0n,0n],O=[S,S];
const f=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b), C=(a,b)=>-f(-a,b);
const I=(a,b=1)=>[f(BigInt(a)*S,BigInt(b)),C(BigInt(a)*S,BigInt(b))],add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b));
const mm=a=>[a.reduce((x,y)=>x<y?x:y),a.reduce((x,y)=>x>y?x:y)];
const mul=(a,b)=>{let [l,h]=mm(a.flatMap(x=>b.map(y=>x*y)));return [f(l,S),C(h,S)]};
const div=(a,b)=>{if(b[0]<=0n)throw Error('div');let l=[],h=[];for(let x of a)for(let y of b){l.push(f(x*S,y));h.push(C(x*S,y));}return [mm(l)[0],mm(h)[1]]};
const sqr=a=>mul(a,a), isq=n=>{let l=0n,h=n+1n;while(h-l>1n){let m=(l+h)/2n;if(m*m<=n)l=m;else h=m;}return l;},sqrt=a=>[isq(a[0]*S),isq(a[1]*S)+1n];
const err=[-100n,100n];
function exp(a){if(a[0]<-S||a[1]>S)throw Error('exp');let t=O,y=O;for(let n=1;n<=24;n++){t=div(mul(t,a),I(n));y=add(y,t);}return add(y,err);}
function log(a){let u=div(sub(a,O),add(a,O));if(u[0]<-3n*S/4n||u[1]>3n*S/4n)throw Error('log');let y=Z,t=u;for(let n=0;n<90;n++){y=add(y,div(t,I(2*n+1)));t=mul(t,sqr(u));}return add(mul(I(2),y),err);}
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
const low=grid(I(77,100),I(RBOUND,1000000),1024,true);
const t=I(767949,1000000),r=I(283805128,1000000000),s=I(154544,1000000),p=grid(t,r,1024,false),G=g(t,r,p)[0];
const q=add(O,mul(s,r)),z=div(s,q),d=sub(O,sqr(z)),ac=div(add(mul(half,pi),asin(z)),sqrt(d));
const j=sub(mul(a,log(q)),mul(y,log(div(mul(I(2),ac),pi))));
const jp=sub(div(mul(a,r),q),div(mul(y,div(add(div(O,ac),z),d)),sqr(q)));
const high=sub(G,add(j,mul(I(2),[abs(jp),abs(jp)])))[0];
if(div(mul(I(2),y),mul(pi,a))[1]>I(RBOUND,1000000)[0]|| I(RBOUND,1000000)[1]>=r[0]||low>=high)throw Error('failed');
console.log({lowUpper:low.toString(),highLower:high.toString(),scale:S.toString(),gap:(high-low).toString()});
