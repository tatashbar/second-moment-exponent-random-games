const RADIUS=25, RBOUND=255063;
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
function log(a){if(a[0]<S/4n)return sub(log(mul(I(2),a)),smalllog(I(2)));if(a[1]>2n*S)return add(log(div(a,I(2))),smalllog(I(2)));return smalllog(a);}
const pi=[3141592653589793238n,3141592653589793239n],twoPi=mul(I(2),pi),root=sqrt(twoPi),half=I(1,2);
function phi(a){return div(exp(neg(mul(half,sqr(a)))),root);}
function Phi(a){let t=a,y=Z;for(let n=0;n<20;n++){y=add(y,div(t,I(2*n+1)));t=div(neg(mul(t,sqr(a))),I(2*(n+1)));}return add(half,add(div(y,root),err));}
function asin(x){let y=Z,t=x;for(let n=0;n<90;n++){y=add(y,div(t,I(2*n+1)));t=mul(mul(t,sqr(x)),I(2*n+1,2*n+2));}return add(y,err);}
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

function dual(r,s){if(s[0]<0n||mul(s,sub(O,r))[1]>=S)throw Error('inadmissible dual');let q=add(O,mul(s,r)),z=div(s,q),d=sub(O,sqr(z)),ac=div(sub(pi,mul(I(2),asin(sqrt(mul(half,sub(O,z)))))),sqrt(d));return sub(mul(a,log(q)),mul(y,log(div(mul(I(2),ac),pi))));}
function choose(r){let lo=0,hi=.999/(1-r);for(let i=0;i<35;i++){let s=(lo+hi)/2,q=1+s*r,z=s/q,ac=Math.acos(-z)/Math.sqrt(1-z*z),d=.3275115*r/q-.1312141*(1/ac+z)/(1-z*z)/(q*q);if(d>0)lo=s;else hi=s;}return I(Math.floor((lo+hi)*5e5),1000000);}
const t=I(77,100),base=sqr(Phi(t));
const T0=I(767949,1000000),r0=I(283805128,1000000000),s0=I(154544,1000000),G0=g(T0,r0,grid(T0,r0,2048,false))[0],q0=add(O,mul(s0,r0)),z0=div(s0,q0),d0=sub(O,sqr(z0)),ac0=div(add(mul(half,pi),asin(z0)),sqrt(d0));
const j0=dual(r0,s0),jp=sub(div(mul(a,r0),q0),div(mul(y,div(add(div(O,ac0),z0),d0)),sqr(q0)));
const H=sub(G0,add(j0,mul(I(2),[abs(jp),abs(jp)])))[0];
let last=0,p=base,worst=[-2n*S,-2n*S],fails=[];
const N=20000;
for(let i=0;i<19980;i++){const lo=I(i,N),hi=I(i+1,N),r=[lo[0],hi[1]],q=add(p,mul(I(1,N),deriv(t,r)));
 if((i+1)*1000000>=255050*N&&(i+1)*100<=28*N||i*100>=29*N){
  let [v,d]=g(t,r,[p[0],q[1]]),m=abs(d),u=sub(add(v,div(sqr([m,m]),mul(I(2),a))),dual(r,choose((i+.5)/N)));
  if(u[1]>=H)fails.push(i);let k=i*100<28*N?0:1;if(u[1]>worst[k])worst[k]=u[1];
 }p=q;last=i+1;
}
console.log({H:String(H),worst:worst.map(String),fails:fails.length,first:fails.slice(0,10),end:fails.slice(-10),last});if(fails.some(i=>i<5530||i>=5830)||last!==19980||div(mul(I(2),y),mul(pi,a))[0]<=I(255,1000)[1])throw Error('coverage');
const tail=add(neg(mul(I(6),sub(a,mul(half,add(x,y))))),mul(I(7,10),add(a,y)));if(tail[1]>=H)throw Error('tail');

