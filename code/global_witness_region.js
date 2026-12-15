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
const pi=[3141592653589793238n,3141592653589793239n],twoPi=mul(I(2),pi),root=sqrt(twoPi),half=I(1,2);
function Phi(a){let t=a,y=Z;for(let n=0;n<40;n++){y=add(y,div(t,I(2*n+1)));t=div(neg(mul(t,sqr(a))),I(2*(n+1)));}return add(half,add(div(y,root),err));}
function asin(x){let y=Z,t=x;for(let n=0;n<90;n++){y=add(y,div(t,I(2*n+1)));t=mul(mul(t,sqr(x)),I(2*n+1,2*n+2));}return add(y,err);}

const two=I(2),halfpi=mul(half,pi);
const hull=(a,b)=>[a[0],b[1]];
function angle(r){return sub(halfpi,mul(two,asin(sqrt(mul(half,sub(O,r))))));}

const r=hull(I(28,100),I(288,1000)),t=hull(I(764,1000),I(772,1000));
function quantities(v){const E=sub(O,sqr(r)),R=add(O,r),b=sqrt(div(sub(O,r),R)),q=sub(O,mul(v,r)),ac=div(add(halfpi,angle(v)),sqrt(sub(O,sqr(v)))),lp=div(add(div(O,ac),v),sub(O,sqr(v)));
const M=mul(exp(neg(mul(half,sqr(t)))),mul(Phi(mul(b,t)),sqrt(q))),C=div(mul(exp(div(neg(sqr(t)),R)),mul(q,ac)),mul(twoPi,sqrt(E))),D=add(neg(div(mul(M,r),mul(two,q))),mul(C,sub(lp,div(r,q))));return [M,C,D];}
const a0=quantities(Z),a1=quantities(I(3,10)),z=quantities(hull(Z,I(3,10))),minP=sqr(Phi(t));
if(a0[2][1]>=0n||a1[2][0]<=0n||z[1][1]>=minP[0])throw Error('witness condition');
console.log(JSON.stringify({dv0:a0[2].map(String),dv03:a1[2].map(String),overlapWeight:z[1].map(String),p2lower:minP.map(String)}));

