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
function phi(a){return div(exp(neg(mul(half,sqr(a)))),root);}
function Phi(a){let t=a,y=Z;for(let n=0;n<40;n++){y=add(y,div(t,I(2*n+1)));t=div(neg(mul(t,sqr(a))),I(2*(n+1)));}return add(half,add(div(y,root),err));}
function asin(x){let y=Z,t=x;for(let n=0;n<90;n++){y=add(y,div(t,I(2*n+1)));t=mul(mul(t,sqr(x)),I(2*n+1,2*n+2));}return add(y,err);}

const two=I(2),halfpi=mul(half,pi);
const hull=(a,b)=>[a[0],b[1]],abs=a=>a[1]>-a[0]?a[1]:-a[0],upAbs=a=>[abs(a),abs(a)];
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
function Wdata(r,t,v){const E=sub(O,sqr(r)),R=add(O,r),b=sqrt(div(sub(O,r),R)),bt=mul(b,t),Pt=Phi(bt),pr=div(exp(div(neg(sqr(t)),R)),mul(twoPi,sqrt(E))),pt=mul(two,mul(phi(t),Pt));
 const q=sub(O,mul(v,r)),A=mul(exp(neg(mul(half,sqr(t)))),sqrt(q)),B=div(mul(exp(div(neg(sqr(t)),R)),mul(q,div(add(halfpi,angle(v)),sqrt(sub(O,sqr(v)))))),mul(twoPi,sqrt(E))),W1=mul(A,Pt);
const dr=add(pr,add(sub(neg(div(mul(W1,v),mul(two,q))),div(mul(A,mul(phi(bt),bt)),E)),mul(B,add(sub(div(sqr(t),sqr(R)),div(v,q)),div(r,E)))));
const dt=add(pt,add(sub(mul(A,mul(phi(bt),b)),mul(t,W1)),neg(div(mul(two,mul(t,B)),R))));
return [add(W1,B),dr,dt];}
function floatP(t){let x=1/(1+.2316419*Math.abs(t)),q=x*(.31938153+x*(-.356563782+x*(1.781477937+x*(-1.821255978+x*1.330274429))));return 1-q*Math.exp(-t*t/2)/Math.sqrt(2*Math.PI);}
function vchoose(r,t){let A=Math.exp(-t*t/2)*floatP(t*Math.sqrt((1-r)/(1+r))),B=Math.exp(-t*t/(1+r))/(4*Math.sqrt(1-r*r)),l=0,h=.99999;for(let i=0;i<32;i++){let v=(l+h)/2,q=1-v*r,ac=Math.acos(-v)/Math.sqrt(1-v*v),lp=(1/ac+v)/(1-v*v),d=-A*r/(2*Math.sqrt(q))+B*(2/Math.PI)*ac*(q*lp-r);if(d<0)l=v;else h=v;}return I(Math.floor((l+h)*5e5),1000000);}
const target=exp(I(571578,2000000))[0], block=[2800,2880,7640,7720],unit=10000; // exp(.571578/2) from below
let stk=[];
for(let yi=0;yi<30000;yi+=2500)for(let xi=0;xi<9800;xi+=700)stk.push([xi,Math.min(xi+700,9800),yi,Math.min(yi+2500,30000),0]);
let stats={tested:0,passed:0,local:0,unresolved:0},remaining=[],worst=-S;
function inLocal(a,b,c,d){return a>=block[0]&&b<=block[1]&&c>=block[2]&&d<=block[3];}
while(stk.length){let [a,b,c,d,depth]=stk.pop();stats.tested++;if(inLocal(a,b,c,d)){stats.local++;continue;}
let r=hull(I(a,unit),I(b,unit)),t=hull(I(c,unit),I(d,unit)),R=I(a+b,2*unit),T=I(c+d,2*unit),v=vchoose((a+b)/(2*unit),(c+d)/(2*unit));
let C=Wdata(R,T,v),G=Wdata(r,t,v),p=P2(R,T),w=add(add(C[0],p),add(mul(upAbs(G[1]),I(b-a,2*unit)),mul(upAbs(G[2]),I(d-c,2*unit))));
if(w[1]<target){stats.passed++;if(w[1]>worst)worst=w[1];continue;}
if(depth>=15||b-a<=1&&d-c<=1){stats.unresolved++;remaining.push([a,b,c,d,String(w[1])]);continue;}
let j=Math.floor((a+b)/2),k=Math.floor((c+d)/2);
if(b-a>1&&(d-c<=1||b-a>=d-c)){stk.push([a,j,c,d,depth+1],[j,b,c,d,depth+1]);}else{stk.push([a,b,c,k,depth+1],[a,b,k,d,depth+1]);}}
console.log(JSON.stringify({stats,remaining:remaining.slice(0,30),worst:String(worst),target:String(target),block}));

