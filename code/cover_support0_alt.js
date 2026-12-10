"use strict";

const S=1n<<40n,Z=0n;
const fl=(x,y)=>{if(y<0n){x=-x;y=-y}let q=x/y;return x%y<0n?q-1n:q};
const ce=(x,y)=>-fl(-x,y);
const Q=(a,b=1n)=>[fl(BigInt(a)*S,BigInt(b)),ce(BigInt(a)*S,BigInt(b))];
const I=(x)=>[x,x], J=(l,h)=>[Q(l[0],l[1])[0],Q(h[0],h[1])[1]];
const L=a=>a[0], H=a=>a[1], add=(a,b)=>[L(a)+L(b),H(a)+H(b)],neg=a=>[-H(a),-L(a)],sub=(a,b)=>add(a,neg(b));
const min=xs=>xs.reduce((x,y)=>x<y?x:y), max=xs=>xs.reduce((x,y)=>x>y?x:y);
const mul=(a,b)=>{let c=[L(a)*L(b),L(a)*H(b),H(a)*L(b),H(a)*H(b)];return [fl(min(c),S),ce(max(c),S)]};
const div=(a,b)=>{if(L(b)<=0n)throw Error("div");return mul(a,[fl(S*S,H(b)),ce(S*S,L(b))])};
const o=Q(1),z=Q(0);
const c=(n,a)=>mul(Q(n),a);
const clamp=(x,l,h)=>[max([L(x),l]),min([H(x),h])];
const init=(rho,g)=>{
 let gh=mul(rho,g), D=add(o,c(4,gh));
 const b=div(c(4,g),D), vs=div(mul(g,sub(Q(5),c(28,gh))),D);
 const q=div(add(mul(g,sub(Q(29),c(76,gh))),sub(sub(Q(2),c(56,gh)),c(208,mul(gh,gh)))),c(5,D));
 return {a:o,b,c:g,q,vs};
};
const pay=(rho,x)=>{const {a,b,c:d}=x, ar=mul(rho,a),br=mul(rho,b),dr=mul(rho,d);
 return {
 v:x.vs??sub(c(3,b),c(7,d)),
 u:sub(mul(add(Q(7),c(2,dr)),a),c(3,d)),
 w:add(c(5,a),mul(sub(c(2,ar),Q(4)),b)),
 q:x.q
 };
};
const sqrtInt=n=>{if(n<=0n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2)),y=(x+n/x)/2n;while(y<x){x=y;y=(x+n/x)/2n}return x};
const sqrtI=a=>{const l=sqrtInt(max([0n,L(a)])*S),u=sqrtInt(max([0n,H(a)])*S);return [l,u*u===H(a)*S?u:u+1n]};
const rootHull=(rho,u,v,w)=>{
 const U=mul(rho,u),V=mul(rho,v),W=mul(rho,w);
 const pu=clamp(U,Z,Q(19,14)[1]),pv=clamp(V,Z,Q(4,7)[1]),pw=clamp(W,Q(-8,7)[0],Q(4)[1]);
 if([pu,pv,pw].some(x=>L(x)>H(x)))return null;
 const C=sub(sub(c(4,u),mul(sub(Q(12),pu),v)),c(4,w));
 const g=sub(sub(add(c(32,pu),c(3,pv)),Q(48)),c(27,pw));
 const k=mul(add(Q(12),c(7,pw)),rho);
 // W=4p0-(3-p0)p2, where p0/ρ≤7u/24 and p0≤1/2.
 const p20=div(sub(mul(Q(7,6),u),w),Q(5,2));
 let hi=H(mul(Q(5,4),p20));
 if(L(rho)>0n)hi=min([hi,H(div(Q(4,7),I(L(rho))))]);
 if(hi<0n)return null;
 const delta=sub(mul(g,g),c(4,mul(k,C)));
 if(H(delta)<0n)return null;
 const rr=sqrtI(delta), nplus=add(neg(g),rr), denom=c(2,k);
 const m0=C,m1=add(C,mul(I(hi),add(g,mul(k,I(hi)))));
 if(H(m0)<0n&&H(m1)<0n)return null;
 const whole=[0n,hi], cand=[];
 const list=(x)=>{let y=clamp(x,0n,hi);if(L(y)<=H(y))cand.push(y)};
 if(L(nplus)>H(mul(denom,I(hi)))){}else if(L(denom)>0n)list(div(nplus,denom));else list(whole);
 if(L(nplus)>0n)list(div(c(2,C),nplus));else if(L(denom)>0n)list(div(sub(neg(g),rr),denom));else list(whole);
 if(!cand.length)return null;
 return [min(cand.map(L)),max(cand.map(H))];

};
const advance=(rho,pay0)=>{
 const {v,u,w,q}=pay0;
 const r=rootHull(rho,u,v,w);if(!r)return null;
 const t=clamp(mul(rho,r),0n,H(Q(4,7)));
 if(L(t)>H(t))return null;
 const A=div(u,sub(Q(4),t)),B=div(add(v,c(4,r)),add(o,c(7,t)));
 const ap=clamp(mul(rho,A),0n,H(Q(1,2))),bp=clamp(mul(rho,B),0n,H(Q(4,7)));
 if(L(ap)>H(ap)||L(bp)>H(bp))return null;
 const da=sub(o,ap),db=sub(o,bp),dt=sub(o,t);
 const N=sub(add(sub(sub(c(3,r),c(2,A)),B),add(c(4,mul(A,bp)),c(3,mul(A,t)))),c(3,mul(mul(A,bp),t)));
 const qn=div(sub(q,N),mul(mul(da,db),dt));
 return {a:div(A,da),b:div(B,db),c:div(r,dt),q:qn};
};
const evalBox=(rho,g)=>{
 // Prior singleton gateway necessary a(8+21c+48c²)≥84c(1+c), divided by a.
 const C=mul(rho,g);
 if(H(sub(add(add(Q(8),c(21,C)),c(48,mul(C,C))),mul(c(84,g),add(o,C))))<0n)return {status:"gate"};
 let x=init(rho,g);
 for(let j=1;j<=6;j++){const p=pay(rho,x);
 if(L(mul(rho,p.u))>H(Q(7,3))||H(mul(rho,p.v))<L(Q(-6,5))||H(mul(rho,p.w))<L(Q(-8,7))||L(mul(rho,p.q))>H(Q(4)))return {status:"floors",j};
 if(j>=3 && (L(p.v)<=0n||L(p.q)<=0n||L(p.u)<=0n))return {status:"sign",j,p};
 const next=advance(rho,p);if(!next)return {status:"root",j};
 x=next;
 }
 return {status:"long",j:6};
};
const domain=[J([0,1],[57,280]),J([0,1],[1,9])];

let q=[[...domain,0]],n=0,stats={}, unresolved=[];
while(q.length&&n<60000){let [rho,g,k]=q.pop();let r=evalBox(rho,g);n++;stats[r.status+(r.j||0)]=(stats[r.status+(r.j||0)]||0)+1;
 if(["sign","long"].includes(r.status)){if(k>=26){unresolved.push({rho,g,k,r});if(unresolved.length>=5)break;continue;}
 let i=k%2,m=i?(L(g)+H(g))/2n:(L(rho)+H(rho))/2n;
 if(i)q.push([rho,[L(g),m],k+1],[rho,[m,H(g)],k+1]);else q.push([[L(rho),m],g,k+1],[[m,H(rho)],g,k+1]);
 }
}
if(q.length||unresolved.length)throw Error("certificate has unresolved boxes: "+q.length+" pending, "+unresolved.length+" depth-limited");
const leaves=Object.entries(stats).filter(([k])=>k.startsWith("gate")||k.startsWith("floors")||k.startsWith("root")).reduce((a,[k,v])=>a+v,0);
if(2*leaves!==n+1)throw Error("partition count mismatch");
console.log(JSON.stringify({arithmetic:"outward dyadic BigInt",denominatorPowerOfTwo:40,netDomain:["0<=rho<=57/280","0<=g<=1/9"],n,leaves,stats,open:q.length,unresolved:unresolved.length},null,2));