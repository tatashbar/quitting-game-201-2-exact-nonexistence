"""Exclusion of two dates with support {0,2,3} (mask 13) followed by support {1,3} (mask 10); 117 boxes, exact rational intervals."""
from fractions import Fraction as F
from collections import Counter
from hashlib import sha256
import json
R0=[[1,-1,4,0],[0,1,4,-1],[5,-3,-2,1],[-1,0,1,2],[2,2,-3,1],[-1,0,-2,1],
    [3,4,-1,-1],[4,4,-2,1],[-3,5,0,5],[-1,-1,3,2],[5,4,0,-3],[5,3,1,-2],
    [5,5,-2,3],[-2,-3,5,-2],[1,-3,-1,3]]
def compact(x):return json.dumps(x,separators=(',',':'),ensure_ascii=False)
assert sha256(compact(R0).encode()).hexdigest()=='ae85330f6e2399ecd1bb66c3a4061008aa524fb54380fb2d884c737012ebb153'
R=[[0]*4]+[[x-1 for x in a] for a in R0] # Absorption sentinel, never-quit value normalized separately.
def var(i):
    e=[0]*4;e[i]=1
    return {tuple(e):1}
def k(x):return {(0,0,0,0):x} if x else {}
def add(*terms):
    r=Counter()
    for q in terms:r.update(q)
    return {s:c for s,c in r.items() if c}
def sc(c,p):return {s:c*v for s,v in p.items() if c*v}
def mul(*terms):
    r=k(1)
    for Q in terms:
        q=Counter()
        for x,v in r.items():
            for y,w in Q.items():q[tuple(a+b for a,b in zip(x,y))]+=v*w
        r={s:c for s,c in q.items() if c}
    return r
def mon(s):return tuple(int(bool(s&(1<<j))) for j in range(4))
def H(m,i):return {mon(s):R[s|(1<<i)][i]-R[s][i] for s in range(16)
                   if not s&~(m&~(1<<i)) and R[s|(1<<i)][i]!=R[s][i]}
def Q(m,i): # polynomial in raw probabilities, normalized Quit.
    O=m&~(1<<i); out=Counter()
    for s in range(16):
        if s&~O:continue
        v=R[s|(1<<i)][i]
        for t in range(16):
            if not t&~(O^s):out[mon(s|t)]+=(-1)**t.bit_count()*v
    return {s:c for s,c in out.items() if c}
def absorbed(m,c):
    return {mon(s):sum(x*y for x,y in zip(c,R[s])) for s in range(1,16)
            if not s&~m and sum(x*y for x,y in zip(c,R[s]))}
a,f,g,h=map(var,range(4)); one=k(1)
assert H(13,0)==add(sc(3,g),sc(-7,h))
assert H(13,1)==add(sc(-2,a),sc(2,mul(a,g)),sc(-5,h),sc(-1,mul(a,h)),sc(-6,mul(g,h)),sc(-8,mul(a,g,h)))
assert H(13,2)==add(sc(-7,a),sc(3,h),sc(-2,mul(a,h)))
assert H(13,3)==add(sc(5,a),sc(-4,g),sc(2,mul(a,g)))
assert absorbed(13,(0,1,0,0))==add(sc(-2,a),sc(-1,g),sc(3,h),mul(a,g),sc(4,mul(a,h)),sc(2,mul(g,h)),sc(4,mul(a,g,h)))
assert Q(13,0)==add(g,sc(-4,h),sc(7,mul(g,h)))
assert Q(13,2)==add(sc(-4,a),mul(a,h))
assert Q(13,3)==add(sc(4,a),sc(-3,g),mul(a,g))
assert Q(10,0)==add(sc(4,f),sc(-4,h),sc(4,mul(f,h)))
assert Q(10,1)==sc(-2,h) and Q(10,2)==add(sc(-3,f),sc(7,mul(f,h)))
assert Q(10,3)==f
# Notation x=a_placeholder, W=f_placeholder, g_prev=g,
# U=h_placeholder. Substitute H0,H3 into previous active2 equation.
x,w,G,U=a,f,g,h
lhs=add(mul(add(k(49),sc(6,G),sc(-2,x)),add(w,sc(4,G))),
        sc(-3,mul(add(sc(3,G),sc(-1,x)),add(k(5),sc(2,G)))),
        sc(-7,mul(U,add(k(5),sc(2,G)))))
rhs=add(sc(6,mul(G,G)),mul(add(k(151),sc(-2,x),sc(6,w),sc(-14,U)),G),
        mul(add(k(49),sc(-2,x)),w),sc(15,x),sc(-35,U))
assert lhs==rhs
assert F(3,4)/(7-3*F(5,7))==F(21,136)<F(1,6)
assert (8+3*F(5,7))/(12-6*F(1,6))==F(71,77)
assert (7-3*F(5,7))/3==F(34,21)
class I:
    def __init__(self,a,b=None):
        self.a=F(a);self.b=F(a if b is None else b);assert self.a<=self.b
    @staticmethod
    def cast(x):return x if isinstance(x,I) else I(x)
    def __add__(self,y):
        y=I.cast(y);return I(self.a+y.a,self.b+y.b)
    __radd__=__add__
    def __neg__(self):return I(-self.b,-self.a)
    def __sub__(self,y):return self+-I.cast(y)
    def __rsub__(self,y):return I.cast(y)+-self
    def __mul__(self,y):
        y=I.cast(y);v=[x*z for x in (self.a,self.b) for z in (y.a,y.b)];return I(min(v),max(v))
    __rmul__=__mul__
    def __truediv__(self,y):
        y=I.cast(y);assert y.a*y.b>0;return self*I(1/y.b,1/y.a)
    def __rtruediv__(self,y):return I.cast(y)/self
    def contains(self,x):return self.a<=x<=self.b

import sys,json
bounds=[(F(0),F(21,136)),(F(0),F(71,77)),(F(0),F(5,7))]
def cert(B):
  t,b,c=[I(x,y) for x,y in B]
  xo=3*b-7*c
  wo=5-(4-2*t)*b
  uo=7-(3-2*t)*c
  if wo.b<F(34,21) or (t*wo).a>F(1,4) or (xo+wo).b<=0:return 'basic'
  # Actual W <=1/4 and wbar>=34/21 keep these denominators positive; intersect necessary range.
  W=I(max(F(0),(t*wo).a),min(F(1,4),(t*wo).b))
  wo=I(max(F(34,21),wo.a),wo.b)
  zbar=(wo-xo/4)/(1-W)
  if (t*zbar).a>F(2,7):return 'zcap'
  if (uo-(3-7*t*zbar)*wo).a>0:return 'target2'
  Z=(2*(1-t*b)+(5+t+6*t*b+8*t*t*b)*c)/2
  if (zbar-Z).a>0:return 'target1'
  x=(b-4*c+4*t*b*c)/((1+t*b)*(1+t*c))
  U=(4+3*t*c)/((1+t)*(1+t*c))
  w=(4-(3-2*t)*b)/((1+t)*(1+t*b))
  if w.b<=0:return 'earlierW'
  w=I(max(F(0),w.a),w.b)
  den=151-2*t*x+6*t*w-14*t*U
  if den.a<=0:return None
  N=35*U-(49-2*t*x)*w-15*x
  if N.b<=0:return 'negative_root'
  up=(N/den).b
  B=I(0,up)
  A=(w+4*B)/(5+2*t*B)
  H=(3*B-x)/7
  if min(A.b,H.b)<=0:return 'nonphysical'
  prior=2*A.b+(5+(t*A).b+6*(t*B).b+8*(t*t*A*B).b)*H.b
  B1=-2-b+3*c+t*b+4*t*c+2*t*b*c+4*t*t*b*c
  now=(2*zbar-B1)/((1+t)*(1+t*b)*(1+t*c))
  if now.a>prior:return 'inactive1'
  return None
visits=1000  # deterministic fixed cap; certificate needs only 117 nodes
stack=[('',bounds)]
N=0; depth=0; count=Counter(); frontier=[]
while stack and N<visits:
  path,box=stack.pop();N+=1; d=len(path); depth=max(depth,d)
  tag=cert(box)
  if tag:count[tag]+=1;continue
  if d>=48:
   frontier.append((path,box));continue
  i=d%3
  a,b=box[i];m=(a+b)/2
  for k,B in [(1,(m,b)),(0,(a,m))]:
    u=box.copy();u[i]=B
    stack.append((path+str(k),u))
assert not frontier and not stack and N==117 and depth==12
assert dict(count)=={'inactive1':25,'target2':20,'basic':9,'target1':4,'zcap':1}
print(compact({'status':'PASS: complete cover by boxes with rational endpoints (positive radial coordinates). No box left.',
               'scope':'Two dates with support {0,2,3} (mask 13) followed by a date with support {1,3} (mask 10).',
               'source_table_sha256':'ae85330f6e2399ecd1bb66c3a4061008aa524fb54380fb2d884c737012ebb153',
               'normalization_box':{ 'terminal_a':['0','21/136'],'terminal_g_over_a':['0','71/77'],
                                    'terminal_h_over_a':['0','5/7']},
               'visits':N,'max_depth':depth,'exact_leaf_counts':dict(sorted(count.items())),
               'residual_boxes':len(frontier)+len(stack)}))

