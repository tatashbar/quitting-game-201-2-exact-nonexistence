#!/usr/bin/env python3
from fractions import Fraction as F
from math import isqrt
from collections import Counter
import json

# Verify every raw chart row from literal actual coalition payoffs.
import sympy as sp
literal=[[1,-1,4,0],[0,1,4,-1],[5,-3,-2,1],[-1,0,1,2],
         [2,2,-3,1],[-1,0,-2,1],[3,4,-1,-1],[4,4,-2,1],[-3,5,0,5],
         [-1,-1,3,2],[5,4,0,-3],[5,3,1,-2],[5,5,-2,3],
         [-2,-3,5,-2],[1,-3,-1,3]]
R=[[0]*4]+[[v-1 for v in row] for row in literal]
ka,ga,ha=sp.symbols('ka ga ha')
z=(ka,0,ga,ha)
def rows(i):
 A=B0=0
 for m in range(16):
  if m&(1<<i) or m&2: continue
  mon=sp.prod(z[j] for j in range(4) if m&(1<<j))
  A+=R[m|(1<<i)][i]*mon;B0+=R[m][i]*mon
 D=sp.prod(1+z[j] for j in range(4) if j!=i)
 return sp.cancel(A/D),sp.expand(A-B0)
P,Q,Z=sp.symbols('P Q Z')
for i,w,cont in ((0,Q+(7*Q-4)*Z,3*ga-7*ha),
                 (2,-P*(4-Z),-7*ka+(3-2*ka)*ha),
                 (3,4*P-(3-P)*Q,5*ka-(4-2*ka)*ga)):
  cur,nxt=rows(i)
  assert sp.cancel(cur.subs({ka:P/(1-P),ga:Q/(1-Q),ha:Z/(1-Z)})-w)==0
  assert sp.expand(nxt-cont)==0
a,E,W,x,r=sp.symbols('a E W x r')
pn=E/(4-a*r)
qn=(4*E-(4-a*r)*W)/(12-3*a*r-a*E)
assert sp.cancel(4*pn-(3-a*pn)*qn-W)==0
lhs=sp.cancel((x+4*r-(1+7*a*r)*qn)*(12-3*a*r-a*E))
ref=x*(12-a*E)-4*(E-W)+(4*(12-a*E)-3*a*x-a*W-28*a*(E-W))*r-a*(12+7*a*W)*r*r
assert sp.expand(lhs-ref)==0
assert sp.factor(((F(297,35))*E/(4-E)-F(78,35)-E)*(4-E))==E**2+F(47,7)*E-F(312,35) or sp.expand(sp.cancel(((F(297,35))*E/(4-E)-F(78,35)-E)*(4-E))-(E**2+F(47,7)*E-F(312,35)))==0
assert F(8,7)**2+F(47,7)*F(8,7)-F(312,35)>0
assert 4*F(1,5)<F(8,7)
assert F(16,5)/(4*(3-F(22,5)*F(2,7)))==F(28,61)
assert (7-F(13,5)*F(28,61))/5==F(1771,1525)>F(8,7)
assert F(19952,6405)/(4*(4-F(19952,6405)))<1
assert 2*F(26,35)<3*F(1,2)
assert F(26,35)/(1+F(26,35))==F(26,61)

B=1<<96
def ceil(n,d): return -((-n)//d)
class I:
 def __init__(self,a,b=None,raw=False):
  if raw: self.l,self.u=a,b
  else:
   a=F(a);b=F(a if b is None else b)
   self.l=a.numerator*B//a.denominator
   self.u=ceil(b.numerator*B,b.denominator)
  assert self.l<=self.u
 def __add__(self,o):
  o=ii(o);return I(self.l+o.l,self.u+o.u,True)
 __radd__=__add__
 def __neg__(self): return I(-self.u,-self.l,True)
 def __sub__(self,o): return self+-ii(o)
 def __rsub__(self,o): return ii(o)+-self
 def __mul__(self,o):
  o=ii(o);v=[p*q for p in (self.l,self.u) for q in (o.l,o.u)]
  return I(min(v)//B,ceil(max(v),B),True)
 __rmul__=__mul__
 def __truediv__(self,o):
  o=ii(o)
  if o.l<=0: raise Ambiguous
  qu=[(p*B,q) for p in (self.l,self.u) for q in (o.l,o.u)]
  return I(min(n//d for n,d in qu),max(ceil(n,d) for n,d in qu),True)
 def sq(self):
  p,q=self.l,self.u; l=0 if p<=0<=q else min(p*p,q*q)
  return I(l//B,ceil(max(p*p,q*q),B),True)
 def sqrt(self):
  assert self.u>=0
  l=isqrt(max(0,self.l)*B);u=isqrt(self.u*B)
  return I(l,u+(u*u<self.u*B),True)
 def clipped(self,l=None,u=None):
  lo=self.l if l is None else max(self.l,I(l).l)
  hi=self.u if u is None else min(self.u,I(u).u)
  if lo>hi: raise Empty
  return I(lo,hi,True)
 def halves(self):
  m=(self.l+self.u)//2
  assert self.l<m<self.u
  return I(self.l,m,True),I(m,self.u,True)
 def lo_ge(self,v):
  v=F(v);return self.l*v.denominator>=B*v.numerator
 def lo_gt(self,v):
  v=F(v);return self.l*v.denominator>B*v.numerator
 def hi_lt(self,v):
  v=F(v);return self.u*v.denominator<B*v.numerator
def ii(o): return o if isinstance(o,I) else I(o)
class Empty(Exception):pass
class Ambiguous(Exception):pass
class HitInvariant(Exception):pass

# Scaled by first physical odds0, a>0. All expressions extend to a=0.
# w=(x,E,W) with E=loss of coordinate2.
def q0(a,g,h):return (g-4*h+4*a*g*h)/((1+a*g)*(1+a*h))
def own_loss(a,h):return (4+3*a*h)/((1+a)*(1+a*h))
def q3(a,g):return (4-(3-2*a)*g)/((1+a)*(1+a*g))
def onward(a,o):
 k,g,h=o
 return (3*g-7*h,7*k-(3-2*a*k)*h,5*k-(4-2*a*k)*g)
def actual_value_guards(a,w,prox):
 x,E,W=w
 x0=a*x;T=a*E;W0=a*W
 if x0.hi_lt(F(-6,5)) or x0.lo_gt(4): raise Empty
 if E.hi_lt(0) or T.lo_gt(F(7,3)): raise Empty
 if W0.hi_lt(F(-8,7)) or W0.lo_gt(1): raise Empty
 if prox and T.lo_ge(F(8,7)): raise HitInvariant
 return x,E.clipped(0),W

def inv(a,w):
 x,E,W=actual_value_guards(a,w,True)
 AA=12+7*a*W; BB=4*(12-a*E)-3*a*x-a*W-28*a*(E-W)
 CC=x*(12-a*E)-4*(E-W)
 if AA.l<=0: raise Ambiguous
 DD=BB.sq()+4*a*AA*CC
 if DD.u<0:return []
 RR=BB+DD.sqrt()
 if RR.l<=0:raise Ambiguous
 # Small root by rationalization, valid even at a=0 via continuity.
 p3scaled=[(-2*CC/RR)]
 # Large root's physical probability p3=a*r may be discharged before dividing by a.
 big=RR/(2*AA)
 if not big.lo_gt(F(26,61)):
  if a.l<=0: raise Ambiguous
  p3scaled.append(big/a)
 res=[]
 for r in p3scaled:
  try:
   r=r.clipped(0)
   R=(a*r).clipped(0,F(26,61))
   p=E/(4-R)
   P=(a*p).clipped(0,F(1,2))
   q=((4*p-W)/(3-P)).clipped(0)
   Q=(a*q).clipped(0,F(4,7))
   res.append((p/(1-P),q/(1-Q),r/(1-R)))
  except Empty:continue
 return res

def classify(box,steps):
 a,g,h=box
 current_T=own_loss(a,h)
 try:
  if q0(a,g,h).hi_lt(0) or (q3(a,g)-F(26,105)*current_T).hi_lt(0):
   return 'input'
  vals=[onward(a,(ii(1),g,h))]
  for depth in range(1,steps):
   tmp=[]
   for v in vals:
    try:
     tmp.extend(onward(a,o) for o in inv(a,v))
    except (Empty,HitInvariant):pass
   vals=tmp
   if not vals:return f'no_admissible_path_or_high_loss_{depth}'
  for v in vals:
   try:
    if steps==5:
     actual_value_guards(a,v,True)
     return None
    _,U,_=actual_value_guards(a,v,False)
    if not (U-current_T).lo_ge(0):return None
   except (Empty,HitInvariant):pass
 except Ambiguous:return None
 return 'fifth_output_high_or_value_guard' if steps==5 else 'last_loss_or_value_guard'

# a>=1/5 is covered by the high-loss argument of the text.
# For a <= 1/5 the text gives g/a <= 7/6 and h/a <= 2/5 (Proposition B, the case a <= 1/5);
# the two assertions below check weaker forms of these bounds.
assert F(16,5)/(3-F(6,5)*F(1,5)) < F(7,6)
assert F(7,6)/(4*(1-F(1,5)*F(7,6)))<F(2,5)
def run(steps):
 stack=[((I(0,F(1,5)),I(0,F(7,6)),I(0,F(2,5))),0)]
 n=0;cs=Counter();depth=0
 while stack:
  box,d=stack.pop();n+=1;depth=max(depth,d)
  assert n<=250000 and d<=66, (steps,n,d,cs)
  reason=classify(box,steps)
  if reason:
   cs[reason]+=1;continue
  k=d%3
  for sub in box[k].halves():stack.append((box[:k]+(sub,)+box[k+1:],d+1))
 assert n==2*sum(cs.values())-1
 return dict(nodes=n,depth=depth,leaves=dict(cs))
ans={i:run(i) for i in range(1,6)}
assert [ans[i]["nodes"] for i in range(1,6)]==[1,75,491,1223,3843]
assert [ans[i]["depth"] for i in range(1,6)]==[0,10,14,16,21]
print(json.dumps(ans,sort_keys=True))
