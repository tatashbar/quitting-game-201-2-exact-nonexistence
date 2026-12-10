#!/usr/bin/env python3
"""Second program: physical-root cover on an 80-bit dyadic mesh."""
from fractions import Fraction as F
from pathlib import Path
from collections import Counter
from math import isqrt
from itertools import product
import hashlib,json,sys
L=json.load(open(Path(__file__).resolve().parent/'payoffs_201_2.json',encoding='utf-8'))['masks1_to_15_original']
R=[[0]*4]+[[v-1 for v in r] for r in L]
def rawco(i,typ):
 return {s:v for s in range(16) if not s&(2|1<<i)
         if (v:=R[s|(1<<i)][i]-(0 if typ=='Q' else R[s][i]))}
assert rawco(0,'Q')=={4:1,8:-4,12:4} and rawco(0,'H')=={4:3,8:-7}
assert rawco(2,'Q')=={1:-4,9:-3} and rawco(2,'H')=={1:-7,8:3,9:-2}
assert rawco(3,'Q')=={1:4,4:-3,5:2} and rawco(3,'H')=={1:5,4:-4,5:2}
M=1<<80
def floor(x):return x.numerator//x.denominator
def lo(x):return F(floor(F(x)*M),M)
def hi(x):return F(-floor(-F(x)*M),M)
class Reject(Exception):pass
class Refine(Exception):pass
class High(Exception):pass
class B:
 def __init__(self,l,h=None):
  self.l=lo(l);self.h=hi(l if h is None else h);assert self.l<=self.h
 def __add__(x,y):
  y=mk(y); return B(x.l+y.l,x.h+y.h)
 __radd__=__add__
 def __neg__(x):return B(-x.h,-x.l)
 def __sub__(x,y):return x+-mk(y)
 def __rsub__(x,y):return -x+y
 def corners(x,y,op):
  vals=[op(a,b) for a,b in product((x.l,x.h),(y.l,y.h))]
  return B(min(vals),max(vals))
 def __mul__(x,y):return x.corners(mk(y),lambda a,b:a*b)
 __rmul__=__mul__
 def __truediv__(x,y):
  y=mk(y)
  if y.l<=0:raise Refine
  return x.corners(y,lambda a,b:a/b)
 def positive(x,cap=None):
  l=max(0,x.l);h=x.h if cap is None else min(x.h,cap)
  if l>h:raise Reject
  return B(l,h)
 def square(x):
  l=0 if x.l<=0<=x.h else min(x.l**2,x.h**2)
  return B(l,max(x.l*x.l,x.h*x.h))
 def sqrt(x):
  if x.h<0:raise Reject
  def mesh(t):return floor(t*M*M)
  l=isqrt(mesh(max(0,x.l)))
  u=isqrt(mesh(x.h));u+= F(u*u,M*M)<x.h
  return B(F(l,M),F(u,M))
 def split(x):
  m=lo((x.l+x.h)/2)
  assert x.l<m<x.h
  return B(x.l,m),B(m,x.h)
def mk(x):return x if isinstance(x,B) else B(x)
def advance(a,z0,z2,z3):
 return (3*z2-7*z3,7*z0-(3-2*a*z0)*z3,5*z0-(4-2*a*z0)*z2)
def check(a,v,high=True):
 x,E,W=v
 X,T,V=a*x,a*E,a*W
 if X.h<F(-6,5) or X.l>4 or T.l>F(7,3) or E.h<0 or V.h<F(-8,7) or V.l>1:raise Reject
 if high and T.l>=F(8,7):raise High
 return x,E.positive(),W
def invert(a,v):
 x,E,W=check(a,v)
 c=x*(12-a*E)-4*(E-W)
 b=48-3*a*x+27*a*W-32*a*E
 d=12+7*a*W
 if d.l<=0:raise Refine
 root=(b*b if b.l>=0 else b.square())+4*a*d*c
 rr=b+root.sqrt()
 if rr.l<=0:raise Refine
 plus=rr/(2*d)
 roots=[(-2*c/rr)]
 if plus.l<=F(26,61):
  roots.append(plus/a) # Refine if radial lower end vanishes.
 for r in roots:
  try:
   r=r.positive();P3=(a*r).positive(F(26,61))
   s0=E/(4-P3); P0=(a*s0).positive(F(1,2))
   s2=((4*s0-W)/(3-P0)).positive();P2=(a*s2).positive(F(4,7))
   yield advance(a,s0/(1-P0),s2/(1-P2),r/(1-P3))
  except Reject:continue
def leaf(box,n):
 a,g,h=box
 E0=(4+3*a*h)/((1+a)*(1+a*h))
 if (g-4*h+4*a*g*h).h<0:return 'input'
 if ((4-(3-2*a)*g)/((1+a)*(1+a*g))-F(26,105)*E0).h<0:return 'input'
 vs=[advance(a,mk(1),g,h)]
 for j in range(n-1):
  w=[]
  for v in vs:
   try:w.extend(invert(a,v))
   except (Reject,High):pass
  vs=w
  if not vs:return 'removed_at_'+str(j+1)
 for v in vs:
  try:
   _,T,_=check(a,v,n==5)
   if n==5 or (T-E0).l<0:return None
  except (Reject,High):pass
 return 'terminal'
f=F(16,5)/(3-F(6,5)*F(1,5))
assert f==F(80,69)<F(7,6)
assert F(7,6)/(4*(1-F(1,5)*F(7,6)))==F(35,92)<F(2,5)
assert F(8,7)**2+F(47,7)*F(8,7)-F(312,35)>0
def cover(n):
 todo=[((B(0,F(1,5)),B(0,F(7,6)),B(0,F(2,5))),0)]
 c=Counter(); cnt=depth=0
 while todo:
  bounds,j=todo.pop();cnt+=1;depth=max(depth,j);assert cnt<100000 and j<43
  try: result=leaf(bounds,n)
  except Refine:result=None
  if result:c[result]+=1;continue
  q=j%3
  todo.extend((bounds[:q]+(v,)+bounds[q+1:],j+1) for v in bounds[q].split())
 assert sum(c.values())*2-1==cnt
 return [n,cnt,depth,dict(c)]
print(json.dumps(dict(status='PASS physical-2-root covers',mesh_bits=80,data=[cover(4),cover(5)]),sort_keys=True))
