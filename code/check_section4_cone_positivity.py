# Section 4, checks 3: positivity statements of the cone lemma and of the receiver bounds (support {0,1,3}).
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from section4_polys import *
from bernstein import prove
Rt = sp.Rational
f, g_, h = s, b, c

# support {0,1,3}: odds a, f, h; g = 0. theta's:
th0 = H(0).subs(g_, 0); th1 = H(1).subs(g_, 0); th2 = H(2).subs(g_, 0); th3 = H(3).subs(g_, 0)
print("theta0", th0, "| theta2", sp.factor(th2), "| theta3", th3)
# Cone: K = { Y3 <= -(4/5) Y0,  -Y2 <= (6/7) Y3 } ?  (the constants P1, P2 of the text)
# invariance at {0,1,3}: input cone gives a lower bound on h; outputs must be in the cone.
# current values at {0,1,3}: Y0 = alpha0/D0 (active), Y3 = alpha3/D3 (active), Y2 >= alpha2/D2 (inactive)
al0 = A(0).subs(g_, 0); al3 = A(3).subs(g_, 0); al2 = A(2).subs(g_, 0)
print("alpha0", sp.factor(al0), "| alpha3", sp.factor(al3), "| alpha2", sp.factor(al2))
D0 = (1 + f)*(1 + h); D3 = (1 + a)*(1 + f); D2 = (1 + a)*(1 + f)*(1 + h)
# input condition Y3 <= -(4/5) Y0  <=>  alpha3/D3 + (4/5) alpha0/D0 <= 0
inp = sp.expand((al3*(1 + h) + Rt(4, 5)*al0*(1 + a)))
print("input cond numerator (<=0):", sp.collect(inp, h))
M1 = -sp.diff(inp, h); L1 = sp.expand(inp + M1*h)
print("M1 =", sp.expand(M1), "; L1 =", L1, " (h >= L1/M1 when M1>0)")
# output conditions: Y3' <= -(4/5) Y0' and -Y2' <= (6/7) Y3'   (Y2' >= theta2 as player 2 is inactive)
o1 = sp.expand(-th3 - Rt(4, 5)*th0)          # need >= 0
o2 = sp.expand(Rt(6, 7)*th3 + th2)           # need >= 0
print("o1 =", sp.collect(o1, h)); print("o2 =", sp.collect(o2, h))
# both linear in h; substitute h = L1/M1 + k, k >= 0
k = sp.symbols("k", nonnegative=True)
for nm, o in (("o1", o1), ("o2", o2)):
    co = sp.diff(o, h)
    print(nm, "coefficient of h:", sp.factor(co))
    num = sp.expand(sp.together(o.subs(h, L1/M1))*M1)
    num = sp.expand(sp.simplify(num))
    print(nm, "numerator at h=L1/M1:", num)
    prove(num, (a, f), [(0, Rt(1, 5)), (0, Rt(1, 3))], name=nm + " numerator >= 0 on a<=1/5,f<=1/3")
    prove(co, (a, f), [(0, Rt(1, 5)), (0, Rt(1, 3))], name=nm + " h-coefficient >= 0")
prove(M1, (a, f), [(0, Rt(1, 5)), (0, Rt(1, 3))], strict=True, name="M1 > 0")
