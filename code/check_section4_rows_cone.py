# Section 4, checks 1: row formulas, cone lemma, receiver bounds (exact, sympy).
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from section4_polys import *

Rt = sp.Rational
out = []
def ok(name, cond):
    out.append((name, bool(cond)))
    print(("OK   " if cond else "FAIL ") + name)

# thresholds
th = [H(i) for i in range(4)]
ok("theta0", sp.expand(th[0] - (5*s + 3*b - 7*c + 4*s*b + 6*s*c + 3*s*b*c)) == 0)
ok("theta1", sp.expand(th[1] - (-2*a - 5*c + 2*a*b - a*c - 6*b*c - 8*a*b*c)) == 0)
ok("theta2", sp.expand(th[2] - (-7*a - 6*s + 3*c + a*s - 2*a*c + 2*s*c - a*s*c)) == 0)
ok("theta3", sp.expand(th[3] - (5*a + 3*s - 4*b + 4*a*s*b - 4*a*s + 2*a*b - 3*s*b)) == 0)

# special caps: theta3 with b=0
ok("theta3 no 2", sp.expand(th[3].subs(b, 0) - (5*a + 3*s - 4*a*s)) == 0)
# -theta1 at c=2/5
e = sp.expand(-th[1].subs(c, Rt(2, 5)) - (2 + Rt(12, 5)*a + Rt(12, 5)*b + Rt(6, 5)*a*b))
ok("-theta1 at c=2/5", e == 0)
ok("-theta1 form", sp.expand(-th[1] - (2*a*(1 - b) + c*(5 + a + 6*b + 8*a*b))) == 0)

# N-interval: alpha3, beta3, beta2, theta2 with b=0
ok("alpha3 no2", sp.expand(A(3).subs(b, 0) - (4*a + s - 4*a*s)) == 0)
ok("beta3 no2", sp.expand(B(3).subs(b, 0) - (-a - 2*s)) == 0)
ok("beta2", sp.expand(B(2) - (3*a + 3*s - 3*c - 3*a*s - a*c + 2*s*c - a*s*c)) == 0)
ok("theta2 lower", sp.expand(th[2] - (3*c - 7*a - 6*s - 2*a*c + a*s + s*c*(2 - a))) == 0)

# quit numerators of player 2 on the supports containing 2
ok("alpha2", sp.expand(A(2) - (-a*(4 + 3*c) - s*(3 - 4*c) - 2*a*s*(1 + c))) == 0)
ok("alpha0", sp.expand(A(0) - (4*s + b - 4*c + 2*s*b + 4*s*c + 4*b*c)) == 0)
ok("alpha3", sp.expand(A(3) - (4*a*(1 - s) + s - b*(3 - 2*a)*(1 + s))) == 0)
ok("alpha1", sp.expand(A(1) - (-4*a - b - 2*c + 3*a*b + 3*a*c - 4*b*c - 4*a*b*c)) == 0)

# support 13 = {0,2,3}: next values
ok("13 next0", sp.expand(th[0].subs(s, 0) - (3*b - 7*c)) == 0)
ok("13 next2", sp.expand(th[2].subs(s, 0) - (-7*a + (3 - 2*a)*c)) == 0)
ok("13 next3", sp.expand(th[3].subs(s, 0) - (5*a - (4 - 2*a)*b)) == 0)
# 9: beta2, 10: beta0, beta2
ok("9 beta2", sp.expand(B(2).subs({s: 0}) - (3*a - 3*c - a*c)) == 0)
ok("10 beta0", sp.expand(B(0).subs({b: 0}) - (-s + 3*c - 2*s*c)) == 0)
ok("10 beta2", sp.expand(B(2).subs({a: 0}) - (3*s - 3*c + 2*s*c)) == 0)
ok("11 next0", sp.expand(th[0].subs(b, 0) - (5*s - 7*c + 6*s*c)) == 0)

# cone invariance at 11: P1, P2 >= 0 on a<=1/5, s<=1/3
M1 = Rt(16, 5)*(1 + a)*(1 - s) - (4*a + s - 4*a*s)
L1 = (4*a + s - 4*a*s) + Rt(16, 5)*(1 + a)*s
P1 = sp.expand(L1*(28 - 24*s) - M1*(25*a + 35*s - 20*a*s))
B2 = 3 + a - 2*s + a*s - Rt(6, 7)*(4*a + s - 4*a*s)
R2 = Rt(6, 7)*(4*a + s - 4*a*s) + 3*a + 3*s - 3*a*s - Rt(6, 7)*(5*a + 3*s - 4*a*s)
P2 = sp.expand(L1*B2 - M1*R2)
print("M1 =", sp.expand(M1)); print("L1 =", sp.expand(L1))
print("P1 =", P1); print("B2 =", sp.expand(B2)); print("R2 =", sp.expand(R2)); print("P2 =", P2)

# receiver bound at 11 (terminal excess): two polynomials
A_, F_ = a, s
L0 = 4*A_ + F_ - 4*A_*F_
C_ = 5*A_ + 3*F_ - 4*A_*F_
Bc = 3 - 2*A_ + (2 - A_)*F_
L = 4*F_*(1 + A_) + Rt(21, 20)*L0
M = 4*(1 - F_)*(1 + A_) - Rt(21, 20)*L0
T1 = sp.expand(7*Bc*L - (19*A_ + 24*F_ + 17*A_*F_)*M)
T2 = sp.expand(4*(7 - 6*F_)*L - (20*F_ + 5*C_)*M)
print("T1 =", T1); print("T2 =", T2); print("M =", sp.expand(M))
# -Y2' bound at 11: alpha2 and beta2 with b free (b not present)
e = sp.expand(-A(2) + B(2) - (7*a + 6*s - a*s - c*(3 - 2*a + (2 - a)*s)))
ok("11: -alpha2+beta2", e == 0)
e = sp.expand((-A(2) + B(2)).subs(a, 0) - (6*s - 3*c - 2*s*c))
ok("10: -alpha2+beta2", e == 0)
