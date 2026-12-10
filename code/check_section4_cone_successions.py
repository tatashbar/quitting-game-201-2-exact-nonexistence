# Section 4, checks 4: cone lemma (all supports), exclusions after a date with support {0,2,3}, receiver bounds.
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from section4_polys import *
from bernstein import prove
Rt = sp.Rational
f, g_, h = s, b, c
def ok(name, cond):
    print(("OK   " if cond else "FAIL ") + name)
def num(e):
    return sp.expand(sp.numer(sp.together(e)))

# ---- N-interval lemma pieces (g = 0)
ok("beta3 at g=0", sp.expand(B(3).subs(g_, 0) + a + 2*f) == 0)
ok("alpha3 at g=0", sp.expand(A(3).subs(g_, 0) - (4*a*(1 - f) + f)) == 0)
ok("theta2 at g=0", sp.expand(H(2).subs(g_, 0) - (-7*a - 6*f + 3*h - 2*a*h + f*(a + h*(2 - a)))) == 0)
print("r2 on sets without 2:", {m: R[m][2] for m in range(1, 16) if not (m >> 2) & 1})

# ---- impossible sign pattern: Y3<0, Y2>=0
for m in (3, 9, 10, 11):
    print("support", m, "alpha3 =", sp.factor(restrict(A(3), m)))
for m in (5, 7, 13, 14, 15):
    print("support", m, "alpha2 =", sp.factor(restrict(A(2), m)))

# ---- cone K: Y3 <= -(4/5)Y0, -Y2 <= (6/7)Y3
# supports {1,2,3},{0,1,2,3}: -Q2 - (6/7)Q3 > 0
E15 = sp.expand(-A(2)*(1 + g_) - Rt(6, 7)*A(3)*(1 + h))
print("E15 =", sp.collect(E15, [g_, h]))
prove(E15, (a, f, g_, h), [(0, 1), (0, 1), (0, Rt(4, 3)), (0, Rt(2, 5))], name="E15 >= 0 on caps (h<=2/5)")
E15b = sp.expand(E15 - (Rt(2, 7)*a + f/7 + 2*a*f))
prove(E15b, (a, f, g_, h), [(0, 1), (0, 1), (0, Rt(4, 3)), (0, Rt(2, 5))], name="E15 - (2a/7+f/7+2af) >= 0")
# support {0,3}
d, e = sp.symbols("d e", nonnegative=True)
ok("{0,3}: Q0, Q3", sp.simplify(restrict(A(0), 9)/(1 + h) + 4*h/(1 + h)) == 0 and sp.simplify(restrict(A(3), 9) - 4*a) == 0)
ok("{0,3}: thetas", restrict(H(0), 9) == -7*h and restrict(H(3), 9) == 5*a and sp.expand(restrict(H(2), 9) - (-7*a + 3*h - 2*a*h)) == 0)
# support {1,3}
ok("{1,3}: alpha0", sp.expand(restrict(A(0), 10) - 4*(f - h + f*h)) == 0)
ok("{1,3}: beta0", sp.expand(restrict(B(0), 10) - (-f + 3*h - 2*f*h)) == 0)
ok("{1,3}: alpha3, theta3, theta1, theta2", restrict(A(3), 10) == f and restrict(H(3), 10) == 3*f and restrict(H(1), 10) == -5*h
   and sp.expand(restrict(H(2), 10) - (-6*f + 3*h + 2*f*h)) == 0)
ok("{1,3}: alpha2, alpha1", sp.expand(restrict(A(2), 10) - (-3*f + 4*f*h)) == 0 and restrict(A(1), 10) == -2*h)

# ---- receiver bound at {0,1,3}: suppose Y0 <= -(21/20) Y3; then outputs in cone
al0 = restrict(A(0), 11); al3 = restrict(A(3), 11)
inp = sp.expand(al0*(1 + a) + Rt(21, 20)*al3*(1 + h))   # <= 0
M = -sp.diff(inp, h); L = sp.expand(inp + M*h)
print("receiver {0,1,3}: M =", sp.expand(M), "; L =", L)
th0 = restrict(H(0), 11); th2 = restrict(H(2), 11); th3 = restrict(H(3), 11)
box = [(0, Rt(1, 5)), (0, Rt(1, 3))]
prove(M, (a, f), box, strict=True, name="M > 0")
for nm, o in (("O1", -th3 - Rt(4, 5)*th0), ("O2", Rt(6, 7)*th3 + th2)):
    co = sp.diff(o, h)
    n_ = sp.expand(sp.simplify(sp.together(o.subs(h, L/M))*M))
    print(nm, "numerator:", n_)
    prove(n_, (a, f), box, name="receiver {0,1,3} " + nm + " numerator >= 0")
    prove(co, (a, f), box, name="receiver {0,1,3} " + nm + " h-coefficient >= 0")

# ---- {0,2,3} followed by {0,3}
W_, E_ = sp.symbols("W_ E_", positive=True)
Rr = 7*a - W_ - (9 - 6*a)*(5*a - W_)/(7*(4 - 2*a))
Cc = (3 - 2*a)/7 - W_/16
# derivation: U = 7a-(3-2a)h, h=(E+3g)/7, g=(5a-W)/(4-2a);  U <= W(1-E/16)  <=>  E*Cc >= Rr
gg = (5*a - W_)/(4 - 2*a); hh = (E_ + 3*gg)/7
ok("13->9 rearrangement", sp.simplify((W_*(1 - E_/16) - (7*a - (3 - 2*a)*hh)) - (E_*Cc - Rr)) == 0)
ok("R at a=W/5", sp.simplify(Rr.subs(a, W_/5) - Rt(2, 5)*W_) == 0)
ok("C at a=W/5", sp.simplify(Cc.subs(a, W_/5) - (Rt(3, 7) - Rt(67, 560)*W_)) == 0)
ok("e bound", sp.simplify((56*W_/(240 - 67*W_)).subs(W_, 4*d/(1 + d)) - 56*d/(60 - 7*d)) == 0)
print("Q2 at {0,3} =", sp.factor(restrict(A(2), 9)/((1 + a)*(1 + h))))

# ---- {0,2,3} followed by {0,1}: probabilities u,s
u, s_ = sp.symbols("u s_", nonnegative=True)
P = [u, s_, 0, 0]
ok("{0,1}: Q0,Q2,Q3 in probabilities",
   sp.simplify(odds_to_prob(restrict(A(0), 3)/(1 + f), P) - 4*s_) == 0 and
   sp.simplify(odds_to_prob(restrict(A(2), 3)/((1 + a)*(1 + f)), P) - (-4*u - 3*s_ + 5*u*s_)) == 0 and
   sp.simplify(odds_to_prob(restrict(A(3), 3)/((1 + a)*(1 + f)), P) - (4*u + s_ - 9*u*s_)) == 0)
ok("13: U-W", sp.expand((-restrict(H(2), 13) - restrict(H(3), 13)) - (2*a + (4 - 2*a)*g_ - (3 - 2*a)*h)) == 0)

# ---- 13 -> C
ok("13->C: 7h bound", sp.expand((3*g_ + Rt(21, 20)*(5*a - (4 - 2*a)*g_)) - (Rt(21, 4)*a - g_*(Rt(6, 5) - Rt(21, 10)*a))) == 0)
zq = sp.symbols("zq", nonnegative=True)
P = [u, s_, 0, zq]
ok("{0,1,3}: Q2 in probabilities", sp.simplify(odds_to_prob(restrict(A(2), 11)/((1 + a)*(1 + f)*(1 + h)), P)
                                               - (-4*u - 3*s_ + 5*u*s_ + zq*(u + 7*s_ - 8*u*s_))) == 0)
print("a bound at 13->C:", (Rt(29, 24) + Rt(78, 35))/7, float((Rt(29, 24) + Rt(78, 35))/7), "< 4/7:", (Rt(29, 24) + Rt(78, 35))/7 < Rt(4, 7))
# ---- T'<=0 at 13 leads to the cone
print("7*(7/3) - 3*(5/2) =", Rt(49, 3) - Rt(15, 2), " and (4/5)(53/6) =", Rt(4, 5)*Rt(53, 6))
# ---- current values at 13 in probabilities
P13 = [u, 0, s_, zq]
print("13 Q1 (prob):", sp.factor(sp.simplify(odds_to_prob(restrict(A(1), 13)/((1 + a)*(1 + g_)*(1 + h)), P13))))
