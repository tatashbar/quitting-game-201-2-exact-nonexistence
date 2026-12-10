# Section 4, checks 5: a run of dates with support {0,2} that follows a date with support {0,2,3}.
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from section4_polys import *
from bernstein import prove
Rt = sp.Rational
f, g_, h = s, b, c
def ok(name, cond):
    print(("OK   " if cond else "FAIL ") + name)

# rows {0,2}: odds a (player 0), g (player 2)
ok("{0,2}: Q0, Q2", sp.simplify(restrict(A(0), 5)/(1 + g_) - g_/(1 + g_)) == 0 and sp.simplify(restrict(A(2), 5) + 4*a) == 0)
ok("{0,2}: theta0, theta2, theta1, theta3", restrict(H(0), 5) == 3*g_ and restrict(H(2), 5) == -7*a
   and sp.expand(restrict(H(1), 5) - (-2*a + 2*a*g_)) == 0 and sp.expand(restrict(H(3), 5) - (5*a - (4 - 2*a)*g_)) == 0)
ok("{0,2}: beta3", sp.expand(restrict(B(3), 5) - (-a + g_)) == 0)
# preceding {0,2,3} with odds al, be, ch
al, be, ch = sp.symbols("al be ch", nonnegative=True)
V = 3*be - 7*ch; U = (7 + 2*ch)*al - 3*ch; Wv = 5*al - (4 - 2*al)*be
ok("13 outputs", sp.expand(restrict(H(0), 13).subs({g_: be, h: ch}) - V) == 0 and
   sp.expand(-restrict(H(2), 13).subs({a: al, h: ch}) - U) == 0 and sp.expand(restrict(H(3), 13).subs({a: al, g_: be}) - Wv) == 0)
ok("gate identity", sp.expand(Wv - Rt(5, 7)*U + Rt(6, 5)*V - ((2*al - Rt(2, 5))*be - ch*(Rt(10, 7)*al + Rt(219, 35)))) == 0)
print("  (6/7)(4/3) - 219/35 =", Rt(6, 7)*Rt(4, 3) - Rt(219, 35))
# (3): X3 = D W + a - g with W <= (5/7)U - V/2, U = 4a/(1+a), V = g/(1+g)
X3b = sp.simplify((1 + a)*(1 + g_)*(Rt(5, 7)*4*a/(1 + a) - Rt(1, 2)*g_/(1 + g_)) + a - g_)
ok("(3) bound", sp.expand(X3b - (Rt(27, 7)*a - Rt(3, 2)*g_ + Rt(33, 14)*a*g_)) == 0)
ok("propagation", sp.expand(X3b - Rt(5, 7)*7*a + Rt(1, 2)*3*g_ - a*(-Rt(8, 7) + Rt(33, 14)*g_)) == 0)
print("  -8/7 + (33/14)(4/21) =", -Rt(8, 7) + Rt(33, 14)*Rt(4, 21))
# entry ratio
ok("entry", sp.expand(Wv - U + 3*V - (-2*al + (5 + 2*al)*be - (18 + 2*al)*ch)) == 0)
u, s_, zq = sp.symbols("u s_ zq", nonnegative=True)
ok("{0,2}: Q3 prob", sp.simplify(odds_to_prob(restrict(A(3), 5)/((1 + a)*(1 + g_)), [u, 0, s_, 0]) - (4*u - 3*s_ + u*s_)) == 0)
# exit to {0,2,3}: F(t)
t, Uu, Vv, Ww = sp.symbols("t Uu Vv Ww")
A0 = Uu/(4 - t); Bq = (Vv + 4*t)/(1 + 7*t); F = A0*(4 + Bq) - 3*Bq
ok("13 current (prob)", sp.simplify(odds_to_prob(restrict(A(0), 13)/((1 + g_)*(1 + h)), [u, 0, s_, zq]) - (s_ + zq*(7*s_ - 4))) == 0
   and sp.simplify(odds_to_prob(restrict(A(2), 13)/((1 + a)*(1 + h)), [u, 0, s_, zq]) + u*(4 - zq)) == 0
   and sp.simplify(odds_to_prob(restrict(A(3), 13)/((1 + a)*(1 + g_)), [u, 0, s_, zq]) - (u*(4 + s_) - 3*s_)) == 0)
quad = sp.Poly(sp.expand(sp.simplify((4 - t)*(1 + 7*t)*(F - Ww))), t)
print("  (4-t)(1+7t)(F-W) coefficients in t:", [sp.factor(cf) for cf in quad.all_coeffs()])
F0 = F.subs(t, 0).subs({Uu: 7*a, Vv: 3*g_}); F47 = sp.simplify(F.subs(t, Rt(4, 7)).subs({Uu: 7*a, Vv: 3*g_}))
Wl = 5*a - 4*g_ + 2*a*g_
ok("W-F(0)", sp.expand(Wl - F0 - (-2*a + 5*g_ - Rt(13, 4)*a*g_)) == 0)
print("  Wlow - F(4/7) =", sp.expand(Wl - F47), "; add W>=-8/7? no: need absolute bound")
# W - F(4/7) with W >= Wl:  the note states 48/35 - 41a/10 - 11g/5 + 31ag/40
print("  claimed - actual:", sp.expand(Rt(48, 35) - Rt(41, 10)*a - Rt(11, 5)*g_ + Rt(31, 40)*a*g_ - (Wl - F47)))
print("  value at a=19/98,g=4/21 (without ag term):", Rt(48, 35) - Rt(41, 10)*Rt(19, 98) - Rt(11, 5)*Rt(4, 21))
hh = sp.symbols("hh", nonnegative=True)
Tcap = (7 + 9*hh)*(4 + 3*hh)/((28 + 15*hh)*(1 + hh))
print("  T cap derivative numerator:", sp.factor(sp.numer(sp.together(sp.diff(Tcap, hh)))), "; at 4/3:", Tcap.subs(hh, Rt(4, 3)), "; at 26/35:", Tcap.subs(hh, Rt(26, 35)))
print("  2/(5-13a/4) at a=19/98:", 2/(5 - Rt(13, 4)*Rt(19, 98)), "<= 24/47:", 2/(5 - Rt(13, 4)*Rt(19, 98)) <= Rt(24, 47), "; 18/31 > 24/47:", Rt(18, 31) > Rt(24, 47))
# exit to {1,3}: 27/7 - (195/196)(16/9) < 7/3
print("  exit {1,3}:", Rt(27, 7) - Rt(195, 196)*Rt(16, 9), "< 7/3:", Rt(27, 7) - Rt(195, 196)*Rt(16, 9) < Rt(7, 3))
ok("{1,3}: Q2 prob", sp.simplify(odds_to_prob(restrict(A(2), 10)/((1 + f)*(1 + h)), [0, s_, 0, zq]) - (7*zq - 3)*s_) == 0)
ok("{1,3}: Q0 prob", sp.simplify(odds_to_prob(restrict(A(0), 10)/((1 + f)*(1 + h)), [0, s_, 0, zq]) - 4*(s_ - zq + s_*zq)) == 0)
ok("{1,3}: Q1,Q3 prob", sp.simplify(odds_to_prob(restrict(A(1), 10)/(1 + h), [0, s_, 0, zq]) + 2*zq) == 0 and
   sp.simplify(odds_to_prob(restrict(A(3), 10)/(1 + f), [0, s_, 0, zq]) - s_) == 0)
# exit to {0,1}
ok("{0,1}: Q1 prob", sp.simplify(odds_to_prob(restrict(A(1), 3)/(1 + a), [u, s_, 0, 0]) + 4*u) == 0)
print("  exit {0,1}:", Rt(27, 7) - Rt(3, 2)*Rt(20, 9) + Rt(33, 14)*Rt(2, 3), "< 13/6:", Rt(27, 7) - Rt(3, 2)*Rt(20, 9) + Rt(33, 14)*Rt(2, 3) < Rt(13, 6))
ok("{0,1}: Q3 split", sp.expand(4*u + s_ - 9*u*s_ - ((4*u + 3*s_ - 5*u*s_)/3 - u*(22*s_ - 8)/3)) == 0)
# exit to {0,1,3}
Aq, Sq, Cq, bt = sp.symbols("Aq Sq Cq bt", nonnegative=True)
ok("{0,1,3}: Q1 prob", sp.simplify(odds_to_prob(restrict(A(1), 11)/((1 + a)*(1 + h)), [Aq, Sq, 0, Cq]) + (4*Aq + 2*Cq - 9*Aq*Cq)) == 0)
ok("{0,1,3}: Q0 prob", sp.simplify(odds_to_prob(restrict(A(0), 11)/((1 + f)*(1 + h)), [Aq, Sq, 0, Cq]) - 4*(Sq - Cq + Sq*Cq)) == 0)
ok("{0,1,3}: Q3 prob", sp.simplify(odds_to_prob(restrict(A(3), 11)/((1 + a)*(1 + f)), [Aq, Sq, 0, Cq]) - (4*Aq + Sq - 9*Aq*Sq)) == 0)
Q2 = -4*Aq - 3*Sq + 5*Aq*Sq + Cq*(Aq + 7*Sq - 8*Aq*Sq)
m = 4*Aq + 2*Cq - 9*Aq*Cq
e = sp.expand(sp.simplify((1 + Cq)*(-Q2.subs(Sq, (bt + Cq)/(1 + Cq)) - Rt(3, 2)*m)))
pe = sp.Poly(e, bt)
print("  (1+C)(-Q2-3m/2): beta coefficient", sp.factor(pe.all_coeffs()[0]), "; constant", sp.collect(pe.all_coeffs()[1], Aq))
print("  -1+11C/4+C^2/4 at 2/7:", -1 + Rt(11, 4)*Rt(2, 7) + Rt(1, 4)*Rt(4, 49))
ok("W_recv - 2L/7", sp.expand(4*Aq + Sq - 9*Aq*Sq - Rt(2, 7)*(4*Aq + 3*Sq - 5*Aq*Sq) - (Sq + Aq*(20 - 53*Sq))/7) == 0)
print("  27/7 - (3/2)(16/9) + (33/14)/3 =", Rt(27, 7) - Rt(3, 2)*Rt(16, 9) + Rt(33, 14)/3)
