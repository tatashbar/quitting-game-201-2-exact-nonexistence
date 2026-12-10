# Section 4, checks 8: dates of classes R and C, dates without player 2 (high dates), constants of the assembly.
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from section4_polys import *
from bernstein import prove
Rt = sp.Rational
f, g_, h = s, b, c
def ok(name, cond):
    print(("OK   " if cond else "FAIL ") + name, flush=True)
def zero(e):
    return sp.expand(e) == 0

LAM = sp.expand(-sum(B(i) + z[i]*A(i) for i in (1, 2, 3)))
th = [sp.expand(H(i)) for i in range(4)]

# ---- Lemma R
PhiR = sp.expand(-th[1] - th[2] - th[3])
ok("Phi' at R formula", zero(PhiR - (4*a + 3*f + 3*a*f + g_*(4 - 4*a + 3*f - 4*a*f) + h*(2 + 3*a + 6*g_ + 8*a*g_ - (2 - a)*f))))
al2 = sp.expand(A(2)); al3 = sp.expand(A(3))
ok("-alpha2", zero(-al2 - (a*(4 + 3*h) + f*(3 - 4*h) + 2*a*f*(1 + h))))
ok("alpha3", zero(al3 - (4*a*(1 - f) + f - g_*(3 - 2*a)*(1 + f))))
ok("(4a+3f)(1+h)(1+a+f) + alpha2 has nonneg coefficients",
   all(co >= 0 for co in sp.Poly(sp.expand((4*a + 3*f)*(1 + h)*(1 + a + f) + al2), a, f, h).coeffs()))
ok("theta3", zero(th[3] - (5*a + 3*f - 4*a*f - g_*(4 - 2*a + 3*f - 4*a*f))))
print("  Phi' - (4a+3f) - 4(1-a)g =", sp.factor(sp.expand(PhiR - 4*a - 3*f - 4*(1 - a)*g_).subs(h, 0)), " + h*(...)")

# ---- Lemma C (a)
m13 = {g_: 0}
be2 = sp.expand(B(2)).subs(m13)
ok("C(a): beta2 - theta1 - theta3 at g=0", zero(be2 - th[1].subs(m13) - th[3].subs(m13) - (a*f*(1 - h) + 2*h*(1 + f))))
ok("tau = -lambda at g=0", zero(-LAM.subs(m13) - (f*(1 - 7*a) + h*(7*a + f*(1 - 2*a)))))
ok("tau at {0,3}", zero(-LAM.subs({g_: 0, f: 0}) - 7*a*h))
ok("tau at {1,3}", zero(-LAM.subs({g_: 0, a: 0}) - f*(1 + h)))
# values at {0,1,3} in quit probabilities (u, s1, zz)
u, s1, zz = sp.symbols("u s1 zz", positive=True)
toP = {a: u/(1 - u), f: s1/(1 - s1), h: zz/(1 - zz), g_: 0}
def val(i):
    e = restrict(A(i), 11)/sp.prod([1 + z[j] for j in (0, 1, 3) if j != i])
    return sp.simplify(e.subs(toP))
ok("Y0 at {0,1,3} = 4(s-z+sz)", sp.simplify(val(0) - 4*(s1 - zz + s1*zz)) == 0)
ok("-Y1 at {0,1,3} = 4u+2z-9uz", sp.simplify(-val(1) - (4*u + 2*zz - 9*u*zz)) == 0)
ok("Y3 at {0,1,3} = 4u+s-9us", sp.simplify(val(3) - (4*u + s1 - 9*u*s1)) == 0)
ok("theta1 at g=0: -(2a+(5+a)h)", zero(th[1].subs(m13) + 2*a + (5 + a)*h))
ok("theta3 at g=0: 5a+(3-4a)f", zero(th[3].subs(m13) - 5*a - (3 - 4*a)*f))
ok("theta0 at g=0: 5f-(7-6f)h", zero(th[0].subs(m13) - 5*f + (7 - 6*f)*h))
ok("beta3 at g=0 = -a-2f", zero(sp.expand(B(3)).subs(m13) + a + 2*f))
# (b)
ok("theta2 at h=0", zero(th[2].subs(h, 0) + 7*a + 6*f - a*f))
ok("theta1 at h=0", zero(th[1].subs(h, 0) + 2*a*(1 - g_)))
# (c)
ok("(99-587u)/80", zero(Rt(19, 80)*(7*u + 1) + 1 - 9*u - (99 - 587*u)/80))
ok("99-587/6 > 0", 99 - Rt(587, 6) > 0)
ok("lambda at {0,2,3}", zero(LAM.subs(f, 0) - (3*a*g_ - 7*a*h + g_*h - 3*a*g_*h)))
# (d)
ok("2/41", (Rt(1, 2) - Rt(1, 4))/(5 + Rt(1, 8)) == Rt(2, 41) and Rt(4, 41) > Rt(1, 11))
ok("19/45", Rt(19, 80)*(Rt(7, 9) + 1) == Rt(19, 45))

# ---- Lemma high
ok("(a) a^2-(7a-1)(1-5a) = (6a-1)^2", zero(a**2 - (7*a - 1)*(1 - 5*a) - (6*a - 1)**2))
ok("(a) (7u+1)/4 at u=1/8 = 15/32", (Rt(7, 8) + 1)/4 == Rt(15, 32))
ok("(a) (1-a)/(1+a) at 1/7 = 3/4", (1 - Rt(1, 7))/(1 + Rt(1, 7)) == Rt(3, 4))
ok("(b) 25/36 < 5/7", Rt(4, 9) + Rt(1, 4) == Rt(25, 36) and Rt(25, 36) < Rt(5, 7))
ok("(c) a/(2-a) at 1/5 = 1/9", Rt(1, 5)/(2 - Rt(1, 5)) == Rt(1, 9))
ok("(d) {0,3}: e bound 8/185 > 1/24, 7*(3/32)/24 = 7/256 > 1/55",
   (Rt(1, 2) - Rt(5, 18))/(5 + Rt(5, 36)) == Rt(8, 185) and Rt(8, 185) > Rt(1, 24) and Rt(7, 256) > Rt(1, 55))
ok("(d) theta3 at {0,3}: 5a ; at {1,3}: 3f", zero(th[3].subs({f: 0, g_: 0}) - 5*a) and zero(th[3].subs({a: 0, g_: 0}) - 3*f))
ok("(d) {0,1,3}, k>1/7: f0 < 5/336, 3/10+(103/20)(5/336) < 1/2",
   (Rt(3, 4) - Rt(5, 7))/(3 - 4*Rt(3, 20)) == Rt(5, 336) and Rt(3, 10) + Rt(103, 20)*Rt(5, 336) < Rt(1, 2))
ok("(d) h0 > 1/24", (Rt(1, 2) - Rt(2, 7))/(5 + Rt(1, 7)) == Rt(1, 24))
ok("(d) k<24/385: f0 > 1/20, tau0 > 1/55",
   (Rt(15, 32) - Rt(24, 77))/3 > Rt(1, 20) and Rt(1, 20)*Rt(217, 385) > Rt(1, 55) and 1 - 7*Rt(24, 385) == Rt(217, 385))
ok("5f/(7-6f) <= f for f <= 1/3", 7 - 6*Rt(1, 3) >= 5)
ok("C(b): (5/2)(15/32) > 1/11", Rt(5, 2)*Rt(15, 32) > Rt(1, 11))

# ---- constants of the assembly
L = (15000 + Rt(101, 120))*Rt(49, 9) + Rt(32, 9) + 94320
print("  L =", L, float(L), "< 176100:", L < 176100)
ok("13500*(10/9) = 15000", 13500*Rt(10, 9) == 15000)
ok("sum E_i <= (7/3)/(1-4/7) = 49/9", Rt(7, 3)/(1 - Rt(4, 7)) == Rt(49, 9))
# |Phi| <= 12 : -Y1-Y2-Y3 in [-4-3-1, 2+7/3+8/7]
print("  Phi range:", -8, 2 + Rt(7, 3) + Rt(8, 7))
