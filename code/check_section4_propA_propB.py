# Section 4, checks 6: Proposition A (dates with support in A), analytic part of Proposition B, pieces of Lemma EEC.
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from section4_polys import *
from bernstein import prove
Rt = sp.Rational
f, g_, h = s, b, c
def ok(name, cond):
    print(("OK   " if cond else "FAIL ") + name)

# lambda
phi = {m: -(R[m][1] + R[m][2] + R[m][3]) for m in range(1, 16)}
LAM = 0
for m in range(1, 16):
    t = phi[m]
    for j in range(4):
        if (m >> j) & 1:
            t = t*z[j]
    LAM += t
LAM = sp.expand(LAM)
print("lambda =", LAM)
ok("D*Y_i = Y_i' + beta_i + w_i alpha_i  => lambda", sp.expand(LAM + sum(B(i) + z[i]*A(i) for i in (1, 2, 3))) == 0)
# beta1 at f = 0
ok("beta1 at {0,2,3}", sp.expand(restrict(B(1), 13) - (-2*a - g_ + 3*h + a*g_ + 4*a*h + 2*g_*h + 4*a*g_*h)) == 0)
ok("theta1", sp.expand(-H(1) - (2*a*(1 - g_) + h*(5 + a + 6*g_ + 8*a*g_))) == 0)
# quadratic of Lemma EEC
t, x, W_, U_, Bq = sp.symbols("t x W_ U_ Bq")
Aq = (W_ + 4*Bq)/(5 + 2*t*Bq); Hq = (3*Bq - x)/7
e = sp.expand(sp.simplify((7*Aq - (3 - 2*t*Aq)*Hq - U_)*7*(5 + 2*t*Bq)))
ok("EEC quadratic", sp.expand(e + (6*t*Bq**2 + (151 - 2*t*x + 6*t*W_ - 14*t*U_)*Bq - (35*U_ - (49 - 2*t*x)*W_ - 15*x))) == 0
   or sp.expand(e - (6*t*Bq**2 + (151 - 2*t*x + 6*t*W_ - 14*t*U_)*Bq - (35*U_ - (49 - 2*t*x)*W_ - 15*x))) == 0)

# ---- Proposition A
Tn = 7*a + 6*f - a*f
Tc = (4*a + 3*f + 2*a*f)/((1 + a)*(1 + f))
ok("7/4 growth numerator", sp.expand(4*Tn*(1 + a)*(1 + f) - 7*(4*a + 3*f + 2*a*f)
                                     - (28*a**2 + 24*f**2 + 3*f + 34*a*f + 20*a*f**2 + 4*a**2*f*(6 - f))) == 0)
Fm = sp.expand(sp.simplify((Tn - Tc - a - 2*f - 2*a*f*g_)*(1 + a)*(1 + f)))
print("F numerator:", Fm)
prove(Fm, (a, f, g_), [(0, Rt(7, 18)), (0, 1), (0, Rt(4, 3))], name="T'-T >= a+2f+2afg at {0,2},{0,1,2}")
# clock at {0,2},{0,1,2}:  (2/3)(T'-T) + (1/2)(Y0'-Y0) - (a+f+g) >= 0
Y0c = (4*f + g_ + 2*f*g_)/((1 + f)*(1 + g_)); Y0n = 5*f + 3*g_ + 4*f*g_
ck = sp.expand(sp.simplify((Rt(2, 3)*(Tn - Tc) + Rt(1, 2)*(Y0n - Y0c) - (a + f + g_))*(1 + a)*(1 + f)*(1 + g_)))
prove(ck, (a, f, g_), [(0, 1), (0, 1), (0, Rt(4, 3))], name="clock at {0,2},{0,1,2}")
# clock at {0,1}: T' - T >= beta2 (T>0)
ck2 = sp.expand(sp.simplify((Rt(2, 3)*3*(a + f - a*f) + Rt(1, 2)*(5*f - 4*f/(1 + f)) - (a + f))*(1 + f)))
prove(ck2, (a, f), [(0, Rt(1, 5)), (0, Rt(1, 3))], name="clock at {0,1}")
ok("gate identity", sp.expand(H(3).subs(h, 0) + Rt(5, 7)*H(2).subs(h, 0) + Rt(4, 3)*H(0).subs(h, 0)
                              - (Rt(44, 21)*f + Rt(23, 7)*(1 - a)*f + 2*a*g_ + Rt(7, 3)*f*g_ + 4*a*f*g_)) == 0)
print("gate constants:", (Rt(122, 109) - Rt(5, 7))/(Rt(5, 2) - Rt(4, 3)), Rt(5, 7) - Rt(4, 3)*Rt(7, 20), Rt(2, 3) + Rt(7, 40))
ok("lambda at h=0", sp.expand(LAM.subs(h, 0) - (3*a*g_ + 7*a*f + 4*f*g_ + a*f*g_ - f)) == 0)
ok("lambda at {0,1}", sp.expand(restrict(LAM, 3) - f*(7*a - 1)) == 0)
ok("lambda at {0,2,3}", sp.expand(restrict(LAM, 13) - (3*a*g_ - 7*a*h + g_*h - 3*a*g_*h)) == 0)
ok("lambda at g=0", sp.expand(LAM.subs(g_, 0) + (f*(1 - 7*a) + h*(7*a + f*(1 - 2*a)))) == 0)
# ---- Proposition B, analytic part
K = 4 - Rt(26, 105)*(4 - Rt(26, 61))
print("K =", K, float(K))
E_ = sp.symbols("E_")
ok("(8)", sp.expand(sp.simplify((Rt(297, 35)*E_/(4 - E_) - Rt(78, 35) - E_)*(4 - E_)) - (E_**2 + Rt(47, 7)*E_ - Rt(312, 35))) == 0)
print("  at 8/7:", Rt(8, 7)**2 + Rt(47, 7)*Rt(8, 7) - Rt(312, 35))
def gmax(av): return K*av/(3 + (2 - K)*av)
for av in (Rt(1, 5), Rt(2, 7), Rt(1, 2)):
    gm = gmax(av)
    print("  a =", av, ": g <=", float(gm), "; g/a <=", float(gm/av), "; h/a <", float((gm/av)/(4*(1 - gm))))
print("  (7-(3-2/5)(28/61))/5 =", (7 - Rt(13, 5)*Rt(28, 61))/5, "> 8/7:", (7 - Rt(13, 5)*Rt(28, 61))/5 > Rt(8, 7))
print("  h/a bound at a=2/7 <= 28/61:", (gmax(Rt(2, 7))/Rt(2, 7))/(4*(1 - gmax(Rt(2, 7)))) <= Rt(28, 61),
      "; at a=1/2 < 1:", (gmax(Rt(1, 2))/Rt(1, 2))/(4*(1 - gmax(Rt(1, 2)))) < 1)
print("  box: g/a at a=1/5 <= 7/6:", gmax(Rt(1, 5))*5 <= Rt(7, 6), "; h/a <= 2/5:", (gmax(Rt(1, 5))*5)/(4*(1 - gmax(Rt(1, 5)))) <= Rt(2, 5))
