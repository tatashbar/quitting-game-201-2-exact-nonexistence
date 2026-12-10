# Checks of Section A.14 (no equilibrium avoids the pair): exact checks of every identity and every numerical constant
# printed there.  sympy / fractions only; uses the table tools (appendix_polys.py).
# Run:  python3 -I check_appendixA_A14_pair.py
import sys, os, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import sympy as sp
from appendix_polys import (R, a, s, b, c, p0, p1, p2, p3, A_odds, B_odds, H_odds, D_odds, Q_prob, score_odds,
                check_json, step)

NPASS = 0
NFAIL = 0
def ok(name, cond):
    global NPASS, NFAIL
    if cond:
        NPASS += 1
        print("PASS ", name)
    else:
        NFAIL += 1
        print("FAIL ", name)

def iszero(e):
    return sp.expand(e) == 0

Q_ = sp.Rational
print("table agrees with the JSON file of the appendix:", check_json())

A = [A_odds(i) for i in range(4)]
B = [B_odds(i) for i in range(4)]
H = [H_odds(i) for i in range(4)]
D = [D_odds(i) for i in range(4)]
Q = [Q_prob(i) for i in range(4)]
Dall = sp.expand((1 + a) * (1 + s) * (1 + b) * (1 + c))

# ---------------------------------------------------------------------------------------------------------
print("--- 1. the potential identity  D Phi(Y) = Phi(X) - G,  G = sum_S (r_1+r_2+r_3)(S) prod omega")
G = score_odds((0, 1, 1, 1))
# the table of r_1+r_2+r_3 printed in the text (sets that do not contain both 1 and 2)
tab = {(0,): 0, (1,): 1, (2,): 0, (3,): 0, (0, 1): -7, (0, 2): -3, (0, 3): 7, (1, 3): 1, (2, 3): -1,
       (0, 1, 3): -2, (0, 2, 3): 3}
ok("table of r_1+r_2+r_3 for the eleven sets without the pair {1,2}",
   all(sum(R[frozenset(k)][1:]) == v for k, v in tab.items()))
ok("support in {0,2,3} (s=0): -G = 3ab - 7ac + bc - 3abc",
   iszero(-G.subs(s, 0) - (3*a*b - 7*a*c + b*c - 3*a*b*c)))
ok("support {0,2} (s=c=0): -G = 3ab", iszero(-G.subs({s: 0, c: 0}) - 3*a*b))
T = sp.expand(G.subs(b, 0))
ok("no player 2 (b=0): G = T = s(1-7a) + c[7a + s(1-2a)]",
   iszero(T - (s*(1 - 7*a) + c*(7*a + s*(1 - 2*a)))))
ok("T at {0,1} = s(1-7a); at {0,3} = 7ac; at {1,3} = s(1+c)",
   iszero(T.subs(c, 0) - s*(1 - 7*a)) and iszero(T.subs(s, 0) - 7*a*c) and iszero(T.subs(a, 0) - s*(1 + c)))
# encoding test of the identity with the exact one-date step of appendix_polys (arbitrary probabilities and next values)
random.seed(20261210)
good = True
for _ in range(400):
    p = [Fr(random.randint(0, 40), 97) for _ in range(4)]
    X = [Fr(random.randint(-300, 300), 77) for _ in range(4)]
    Y = step(p, X)
    z = [pi / (1 - pi) for pi in p]
    Dn = 1
    for zi in z:
        Dn *= (1 + zi)
    Gn = Fr(str(G.subs({a: Q_(z[0].numerator, z[0].denominator), s: Q_(z[1].numerator, z[1].denominator),
                         b: Q_(z[2].numerator, z[2].denominator), c: Q_(z[3].numerator, z[3].denominator)})))
    phiY = -Y[1] - Y[2] - Y[3]
    phiX = -X[1] - X[2] - X[3]
    good = good and (Dn * phiY == phiX - Gn)
ok("D Phi(Y) = Phi(X) - G on 400 random rational (p, X) with Y from the one-date step (encoding test)", good)

# ---------------------------------------------------------------------------------------------------------
print("--- 2. formulas at a date without player 2 (b = 0, p_2 = 0)")
Qn = [sp.expand(q.subs(p2, 0)) for q in Q]
ok("Q_0 = 4p1 - 4p3 + 4p1p3", iszero(Qn[0] - (4*p1 - 4*p3 + 4*p1*p3)))
ok("Q_1 = -4p0 - (2 - 9p0)p3", iszero(Qn[1] - (-4*p0 - (2 - 9*p0)*p3)))
ok("Q_3 = 4p0 + p1 - 9p0p1 = 4p0(1-p1) + p1(1-5p0)",
   iszero(Qn[3] - (4*p0 + p1 - 9*p0*p1)) and iszero(Qn[3] - (4*p0*(1 - p1) + p1*(1 - 5*p0))))
Hn = [sp.expand(h.subs(b, 0)) for h in H]
ok("H_0 = 5s - 7c + 6sc", iszero(Hn[0] - (5*s - 7*c + 6*s*c)))
ok("H_1 = -2a - (5+a)c", iszero(Hn[1] - (-2*a - (5 + a)*c)))
ok("H_3 = 5a + 3s - 4as", iszero(Hn[3] - (5*a + 3*s - 4*a*s)))
ok("D_3 = (1+a)(1+s), B_3 = -a - 2s, A_3 = 4a + s - 4as  (b=0)",
   iszero(D[3].subs(b, 0) - (1 + a)*(1 + s)) and iszero(B[3].subs(b, 0) + a + 2*s)
   and iszero(A[3].subs(b, 0) - (4*a + s - 4*a*s)))
ok("D_2 = (1+a)(1+s)(1+c) (b=0), B_2 = 3a+3s-3c-3as-ac+2sc-asc",
   iszero(D[2] - (1 + a)*(1 + s)*(1 + c)) and iszero(B[2] - (3*a + 3*s - 3*c - 3*a*s - a*c + 2*s*c - a*s*c)))
U = sp.Symbol('U')          # U = -Y_2 at the date
Dn2 = (1 + a)*(1 + s)*(1 + c)
X2 = -Dn2*U - B[2]          # player 2 not active: D_2 Y_2 = B_2 + X_2
ok("players 1, 3 active, 2 not: Phi(X) = D(-Y_2) + as(1-c) + 2c(1+s)",
   iszero(-Hn[1] - X2 - Hn[3] - (Dn2*U + a*s*(1 - c) + 2*c*(1 + s))))
ok("3 A_3 - H_3 = a(7 - 8s)", iszero(3*(4*a + s - 4*a*s) - Hn[3] - a*(7 - 8*s)))
ok("Q_0 - 2Q_1 = 4p1(1+p3) + 2p0(4-9p3);  2(4 - 9*(2/7)) = 20/7",
   iszero(Qn[0] - 2*Qn[1] - (4*p1*(1 + p3) + 2*p0*(4 - 9*p3))) and 2*(4 - 9*Fr(2, 7)) == Fr(20, 7))

# ---------------------------------------------------------------------------------------------------------
print("--- 3. harmful dates")
ok("(7a-1)(1-5a) = a^2 - (6a-1)^2", iszero((7*a - 1)*(1 - 5*a) - (a**2 - (6*a - 1)**2)))
ok("3 - 4/5 = 11/5;  (5/11)(1/5)^2 = 1/55", 3 - Fr(4, 5) == Fr(11, 5) and Fr(5, 11)*Fr(1, 25) == Fr(1, 55))
smax = (1 - 5*a)/(3 - 4*a)
ok("(1-5a)/(3-4a) decreasing (derivative numerator -11), = 2/17 at a = 1/7",
   sp.simplify(sp.diff(smax, a)*(3 - 4*a)**2) == -11 and smax.subs(a, Q_(1, 7)) == Q_(2, 17))
Y3 = (4*a + s - 4*a*s)/((1 + a)*(1 + s))
da = sp.simplify(sp.diff(Y3, a)*(1 + a)**2*(1 + s))
ds = sp.simplify(sp.diff(Y3, s)*(1 + a)*(1 + s)**2)
ok("d/da of (4a+s-4as)/((1+a)(1+s)) has numerator 4 - 5s; d/ds has numerator 1 - 8a",
   iszero(da - (4 - 5*s)) and iszero(ds - (1 - 8*a)))
ok("value at (a,s) = (1/7, 2/17) is 37/76; at (1/5, 0) is 2/3", Y3.subs({a: Q_(1, 7), s: Q_(2, 17)}) == Q_(37, 76)
   and Y3.subs({a: Q_(1, 5), s: 0}) == Q_(2, 3))
ok("4a(15/17)/((6/5)(19/17)) = (50/19)a", Fr(4)*Fr(15, 17)/(Fr(6, 5)*Fr(19, 17)) == Fr(50, 19))
ok("{0,1}: Q_3 at p1 = 1/4 is (7/4)p0 + 1/4;  (7/4)(1/8)+1/4 = 15/32",
   iszero(Qn[3].subs(p1, Q_(1, 4)) - (Q_(7, 4)*p0 + Q_(1, 4))) and Fr(7, 4)*Fr(1, 8) + Fr(1, 4) == Fr(15, 32))
ok("(1 - 1/7)/(1 + 1/7) = 3/4", (1 - Fr(1, 7))/(1 + Fr(1, 7)) == Fr(3, 4))
ok("a > 1/7 <=> p0 > 1/8;  a <= 1/5 <=> p0 <= 1/6", Fr(1, 7)/(1 + Fr(1, 7)) == Fr(1, 8) and Fr(1, 5)/(1 + Fr(1, 5)) == Fr(1, 6))

# ---------------------------------------------------------------------------------------------------------
print("--- 4. funding: the constants")
ok("{1,3} before: 37/228 > 1/55 and 5/32 > 1/55", Fr(37, 228) > Fr(1, 55) and Fr(5, 32) > Fr(1, 55))
ok("{0,3} before harmful {0,1,3}: (1/2 - 4/15)/(5 + 2/15) = 1/22;  7(37/380)(1/22) = 259/8360 > 1/55",
   (Fr(1, 2) - Fr(4, 15))/(5 + Fr(2, 15)) == Fr(1, 22) and 7*Fr(37, 380)*Fr(1, 22) == Fr(259, 8360)
   and Fr(259, 8360) > Fr(1, 55))
ok("(1/2 - 2x)/(5 + x) decreasing (derivative numerator -21/2)",
   sp.simplify(sp.diff((Q_(1, 2) - 2*a)/(5 + a), a)*(5 + a)**2) == Q_(-21, 2))
ok("{0,1,3} before harmful {0,1,3}: 7(2/35)(1/22) = 1/55;  37/76 - 2/7 = 107/532;  107/532/3 = 107/1596;"
   "  (3/5)(107/1596) = 107/2660 > 1/55",
   7*Fr(2, 35)*Fr(1, 22) == Fr(1, 55) and Fr(37, 76) - Fr(2, 7) == Fr(107, 532) and Fr(107, 532)/3 == Fr(107, 1596)
   and (1 - 7*Fr(2, 35))*Fr(107, 1596) == Fr(107, 2660) and Fr(107, 2660) > Fr(1, 55))
ok("{0,1,3} before harmful {0,1}: 5/(7-6s) <= 1 for s <= 1/3 (equality at 1/3)", Fr(5)/(7 - 6*Fr(1, 3)) == 1)
f68 = (Q_(3, 4) - 5*a)/(3 - 4*a)
ok("(3/4 - 5a)/(3 - 4a) decreasing (derivative numerator -12), = 1/68 at a = 1/7, zero at a = 3/20",
   sp.simplify(sp.diff(f68, a)*(3 - 4*a)**2) == -12 and f68.subs(a, Q_(1, 7)) == Q_(1, 68)
   and f68.subs(a, Q_(3, 20)) == 0)
ok("2(3/20) + (5 + 3/20)/68 = 511/1360 < 1/2", 2*Fr(3, 20) + (5 + Fr(3, 20))/68 == Fr(511, 1360)
   and Fr(511, 1360) < Fr(1, 2))
ok("(1/2 - 2/7)/(5 + 1/7) = 1/24;  7(24/385)(1/24) = 1/55",
   (Fr(1, 2) - Fr(2, 7))/(5 + Fr(1, 7)) == Fr(1, 24) and 7*Fr(24, 385)*Fr(1, 24) == Fr(1, 55))
v = (1 - 7*Fr(24, 385))*(Fr(15, 32) - 5*Fr(24, 385))/3
ok("(1 - 168/385)(15/32 - 24/77)/3 = 27993/948640 > 1/55", v == Fr(27993, 948640) and v > Fr(1, 55))

# ---------------------------------------------------------------------------------------------------------
print("--- 5. the date with support {0,2,3} (s = 0, p_1 = 0)")
Hs = [sp.expand(h.subs(s, 0)) for h in H]
Qs = [sp.expand(q.subs(p1, 0)) for q in Q]
ok("H_0 = 3b - 7c, H_2 = -7a + (3-2a)c, H_3 = 5a - (4-2a)b",
   iszero(Hs[0] - (3*b - 7*c)) and iszero(Hs[2] - (-7*a + (3 - 2*a)*c)) and iszero(Hs[3] - (5*a - (4 - 2*a)*b)))
ok("Q_2 = -(4 - p3) p0", iszero(Qs[2] + (4 - p3)*p0))
X1 = sp.Symbol('X1')
D3 = (1 + a)*(1 + b)*(1 + c)
N = 3*a*b - 7*a*c + b*c - 3*a*b*c
PhiX = -X1 - Hs[2] - Hs[3]
PhiY = (PhiX + N)/D3
rX = Hs[0] - 2*X1
L0 = b**2*(5 + a - 4*a**2) + 3*a*b + 4*a**2
L1 = b**2*(5 + a - 4*a**2) + b*(4*a**2 + 16*a + 4) + 8*a**2 + 19*a
L2 = (1 + b)*(1 + a)*(4*a + 1)
ok("2D[Phi(X) - Phi(Y)] = (D-1)(X_0 - 2X_1) + L_0 + c L_1 + c^2 L_2",
   iszero(sp.simplify(2*D3*(PhiX - PhiY) - ((D3 - 1)*rX + L0 + c*L1 + c**2*L2))))
ok("-X_0 - 2X_2 - 2X_3 = 4a + 5b + c + 4ac - 4ab", iszero(-Hs[0] - 2*Hs[2] - 2*Hs[3] - (4*a + 5*b + c + 4*a*c - 4*a*b)))
rest = sp.expand(L0 + c*L1 + c**2*L2 - (a**2 + b**2 + c**2 + 16*a*b*c))
shown = (b**2*(4 + a - 4*a**2) + 3*a*b + 3*a**2
         + c*(b**2*(5 + a - 4*a**2) + 4*b*(1 + a**2) + 8*a**2 + 19*a)
         + c**2*((1 + b)*(1 + a)*(4*a + 1) - 1))
ok("L_0 + cL_1 + c^2L_2 - (a^2+b^2+c^2+16abc) = the displayed sum of nonnegative terms", iszero(rest - shown))
ok("4 + a - 4a^2 >= 1 on [0,1] (concave, endpoint values 4 and 1)",
   (4 + a - 4*a**2).subs(a, 0) == 4 and (4 + a - 4*a**2).subs(a, 1) == 1 and sp.diff(4 + a - 4*a**2, a, 2) < 0)
ok("(1+a)(1+b)(1+4a) - 1 has nonnegative coefficients and no constant term",
   all(co >= 0 for co in sp.Poly(sp.expand((1 + a)*(1 + b)*(1 + 4*a) - 1), a, b).coeffs())
   and sp.expand((1 + a)*(1 + b)*(1 + 4*a) - 1).subs({a: 0, b: 0}) == 0)
# exact test of E >= a^2+b^2+c^2+16abc on a rational grid (evidence only; the proof is the identity above)
E = sp.expand((D3 - 1)*(4*a + 5*b + c + 4*a*c - 4*a*b) - 2*N)
ok("E = L_0 + c L_1 + c^2 L_2", iszero(E - (L0 + c*L1 + c**2*L2)))
Ef = sp.lambdify((a, b, c), sp.expand(E - (a**2 + b**2 + c**2 + 16*a*b*c)))
ok("E - (a^2+b^2+c^2+16abc) >= 0 on the grid a in [0,1], b, c in [0,4/3], step 1/12 (exact fractions)",
   all(Ef(Fr(i, 12), Fr(j, 12), Fr(k, 12)) >= 0 for i in range(13) for j in range(17) for k in range(17)))
ok("c <= (3(4/3) + 6/5)/7 = 26/35;  D <= 2 (7/3)(61/35) = 122/15;  1/(2D) >= 15/244;  (15/244)/3 = 5/244",
   (3*Fr(4, 3) + Fr(6, 5))/7 == Fr(26, 35) and 2*Fr(7, 3)*Fr(61, 35) == Fr(122, 15)
   and 1/(2*Fr(122, 15)) == Fr(15, 244) and Fr(15, 244)/3 == Fr(5, 244))
ok("p0 p2 p3 = abc/D at s = 0", iszero(sp.simplify(a/(1 + a)*b/(1 + b)*c/(1 + c) - a*b*c/D3)))
ok("7a - (3/4)a(3-2a) = (19/4)a + (3/2)a^2", iszero(7*a - Q_(3, 4)*a*(3 - 2*a) - (Q_(19, 4)*a + Q_(3, 2)*a**2)))
ok("19/4 / 5 = 19/20;  (19/20)/3 = 19/60", Fr(19, 4)/5 == Fr(19, 20) and Fr(19, 20)/3 == Fr(19, 60))

# ---------------------------------------------------------------------------------------------------------
print("--- 6. the first date after {0,2,3} and a harmful second date")
ok("(1/7)(19/60)(5/7) = 19/588 > 1/55", Fr(1, 7)*Fr(19, 60)*Fr(5, 7) == Fr(19, 588) and Fr(19, 588) > Fr(1, 55))
ok("(1/7)(19/60)(15/32) = 19/896 > 1/55", Fr(1, 7)*Fr(19, 60)*Fr(15, 32) == Fr(19, 896) and Fr(19, 896) > Fr(1, 55))
ok("(19/60)(50/19) = 5/6;  5/6 - 5/11 = 25/66", Fr(19, 60)*Fr(50, 19) == Fr(5, 6) and Fr(5, 6) - Fr(5, 11) == Fr(25, 66))

# ---------------------------------------------------------------------------------------------------------
print("--- 7. runs of dates with support {0,2} (s = c = 0)")
H02 = [sp.expand(h.subs({s: 0, c: 0})) for h in H]
Q02 = [sp.expand(q.subs({p1: 0, p3: 0})) for q in Q]
ok("Y_0 = p2, Y_2 = -4p0;  X_0 = 3b, X_2 = -7a, H_1 = -2a(1-b)",
   iszero(Q02[0] - p2) and iszero(Q02[2] + 4*p0) and iszero(H02[0] - 3*b) and iszero(H02[2] + 7*a)
   and iszero(H02[1] + 2*a*(1 - b)))
ok("b/((1+a)(1+b)) <= 1 - 1/((1+a)(1+b))  <=>  0 <= a + ab", iszero((1 + a)*(1 + b) - 1 - b - (a + a*b)))
ok("geometric sums: 1/(1-4/7) = 7/3, 1/(1-1/3) = 3/2;  (7/3)(1/3) + (3/2)(4/3) = 25/9 < 3",
   1/(1 - Fr(4, 7)) == Fr(7, 3) and 1/(1 - Fr(1, 3)) == Fr(3, 2) and Fr(7, 3)*Fr(1, 3) + Fr(3, 2)*Fr(4, 3) == Fr(25, 9)
   and Fr(25, 9) < 3)
# e^3 < 27 because e < 3: e < 1 + 1 + 1/2 + 1/6 + 1/24 + 1/120 + (1/720)(1/(1 - 1/7)) < 3
ebound = 1 + 1 + Fr(1, 2) + Fr(1, 6) + Fr(1, 24) + Fr(1, 120) + Fr(1, 720)*Fr(7, 6)
ok("e < %s < 3, hence e^(25/9) < e^3 < 27" % ebound, ebound < 3)
ok("7 - 3 = 4;  7(1/4)(1/7) = 1/4 > 1/55", Fr(7)*Fr(1, 4)*Fr(1, 7) == Fr(1, 4) and Fr(1, 4) > Fr(1, 55))
ok("(26/5)(7/5) = 182/25 <= 8;  40(5/6) - 2 = 94/3;  94/3 - 180/7 = 118/21 > 0",
   Fr(26, 5)*Fr(7, 5) == Fr(182, 25) and Fr(182, 25) <= 8 and 40*Fr(5, 6) - 2 == Fr(94, 3)
   and Fr(94, 3) - Fr(180, 7) == Fr(118, 21))
ok("c = p3/(1-p3) <= (7/5)p3 for p3 <= 2/7;  5 + 1/5 = 26/5", 1/(1 - Fr(2, 7)) == Fr(7, 5) and 5 + Fr(1, 5) == Fr(26, 5))
ok("1/2 < 20 a_*  gives a_* > 1/40;  (1/7) 7 (1/40) = 1/40 > 1/55", Fr(1, 2)/20 == Fr(1, 40) and Fr(1, 40) > Fr(1, 55))
ok("(19/4)(7/4) = 133/16;  133/16 - 3 = 85/16;  8/27 < 8", Fr(19, 4)*Fr(7, 4) == Fr(133, 16)
   and Fr(133, 16) - 3 == Fr(85, 16))
ok("bounds of Phi from the box: -8 <= Phi <= 2 + 7/3 + 8/7 = 115/21", 2 + Fr(7, 3) + Fr(8, 7) == Fr(115, 21))

print("\n%d passed, %d failed" % (NPASS, NFAIL))
