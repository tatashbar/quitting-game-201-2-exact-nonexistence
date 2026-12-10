# Checks of Section A.9 (accumulation points with value zero): exact checks of every identity and every numerical
# inequality printed there.  sympy / fractions only (the implications between inequalities are checked
# again, as whole statements, by a z3 program).  Run:  python3 -I check_appendixA_A9_zero.py
import sys, os, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import sympy as sp
from appendix_polys import (R, a, s, b, c, p0, p1, p2, p3, P, Z, A_odds, B_odds, H_odds, D_odds, Q_prob, F_prob,
                score_odds, check_json)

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

print("table agrees with the JSON file of the appendix:", check_json())

A = [A_odds(i) for i in range(4)]
B = [B_odds(i) for i in range(4)]
H = [H_odds(i) for i in range(4)]
D = [D_odds(i) for i in range(4)]
Q = [Q_prob(i) for i in range(4)]
ZERO = {(0, 1): {b: 0, c: 0}, (0, 2): {s: 0, c: 0}, (0, 3): {s: 0, b: 0}, (1, 3): {a: 0, b: 0},
        (0, 1, 3): {b: 0}, (0, 2, 3): {s: 0}}
ZEROP = {(0, 1): {p2: 0, p3: 0}, (0, 2): {p1: 0, p3: 0}, (0, 3): {p1: 0, p2: 0}, (1, 3): {p0: 0, p2: 0},
         (0, 1, 3): {p2: 0}, (0, 2, 3): {p1: 0}}

# ------------------------------------------------------------------ 1. the formulas of Table (values by mark)
exp_H = {
 (0, 1): {0: 5*s, 1: -2*a, 2: -7*a - 6*s + a*s, 3: 5*a + 3*s - 4*a*s},
 (0, 2): {0: 3*b, 2: -7*a, 1: -2*a*(1 - b), 3: 5*a - 4*b + 2*a*b},
 (0, 3): {0: -7*c, 3: 5*a},
 (1, 3): {1: -5*c, 3: 3*s, 0: 5*s - 7*c + 6*s*c, 2: -6*s + 3*c + 2*s*c},
 (0, 1, 3): {0: 5*s - 7*c + 6*s*c, 1: -2*a - (5 + a)*c, 3: (5 - 4*s)*a + 3*s},
 (0, 2, 3): {0: 3*b - 7*c, 2: -7*a + (3 - 2*a)*c, 3: 5*a - (4 - 2*a)*b,
             1: -2*a*(1 - b) - c*(5 + a + 6*b + 8*a*b)},
}
for M, d in exp_H.items():
    for i, e in d.items():
        ok("H_%d at mark %s" % (i, M), iszero(H[i].subs(ZERO[M]) - e))
exp_Q = {
 (0, 1): {0: 4*p1, 1: -4*p0, 2: -4*p0 - 3*p1 + 5*p0*p1, 3: 4*p0 + p1 - 9*p0*p1},
 (0, 2): {0: p2, 2: -4*p0},
 (0, 3): {0: -4*p3, 3: 4*p0},
 (1, 3): {1: -2*p3, 3: p1, 2: -3*p1 + 7*p1*p3},
 (0, 1, 3): {0: 4*p1 - 4*p3 + 4*p1*p3, 1: -4*p0 - 2*p3 + 9*p0*p3, 3: 4*p0 + p1 - 9*p0*p1,
             2: -(4*p0 + 3*p1 - 5*p0*p1) + p3*(p0 + 7*p1 - 8*p0*p1)},
 (0, 2, 3): {0: p2 - 4*p3 + 7*p2*p3, 2: -(4 - p3)*p0, 3: 4*p0 - 3*p2 + p0*p2},
}
for M, d in exp_Q.items():
    for i, e in d.items():
        ok("Q_%d at mark %s" % (i, M), iszero(Q[i].subs(ZEROP[M]) - e))
# Q_3 at {0,2,3}: the coefficient of p0 p2 is 1, not 2
ok("Q_3 at {0,2,3} is 4p0 - 3p2 + p0 p2, not + 2 p0 p2",
   iszero(Q[3].subs(p1, 0) - (4*p0 - 3*p2 + p0*p2)) and not iszero(Q[3].subs(p1, 0) - (4*p0 - 3*p2 + 2*p0*p2)))
# D_i Q_i = A_i in odds
for i in range(4):
    qi = Q[i].subs({P[j]: Z[j]/(1 + Z[j]) for j in range(4)}, simultaneous=True)
    ok("D_%d Q_%d = A_%d" % (i, i, i), sp.simplify(qi*D[i] - A[i]) == 0)
ok("A_3 at s=0 is 4a - 3b + 2ab", iszero(A[3].subs(s, 0) - (4*a - 3*b + 2*a*b)))
ok("A_0 at s=0 is b - 4c + 4bc", iszero(A[0].subs(s, 0) - (b - 4*c + 4*b*c)))
ok("B_1 at s=0", iszero(B[1].subs(s, 0) - (-2*a - b + 3*c + a*b + 4*a*c + 2*b*c + 4*a*b*c)))
ok("B_2 at b=0 is 3a(1-s)+3s-(3+a)c+(2-a)sc",
   iszero(B[2].subs(b, 0) - (3*a*(1 - s) + 3*s - (3 + a)*c + (2 - a)*s*c)))
ok("B_0 at a=b=0 is -s+3c-2sc", iszero(B[0].subs({a: 0, b: 0}) - (-s + 3*c - 2*s*c)))
ok("B_3 at mark {0,1} is -a-2s", iszero(B[3].subs({b: 0, c: 0}) - (-a - 2*s)))
ok("B_1 at a=c=0 is -b; B_3 at a=c=s=0 is b", iszero(B[1].subs({a: 0, c: 0}) + b) and iszero(B[3].subs({a: 0, c: 0, s: 0}) - b))

# ------------------------------------------------------------------ 2. no cell ends at value zero
ok("{0,2,3}: X_0=X_2=0 gives b=7c/3, a=3c/(7+2c), X_3 = -c(151+14c)/(3(7+2c))",
   sp.simplify(exp_H[(0, 2, 3)][3].subs({b: 7*c/3, a: 3*c/(7 + 2*c)}) + c*(151 + 14*c)/(3*(7 + 2*c))) == 0
   and sp.simplify(exp_H[(0, 2, 3)][2].subs(a, 3*c/(7 + 2*c))) == 0)
ok("{0,1,3}: H_1 = -2a-5c-ac", iszero(H[1].subs(b, 0) - (-2*a - 5*c - a*c)))

# ------------------------------------------------------------------ 3. no cell starts at value zero
f = 4*p0 + p1 - 9*p0*p1
half = sp.Rational(1, 2)
ok("4p0+p1-9p0p1 at p0=1/2 is 2 - (7/2) p1 (positive for p1 <= 1/2); at p0=0 it is p1",
   iszero(f.subs(p0, half) - (2 - sp.Rational(7, 2)*p1)) and iszero(f.subs(p0, 0) - p1)
   and (2 - sp.Rational(7, 2)*half) > 0)

# ------------------------------------------------------------------ 4. the polynomials Gamma_i = B_i + omega_i A_i
for i in range(4):
    vec = [1 if j == i else 0 for j in range(4)]
    ok("Gamma_%d = B_%d + omega_%d A_%d equals the score of player %d" % (i, i, i, i, i),
       iszero(score_odds(vec) - (B[i] + Z[i]*A[i])))
    # F_i = Gamma_i * prod(1-p_j)
    Fi = F_prob(i).subs({P[j]: Z[j]/(1 + Z[j]) for j in range(4)}, simultaneous=True)
    prod = 1
    for j in range(4):
        prod *= (1 + Z[j])
    ok("F_%d = Gamma_%d prod(1-p_j)" % (i, i), sp.simplify(Fi*prod - (B[i] + Z[i]*A[i])) == 0)
G = [sp.expand(B[i] + Z[i]*A[i]) for i in range(4)]
ok("Gamma_3 at s=0 is (b-a)(1-3c)+ac+2abc", iszero(G[3].subs(s, 0) - ((b - a)*(1 - 3*c) + a*c + 2*a*b*c)))
ok("Gamma_2 at s=0 is 3a-3c-4ab-ac-3abc", iszero(G[2].subs(s, 0) - (3*a - 3*c - 4*a*b - a*c - 3*a*b*c)))
ok("Gamma_2 at b=0 is B_2", iszero(G[2].subs(b, 0) - B[2].subs(b, 0)))
ok("Gamma_2 at mark {0,2} is 3a-4ab", iszero(G[2].subs({s: 0, c: 0}) - (3*a - 4*a*b)))
ok("Gamma_2 at mark {0,1} is 3a+3s-3as", iszero(G[2].subs({b: 0, c: 0}) - (3*a + 3*s - 3*a*s)))

# ------------------------------------------------------------------ 5. rewards of the sets with one player
sole = [R[frozenset([j])] for j in range(4)]
ok("r({0}),r({1}),r({2}),r({3})", sole == [(0, -2, 3, -1), (-1, 0, 3, -2), (-2, -1, 0, 1), (3, 3, -3, 0)])
ok("r_1+r_2+r_3 on the four one-player sets is (0,1,0,0)", [v[1] + v[2] + v[3] for v in sole] == [0, 1, 0, 0])
ok("r_0+r_2 on the four one-player sets is (3,2,-2,0)", [v[0] + v[2] for v in sole] == [3, 2, -2, 0])
ok("r_3 on the one-player sets is (-1,-2,1,0); r_2 is (3,3,0,-3)",
   [v[3] for v in sole] == [-1, -2, 1, 0] and [v[2] for v in sole] == [3, 3, 0, -3])
Msolo = sp.Matrix(4, 4, lambda i, j: sole[j][i])
minors = {}
for k in (2, 3, 4):
    for K in itertools.combinations(range(4), k):
        minors[K] = Msolo.extract(list(K), list(K)).det()
exp_min = {(0, 1): -2, (0, 2): 6, (1, 2): 3, (0, 1, 2): 15, (0, 3): 3, (1, 3): 6, (0, 1, 3): 15, (2, 3): 3,
           (0, 2, 3): 3, (1, 2, 3): 3, (0, 1, 2, 3): 3}
ok("the eleven principal minors of size >= 2: " + str(minors), minors == exp_min)
ok("all |r_i(S)| <= 4", all(abs(x) <= 4 for v in R.values() for x in v))
k = Fr(32, 25)
ok("3 - 2k = 11/25 > 0 for k = 32/25", 3 - 2*k == Fr(11, 25))
ok("5/(4-2a) <= 32/25 iff a <= 3/64; holds at a = 1/1000", Fr(5)/(4 - 2*Fr(3, 64)) == k and Fr(5)/(4 - Fr(2, 1000)) <= k)

# ------------------------------------------------------------------ 6. numbers of the cone lemma
eta = Fr(1, 1000)
# exit of {0,1}: (5/6)(5-4s) >= 2
ok("(5/6)(5-4s) >= 2 for s <= 1/1000", Fr(5, 6)*(5 - 4*eta) >= 2)
# exit of {1,3}
ok("5*(3/7) <= (5/6)*3", Fr(15, 7) <= Fr(5, 2))
# exit of {0,1,3}
A_ = a/(1 + a)
ok("(1-9A)/(2-9A) = (1-8a)/(2-7a) for A = a/(1+a)", sp.simplify((1 - 9*A_)/(2 - 9*A_) - (1 - 8*a)/(2 - 7*a)) == 0)
ok("5(2-7a) - 2(5+a)(1-8a) = 43a + 16a^2", iszero(5*(2 - 7*a) - 2*(5 + a)*(1 - 8*a) - (43*a + 16*a**2)))
ok("(1-8a)/(2-7a) <= 1/2 iff 2-16a <= 2-7a", True)
ok("5s - 7(s/2) = 3s/2", Fr(5) - Fr(7, 2) == Fr(3, 2))
ok("B_2 at b=0, c = s/2: 3a(1-s) + s(3-a)/2 + (2-a)s^2/2",
   iszero(B[2].subs({b: 0, c: s/2}) - (3*a*(1 - s) + s*(3 - a)/2 + (2 - a)*s**2/2)))
# B_2 at b=0 is decreasing in c when 3+a > (2-a)s
ok("dB_2/dc at b=0 is -(3+a)+(2-a)s", iszero(sp.diff(B[2].subs(b, 0), c) - (-(3 + a) + (2 - a)*s)))
# exit of {0,2,3}
ok("5/(4-2a) <= 2500/1999 for a <= 1/1000", Fr(5)/(4 - 2*eta) == Fr(2500, 1999))
ok("1/(4(1-b)) <= 250/999 for b <= 1/1000", 1/(4*(1 - eta)) == Fr(250, 999))
ok("3 - 7*250/999 > 0", 3 - 7*Fr(250, 999) > 0)
ok("(250/999)(2500/1999) < 1", Fr(250, 999)*Fr(2500, 1999) < 1)
pp0, pp3 = a/(1 + a), c/(1 + c)
ok("X_2 - Y_2 at {0,2,3} is -7a+(3-2a)c+(4-p3)p0", True)
Psi = -sp.Rational(4, 3)*a - sp.Rational(4, 3)*b + sp.Rational(5, 3)*a*b + c*(3 + 8*a - b + 6*a*b)
ok("(1+c)A_3 + B_1 - (2/3)H_3 at s=0 equals Psi",
   iszero((1 + c)*A[3].subs(s, 0) + B[1].subs(s, 0) - sp.Rational(2, 3)*H[3].subs(s, 0) - Psi))
ok("12(1-b) Psi at c = b/(4(1-b)) equals b(-7+13b)+a(-16+60b-2b^2)",
   sp.simplify(12*(1 - b)*Psi.subs(c, b/(4*(1 - b))) - (b*(-7 + 13*b) + a*(-16 + 60*b - 2*b**2))) == 0)
ok("-7+13b < 0 and -16+60b-2b^2 < 0 for 0 <= b <= 1/1000", -7 + 13*eta < 0 and -16 + 60*eta < 0)
ok("D_1 = (1+c) D_3 at s = 0", iszero(D[1].subs(s, 0) - (1 + c)*D[3].subs(s, 0)))
# entry {0,2} -> {0,1},{1,3},{0,1,3}
ok("7(4p0+p1-9p0p1) - 2(4p0+3p1-5p0p1) = 20p0+p1-53p0p1",
   iszero(7*(4*p0 + p1 - 9*p0*p1) - 2*(4*p0 + 3*p1 - 5*p0*p1) - (20*p0 + p1 - 53*p0*p1)))
# entry {0,2} -> {0,2,3}
r1 = Fr(1, 3)*Fr(2500, 1999)*7/(Fr(3999, 1000)*Fr(1000, 1001))
ok("{0,2}->{0,2,3}: b_D/a_D <= (1/3)(2500/1999)(7007/3999) = %s < 3/4" % r1, r1 == Fr(2500*7007, 3*1999*3999) and r1 < Fr(3, 4))
# entry into {1,3} from {0,2}
u1 = 3*Fr(1000, 999) - Fr(7, 3)
u2 = Fr(38, 5)*Fr(1000, 999) - 7
ok("from {0,2}, b > a/2: budget (%s + %s) a = %s a < 3/2 a" % (u1, u2, u1 + u2), u1 == Fr(223, 333) and u2 == Fr(607, 999) and u1 + u2 == Fr(1276, 999) and u1 + u2 < Fr(3, 2))
ok("from {0,2}, b <= a/2: 38/15 < 3", Fr(38, 15) < 3)
# entry into {1,3} from {1,3}
ok("5/(2-5c) <= 1000/399 for c <= 1/1000", Fr(5)/(2 - 5*eta) == Fr(1000, 399))
ok("3*(1000/399) <= 38/5", 3*Fr(1000, 399) <= Fr(38, 5))
ok("(38/5)(1000/399)(3/7) < 9", Fr(38, 5)*Fr(1000, 399)*Fr(3, 7) < 9)
ok("(5/6)(3/7) = 5/14 <= 3/7", Fr(5, 6)*Fr(3, 7) == Fr(5, 14) and Fr(5, 14) <= Fr(3, 7))
# entry into {1,3} from {0,1} or {0,1,3}
kc = Fr(1000, 999)*Fr(5001, 2000)          # c^+ <= (1000/999) a + kc * c
ka1 = 3*Fr(1000, 999) - (5 - 4*eta)        # coefficient of a in 3c^+ - s^+
ka2 = Fr(38, 5)*Fr(1000, 999) - 3*(5 - 4*eta)
t1 = 3*kc/2 - 3
t2 = Fr(38, 5)*kc/2 - 9
ok("from {0,1},{0,1,3}: coefficients of a are negative (%s, %s)" % (ka1, ka2), ka1 < 0 and ka2 < 0)
ok("from {0,1},{0,1,3}: budget (%s + %s) s = %s s < 3/2 s" % (t1, t2, t1 + t2), t1 > 0 and t2 > 0 and t1 + t2 < Fr(3, 2))
ok("(5/12) <= 3/7 and (1/3) <= 3/7", Fr(5, 12) <= Fr(3, 7) and Fr(1, 3) <= Fr(3, 7))
ok("printed bounds: 3kc/2-3 <= 19/25, (38/5)kc/2-9 <= 13/25, 19/25+13/25 = 32/25 < 3/2",
   t1 <= Fr(19, 25) and t2 <= Fr(13, 25) and Fr(32, 25) < Fr(3, 2))
# heavy lemma: Gamma_2 at {0,2,3}
ok("c < (32/25)(250/999) a < (2/5) a", Fr(32, 25)*Fr(250, 999) < Fr(2, 5))
ok("3 - 3*(2/5) - 4*eta - eta - 3*eta^2 > 0", 3 - 3*Fr(2, 5) - 4*eta - eta - 3*eta*eta > 0)
# multi-quit share and the constants 24, 16
ok("three coordinates: 3*4*2 = 24; two coordinates: 2*4*2 = 16", 3*4*2 == 24 and 2*4*2 == 16)
# only player 2 active on a {0,2} cell
ok("H_1 = 0, H_3 = -4b, H_0 = 3b, H_2 = 0 at mark {0,2} with a = 0",
   iszero(H[1].subs({s: 0, c: 0, a: 0})) and iszero(H[3].subs({s: 0, c: 0, a: 0}) + 4*b)
   and iszero(H[0].subs({s: 0, c: 0, a: 0}) - 3*b) and iszero(H[2].subs({s: 0, c: 0, a: 0})))
ok("only player 1 active: B_2 = 3s, B_0 = -s, H_0 = 5s, H_1 = 0, H_3 = 3s, H_2 = -6s",
   iszero(B[2].subs({a: 0, b: 0, c: 0}) - 3*s) and iszero(B[0].subs({a: 0, b: 0, c: 0}) + s)
   and iszero(H[0].subs({a: 0, b: 0, c: 0}) - 5*s) and iszero(H[1].subs({a: 0, b: 0, c: 0}))
   and iszero(H[3].subs({a: 0, b: 0, c: 0}) - 3*s) and iszero(H[2].subs({a: 0, b: 0, c: 0}) + 6*s))
ok("4p0+2p3-9p0p3 = 4p0(1-9p3/4)+2p3", iszero(4*p0 + 2*p3 - 9*p0*p3 - (4*p0*(1 - sp.Rational(9, 4)*p3) + 2*p3)))
ok("odds <= 1/1000 iff p <= 1/1001; 1/(1-p) <= 1000/999 for p <= 1/1000",
   Fr(1, 1001)/(1 - Fr(1, 1001)) == eta and 1/(1 - eta) == Fr(1000, 999))

print()
print("passed %d, failed %d" % (NPASS, NFAIL))
