# Checks of Section A.13: exact checks (sympy / fractions) of every identity and inequality printed there.
# Uses the table tools appendix_polys.py.  Run:  python3 -I -B check_appendixA_A13_support023.py
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import sympy as sp
import appendix_polys
from appendix_polys import a, s, b, c, p0, p1, p2, p3

NPASS = 0
def check(name, cond):
    global NPASS
    if cond is not True and cond != True:
        print("FAIL:", name)
        raise SystemExit(1)
    NPASS += 1
    print("ok  :", name)

def zero(e):
    return sp.simplify(sp.expand(e)) == 0

R = sp.Rational
assert appendix_polys.check_json()

H = [appendix_polys.H_odds(i) for i in range(4)]
Q = [appendix_polys.Q_prob(i) for i in range(4)]
F = [appendix_polys.F_prob(i) for i in range(4)]

# ---------------------------------------------------------------- Part 1: the conditions at one date
# support {0,2}: odds a, b
sub02 = {s: 0, c: 0}
check("{0,2}: X_0 = H_0 = 3b", zero(H[0].subs(sub02) - 3*b))
check("{0,2}: X_2 = H_2 = -7a", zero(H[2].subs(sub02) + 7*a))
check("{0,2}: H_1 = -2a(1-b)", zero(H[1].subs(sub02) + 2*a*(1 - b)))
# supports {0,2}, {0,2,3}: values of players 0 and 2 in probabilities
check("{0,2,3}: Q_0 = p2 - p3(4 - 7 p2)", zero(Q[0].subs({p1: 0}) - (p2 - p3*(4 - 7*p2))))
check("{0,2,3}: -Q_2 = p0(4 - p3)", zero(-Q[2].subs({p1: 0}) - p0*(4 - p3)))
# support {0,3}
check("{0,3}: Q_0 = -4 p3", zero(Q[0].subs({p1: 0, p2: 0}) + 4*p3))
# support {0,1}
check("{0,1}: Q_0 = 4 p1", zero(Q[0].subs({p2: 0, p3: 0}) - 4*p1))
check("{0,1}: H_0 = 5 s", zero(H[0].subs({b: 0, c: 0}) - 5*s))
# reward of player 2 collected at a date without player 2
u, z = sp.symbols('u z', real=True)       # probabilities of players 0 and 3; s is reused as the probability of player 1
sp1 = sp.Symbol('s1', real=True)          # probability of player 1
F2 = F[2].subs({p2: 0}).subs({p0: u, p1: sp1, p3: z})
F2_text = 3*u + 3*sp1 - 3*z - 9*u*sp1 - u*z + 2*sp1*z + 4*u*sp1*z
check("p2=0: F_2 = 3u+3s-3z-9us-uz+2sz+4usz", zero(F2 - F2_text))
check("{0,1}: F_2 = 3u(1-3s)+3s", zero(F2.subs({z: 0}) - (3*u*(1 - 3*sp1) + 3*sp1)))
check("{1,3}: F_2 = 3(s-z)+2sz", zero(F2.subs({u: 0}) - (3*(sp1 - z) + 2*sp1*z)))
check("{0,1,3}: F_2 = 3(s-z)+2sz+u(3-9s-z+4sz)", zero(F2 - (3*(sp1 - z) + 2*sp1*z + u*(3 - 9*sp1 - z + 4*sp1*z))))
# 3 - 9s - z + 4sz >= 3/4 for 0<=s<=1/4, 0<=z<=2/7 (multiaffine: corners)
cor = [(3 - 9*x1 - x2 + 4*x1*x2) for x1 in (0, R(1, 4)) for x2 in (0, R(2, 7))]
check("3-9s-z+4sz >= 3/4 at the four corners of [0,1/4]x[0,2/7]", min(cor) == R(3, 4))
check("3-9s-z+4sz = (3-9s) - z(1-4s)", zero(3 - 9*sp1 - z + 4*sp1*z - ((3 - 9*sp1) - z*(1 - 4*sp1))))
F0 = F[0].subs({p0: 0, p2: 0}).subs({p1: sp1, p3: z})
check("{1,3}: F_0 = 3z - s - 4sz", zero(F0 - (3*z - sp1 - 4*sp1*z)))
# support {1,3}
check("{1,3}: Q_1 = -2 p3", zero(Q[1].subs({p0: 0, p2: 0}) + 2*p3))
check("{1,3}: Q_3 = p1", zero(Q[3].subs({p0: 0, p2: 0}) - p1))
check("{1,3}: H_1 = -5 c", zero(H[1].subs({a: 0, b: 0}) + 5*c))
check("{1,3}: H_3 = 3 s", zero(H[3].subs({a: 0, b: 0}) - 3*s))
check("{1,3}: Q_0 = 4(p1 - p3 + p1 p3)", zero(Q[0].subs({p2: 0}) - 4*(p1 - p3 + p1*p3)))
check("{1,3}: -Q_2 = p1(3 - 7 p3)", zero(-Q[2].subs({p0: 0}) - p1*(3 - 7*p3)))
# support {0,1,3}: probabilities (u, s1, z), odds (U, S, Z)
U, S, Z, r = sp.symbols('U S Z r', real=True)
x = 4*(sp1 - z + sp1*z)
T = 4*u + 2*z - 9*u*z
W = 4*u + sp1 - 9*u*sp1
sub013p = {p0: u, p1: sp1, p3: z, p2: 0}
check("{0,1,3}: Y_0 = 4(s - z + sz)", zero(Q[0].subs(sub013p) - x))
check("{0,1,3}: -Y_1 = 4u + 2z - 9uz", zero(-Q[1].subs(sub013p) - T))
check("{0,1,3}: Y_3 = 4u + s - 9us", zero(Q[3].subs(sub013p) - W))
sub013o = {a: U, s: S, c: Z, b: 0}
xn = 5*S - 7*Z + 6*S*Z
Tn = 2*U + (5 + U)*Z
Wn = 5*U + 3*S - 4*U*S
check("{0,1,3}: X_0 = 5S - 7Z + 6SZ", zero(H[0].subs(sub013o, simultaneous=True) - xn))
check("{0,1,3}: -X_1 = 2U + (5+U)Z", zero(-H[1].subs(sub013o, simultaneous=True) - Tn))
check("{0,1,3}: X_3 = 5U + 3S - 4US", zero(H[3].subs(sub013o, simultaneous=True) - Wn))
Q2e = Q[2].subs(sub013p)
check("{0,1,3}: Q_2 = -4u - 3s + 5us + z(u + 7s - 8us)", zero(Q2e - (-4*u - 3*sp1 + 5*u*sp1 + z*(u + 7*sp1 - 8*u*sp1))))

# ---------------------------------------------------------------- Part 2: the lemma on a date with support {0,1,3}
check("T - W = z + (1-9u)(z-s)", zero(T - W - (z + (1 - 9*u)*(z - sp1))))
check("W - rT = (1-9u)(s-2rz) - 4(r-1)u - 9ruz", zero(W - r*T - ((1 - 9*u)*(sp1 - 2*r*z) - 4*(r - 1)*u - 9*r*u*z)))
check("T = 4u + z(2-9u)", zero(T - (4*u + z*(2 - 9*u))))
# u <= 3/31 from s(1-9u) >= 4(r-1)u >= (2/3)u and s <= 1/2
check("(1-9u)/2 - (2/3)u = (31/6)(3/31 - u)", zero((1 - 9*u)/2 - R(2, 3)*u - R(31, 6)*(R(3, 31) - u)))
check("4(r-1) >= 2/3 for r >= 7/6", 4*(R(7, 6) - 1) == R(2, 3))
check("U = u/(1-u) at u = 3/31 is 3/28", R(3, 31)/(1 - R(3, 31)) == R(3, 28))
check("u = U/(1+U) >= (28/31)U iff U <= 3/28", zero(U/(1 + U) - R(28, 31)*U - R(28, 31)*U*(R(3, 28) - U)/(1 + U)))
check("9*28/31 = 252/31", 9*R(28, 31) == R(252, 31))
# W' - (6r/5)T' in terms of delta = S - 2rZ - (252/31) r U Z
dl = sp.Symbol('delta', real=True)
lhs = (Wn - R(6, 5)*r*Tn).subs({S: 2*r*Z + R(252, 31)*r*U*Z + dl})
rhs = U*(5 - R(12, 5)*r - R(6, 5)*r*Z) + (3 - 4*U)*dl + r*U*Z*(R(400, 31) + R(1008, 31)*(R(3, 28) - U))
check("W' - (6r/5)T' = U[5 - 12r/5 - (6r/5)Z] + (3-4U)delta + rUZ[400/31 + (1008/31)(3/28 - U)]", zero(lhs - rhs))
check("W' - (6r/5)T' = U[5-12r/5-(6r/5)Z] + (3-4U)S - 6rZ", zero(Wn - R(6, 5)*r*Tn - (U*(5 - R(12, 5)*r - R(6, 5)*r*Z) + (3 - 4*U)*S - 6*r*Z)))
check("5 - 12r/5 - (6r/5)(2/5) = 5 - 72r/25; at r = 3/2 it is 17/25", zero(5 - R(12, 5)*r - R(6, 5)*r*R(2, 5) - (5 - R(72, 25)*r)) and (5 - R(72, 25)*R(3, 2)) == R(17, 25))
check("3 - 4U >= 18/7 at U = 3/28", 3 - 4*R(3, 28) == R(18, 7))
# the x' formula: s = (x/4 + z)/(1+z)
xx = sp.Symbol('x', real=True)
s_of = (xx/4 + z)/(1 + z)
S_of = sp.simplify(s_of/(1 - s_of))
Z_of = z/(1 - z)
xn_of = sp.simplify((5*S + 6*S*Z - 7*Z).subs({S: S_of, Z: Z_of}))
check("S = (x/4 + z)/(1 - x/4)", zero(S_of - (xx/4 + z)/(1 - xx/4)))
check("x' = ((5+8z)x/4 - 2z + z^2)/((1-x/4)(1-z))", zero(xn_of - ((5 + 8*z)*xx/4 - 2*z + z**2)/((1 - xx/4)*(1 - z))))
check("numerator - (3+8z)x/4 = (x - 4z)/2 + z^2", zero((5 + 8*z)*xx/4 - 2*z + z**2 - (3 + 8*z)*xx/4 - ((xx - 4*z)/2 + z**2)))
check("numerator - x = 2zx + (x - 8z)/4 + z^2", zero((5 + 8*z)*xx/4 - 2*z + z**2 - xx - (2*z*xx + (xx - 8*z)/4 + z**2)))
check("x/4 - z = (s - 2z) + sz ; x/4 - 2z = (s - 3z) + sz", zero(x/4 - z - (sp1 - 2*z + sp1*z)) and zero(x/4 - 2*z - (sp1 - 3*z + sp1*z)))
check("1 - x/4 = (1-s)(1+z)", zero(1 - x/4 - (1 - sp1)*(1 + z)))
# T' <= (7/2) T
check("(12/5)(31/28) = 93/35 < 5", R(12, 5)*R(31, 28) == R(93, 35) and R(93, 35) < 5)
check("T - (10/7)u - 2z = 9u(2/7 - z)", zero(T - R(10, 7)*u - 2*z - 9*u*(R(2, 7) - z)))
check("T' = 2U + 5Z + UZ", zero(Tn - (2*U + 5*Z + U*Z)))
check("Z = z/(1-z) <= (7/5)z iff z <= 2/7:  (7/5)z - z/(1-z) = (7/5)z(2/7 - z)/(1-z)", zero(R(7, 5)*z - z/(1 - z) - R(7, 5)*z*(R(2, 7) - z)/(1 - z)))
check("U = u/(1-u) <= (31/28)u iff u <= 3/31", zero(R(31, 28)*u - u/(1 - u) - R(31, 28)*u*(R(3, 31) - u)/(1 - u)))
check("(7/2)((10/7)u + 2z) - ((93/35)u + 7z) = (82/35)u", zero(R(7, 2)*(R(10, 7)*u + 2*z) - (R(93, 35)*u + 7*z) - R(82, 35)*u))

# ---------------------------------------------------------------- Part 3: a date {0,2} followed by a date {0,1,3}
beta = 1 - R(4, 3)*(sp1 - z + sp1*z)          # 1 - b, with 3b = x
check("1 - b = 1 - 4s/3 + (4/3)(1-s)z", zero(beta - (1 - R(4, 3)*sp1 + R(4, 3)*(1 - sp1)*z)))
Phi = sp.expand(3*W - beta*(-Q2e))
check("Phi = 3W - (1-b)(-Q_2) is affine in u", sp.degree(Phi, u) == 1)
check("Phi(u=0) = 3s - (1-b)s(3-7z)", zero(Phi.subs({u: 0}) - (3*sp1 - beta*sp1*(3 - 7*z))))
mq2_half = sp.expand((-Q2e).subs({u: R(1, 2)}))
check("-Q_2 at u=1/2 is 2 + s/2 - (1/2+3s)z", zero(mq2_half - (2 + sp1/2 - (R(1, 2) + 3*sp1)*z)))
check("3W at u=1/2 is 6 - 21s/2", zero(3*W.subs({u: R(1, 2)}) - (6 - R(21, 2)*sp1)))
prod = sp.Poly(sp.expand(beta*mq2_half), z)
c2, c1, c0 = prod.all_coeffs()
check("coefficient of z^2: -(4/3)(1-s)(1/2+3s)", zero(c2 + R(4, 3)*(1 - sp1)*(R(1, 2) + 3*sp1)))
check("coefficient of z: 13/6 - 13s/3 + 10s^2/3", zero(c1 - (R(13, 6) - R(13, 3)*sp1 + R(10, 3)*sp1**2)))
check("13/6 - 13s/3 + 10s^2/3 = (10/3)(s - 13/20)^2 + 91/120", zero(R(13, 6) - R(13, 3)*sp1 + R(10, 3)*sp1**2 - (R(10, 3)*(sp1 - R(13, 20))**2 + R(91, 120))))
check("constant: 2 - 13s/6 - 2s^2/3", zero(c0 - (2 - R(13, 6)*sp1 - R(2, 3)*sp1**2)))
margin = sp.expand(6 - R(21, 2)*sp1 - (c0 + R(2, 7)*c1))
check("6 - 21s/2 - (c0 + (2/7)c1) = (71 - 149s - 6s^2)/21", zero(margin - (71 - 149*sp1 - 6*sp1**2)/21))
check("(71 - 149s - 6s^2)/21 at s = 1/4 is 89/56 (and it decreases in s >= 0)", margin.subs({sp1: R(1, 4)}) == R(89, 56))
check("(71 - 149s - 6s^2)/21 at s = 4/9 is 97/567", margin.subs({sp1: R(4, 9)}) == R(97, 567))
check("3b = 4(s-z+sz) <= 4s", zero(4*sp1 - x - 4*z*(1 - sp1)))

# ---------------------------------------------------------------- Part 4: runs of {1,3} and the constants
check("3a - 7a/3 = 2a/3", 3 - R(7, 3) == R(2, 3))
check("3z - s <= z/5 when s >= (14/5) z", 3 - R(14, 5) == R(1, 5))
check("3a/4 - (1/2) a/(1-a) = a(1-3a)/(4(1-a))", zero(R(3, 4)*a - a/(2*(1 - a)) - a*(1 - 3*a)/(4*(1 - a))))
check("2/3 + 3/4 = 17/12", R(2, 3) + R(3, 4) == R(17, 12))
check("3 - (17/12)(9/16) = 141/64", 3 - R(17, 12)*R(9, 16) == R(141, 64))
check("(6/5)(7/3) = 14/5 ; (6/5)^2 (7/3) = 84/25 > 3", R(6, 5)*R(7, 3) == R(14, 5) and R(6, 5)**2*R(7, 3) == R(84, 25) and R(84, 25) > 3)
check("(3/5)(7/3) = 7/5", R(3, 5)*R(7, 3) == R(7, 5))
check("(6/5)(7/6) = 7/5 ; (6/5)(7/5) = 42/25 >= 3/2 ; (6/5)(3/2) = 9/5 ; (3/5)(14/5) = 42/25 ; (3/5)3 = 9/5",
      R(6, 5)*R(7, 6) == R(7, 5) and R(6, 5)*R(7, 5) == R(42, 25) and R(42, 25) >= R(3, 2)
      and R(6, 5)*R(3, 2) == R(9, 5) and R(3, 5)*R(14, 5) == R(42, 25) and R(3, 5)*3 == R(9, 5))
check("(3/4)*3 = 9/4 ; (3/4)(9/4) = 27/16 > 1", R(3, 4)*3 == R(9, 4) and R(3, 4)*R(9, 4) == R(27, 16))
check("(3/4)(141/64) = 423/256 > 1", R(3, 4)*R(141, 64) == R(423, 256) and R(423, 256) > 1)
check("(7/10)(9/16) = 63/160 ; 9/4 - 63/160 = 297/160 > 1", R(7, 10)*R(9, 16) == R(63, 160) and R(9, 4) - R(63, 160) == R(297, 160))
check("4(7/3 - 1) = 16/3, so 3b >= 16a/3", 4*(R(7, 3) - 1) == R(16, 3))
check("S/Z - s/z = (s/z)(s - z)/(1 - s)", zero((sp1/(1 - sp1))/(z/(1 - z)) - sp1/z - (sp1/z)*(sp1 - z)/(1 - sp1)))
print("\nall %d checks pass" % NPASS)
