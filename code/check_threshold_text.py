# check_threshold_text.py -- exact checks of further statements of Section 5
# (hand proof of "no probability one", the identity for the value after a
# {0,2,3}-date, forms of the polynomials printed in the text).
# Usage: python3 check_threshold_text.py payoffs_201_2.json
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
import game_kappa as kg
from game_kappa import a, s, b, c, k

R = sp.Rational
kg.setup(sys.argv[1])
ch = kg.Checker()
OM = kg.OM
H = [sp.expand(kg.H(i)) for i in range(4)]
A = [sp.expand(kg.A(i)) for i in range(4)]
D = sp.expand(kg.Dall())


def E(i, gamma, zero=()):
    """Row E_i: monomials of H_i that contain omega_j for every j in gamma minus {i}, these factors deleted;
    the odds of the players in `zero` are put to 0."""
    need = [j for j in gamma if j != i]
    poly = sp.Poly(H[i], *OM)
    out = sp.Integer(0)
    for mon, coef in poly.terms():
        if all(mon[j] >= 1 for j in need):
            term = coef
            for j in range(4):
                e = mon[j] - (1 if j in need else 0)
                term = term * OM[j] ** e
            out += term
    out = sp.expand(out)
    for j in zero:
        out = out.subs(OM[j], 0)
    return sp.expand(out)


# the four polynomials as printed in the proof of Lemma th:nocert
ch.zero("H_0 as printed", H[0] - (5*s + 3*b - 7*c + 4*s*b + 6*s*c + 3*s*b*c))
ch.zero("H_1^kappa as printed", H[1] - (-2*a - 5*c + 2*a*b - a*c - 6*b*c + (k - 8)*a*b*c))
ch.zero("H_2 as printed", H[2] - (-7*a - 6*s + 3*c + a*s - 2*a*c + 2*s*c - a*s*c))
ch.zero("H_3 as printed", H[3] - (5*a + 3*s - 4*b - 4*a*s + 2*a*b - 3*s*b + 4*a*s*b))

# implications (1), (3), (4): all rows have one strict sign
for gam in [(1,), (1, 2), (1, 3), (1, 2, 3)]:
    e = E(0, gam)
    ch.ok("(1) Gamma minus {0} = %s: E_0 has positive coefficients" % (gam,), all(co > 0 for co in sp.Poly(e, *OM).coeffs()) and not e.has(k))
for gam in [(0, 2), (0, 1, 2)]:
    e = E(3, gam)
    ch.ok("(3) Gamma minus {3} = %s: E_3 has positive coefficients" % (gam,), all(co > 0 for co in sp.Poly(e, *OM).coeffs()) and not e.has(k))
for gam in [(0, 3), (0, 1, 3)]:
    e = E(2, gam)
    ch.ok("(4) Gamma minus {2} = %s: E_2 has negative coefficients" % (gam,), all(co < 0 for co in sp.Poly(e, *OM).coeffs()) and not e.has(k))

# implication (2) for kappa <= 9
ch.zero("(2) Gamma minus {1} = {0,3}, b = 0: E_1 = -1", E(1, (0, 3), zero=(2,)) + 1)
ch.zero("(2) Gamma = {2,3}: E_0 = 3s", E(0, (2, 3)) - 3*s)
ch.zero("(2) Gamma = {3}: E_1", E(1, (3,)) - (-5 - a - 6*b + (k - 8)*a*b))
ch.zero("(2) Gamma = {3}: E_2", E(2, (3,)) - (3 - 2*a + 2*s - a*s))
ch.zero("(2) E_1 at kappa = 9 equals -5 - a - b(6 - a)", E(1, (3,)).subs(k, 9) - (-5 - a - b*(6 - a)))
ch.ok("(2) d E_1 / d kappa = ab >= 0", sp.expand(sp.diff(E(1, (3,)), k) - a*b) == 0)
ch.zero("(2) root of E_2: 2(2+s) - (3+2s) = 1, so the root is below 2", 2*(2 + s) - (3 + 2*s) - 1)

# the six cases
ch.zero("Gamma = {2}: E_0 = 3 + 4s + 3sc", E(0, (2,)) - (3 + 4*s + 3*s*c))
ch.zero("Gamma = {3}, {0,3}: E_0 = -7 + 6s + 3sb", E(0, (3,)) - (-7 + 6*s + 3*s*b))
ch.zero("Gamma = {0,3}: E_0 (same row)", E(0, (0, 3)) - (-7 + 6*s + 3*s*b))
ch.zero("Gamma = {3}: E_2 = 3 - 2a + 2s - as", E(2, (3,)) - (3 - 2*a + 2*s - a*s))
ch.zero("Gamma = {2,3}: E_2 = 3 - 2a + 2s - as", E(2, (2, 3)) - (3 - 2*a + 2*s - a*s))
ch.zero("Gamma = {2,3}: E_3 = -4 + 2a - 3s + 4as", E(3, (2, 3)) - (-4 + 2*a - 3*s + 4*a*s))
ch.zero("Gamma = {0,1}: E_1", E(1, (0, 1)) - (-2 + 2*b - c + (k - 8)*b*c))
ch.zero("Gamma = {0,1}: E_2 = 1 - c", E(2, (0, 1)) - (1 - c))
ch.zero("Gamma = {0,1}: E_3 = -4 + 4b", E(3, (0, 1)) - (-4 + 4*b))
ch.zero("Gamma = {0,1}: E_1 at b = c = 1 is kappa - 9", E(1, (0, 1)).subs({b: 1, c: 1}) - (k - 9))
ch.zero("Gamma = {0}: E_1 = 2(b-1) - c(1 + (8-kappa) b)", E(1, (0,)) - (2*(b - 1) - c*(1 + (8 - k)*b)))
ch.zero("Gamma = {0}: E_3 = 5 + 2b + 4s(b-1)", E(3, (0,)) - (5 + 2*b + 4*s*(b - 1)))
ch.zero("Gamma = {0}: 1 + (8-kappa) b - (1 - b) = (9 - kappa) b", 1 + (8 - k)*b - (1 - b) - (9 - k)*b)

# text before Lemma th:caps
ch.zero("identity of lem:caps (iii) with kappa",
        R(2, 5)*(5 + a + 6*b + (8 - k)*a*b) - (2 + 2*a*(b - 1)) - (R(12, 5)*a + R(12, 5)*b + (6 - 2*k)/5*a*b))
q1 = kg.Qp(1)
ch.zero("Q_1^kappa at the corner (1/2, 4/7, 4/7)", q1.subs({kg.p0: R(1, 2), kg.p2: R(4, 7), kg.p3: R(4, 7)}) - (8*k - 64)/49)
ch.zero("(S2) -H_1^kappa at c = 2/5", -H[1].subs(c, R(2, 5)) - (2 + R(12, 5)*(a + b - a*b) + 2*(9 - k)/5*a*b))
ch.zero("(S2) d(-H_1^kappa)/dc", sp.diff(-H[1], c) - (5 + a + 6*b + (8 - k)*a*b))
ch.ok("Step 4: (14 + 32c)/(35 + 12c) at c = 2/5 is 134/199", (14 + 32*R(2, 5))/(35 + 12*R(2, 5)) == R(134, 199))

# identity (th:eq:after023) at a date with support {0,2,3}
X0, X2, X3 = [H[i].subs(s, 0) for i in (0, 2, 3)]
ch.zero("value after a {0,2,3}-date",
        -3*(5*X2 + 7*X3) - X0*(28 + 2*X2) - c*(151 - 68*a - (18 - 12*a)*b + (42 - 28*a)*c))
ch.ok("its bracket is positive on a <= 1, b <= 4/3, c >= 0", 151 - 68 - (18 - 12)*R(4, 3) > 0 and 42 - 28 > 0)

# (S4): coefficient of the product of the four odds in lambda
lam = sp.expand(-sum((1 + OM[i])*A[i] - H[i] for i in (1, 2, 3)))   # D Phi(Y) = Phi(X) + lambda at a date with all four active
ch.zero("coefficient of asbc in lambda is 4 - kappa", sp.Poly(lam, *OM).coeff_monomial(a*s*b*c) - (4 - k))
ch.zero("lambda depends on kappa only through -kappa asbc", sp.diff(lam, k) + a*s*b*c)

# Lemma th:recv (ii): the bracket of c
ch.zero("2 + 3a - s(2 - a) at s = 1 is 4a", (2 + 3*a - s*(2 - a)).subs(s, 1) - 4*a)
ch.done()
