# Section 6: exact regret at every phase of profiles of the family (recursion of Proposition 1 of the
# methods paper), the worked instance, and the uniqueness of the root in the bracket.
# usage: python3 example_worked_instance.py payoffs_201_2.json
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import game201 as g
from seed_family import *

g.load(sys.argv[1])


def dec(x, n=12):
    x = Fr(x); sgn = "-" if x < 0 else ""; x = abs(x)
    ip = x.numerator // x.denominator
    fp = x - ip
    return sgn + str(ip) + "." + str((fp.numerator * 10**n) // fp.denominator).zfill(n)


dl = simplest_between(DM, DP)
sd = seed(dl)
print("delta =", dl, "=", dec(dl, 30))
print("R(delta) =", float(sd["R"]))
rows = []
for (N, h) in ((1, Fr(1, 2)), (2, Fr(1, 100)), (4, Fr(1, 50)), (8, Fr(1, 100)), (12, Fr(1, 400)), (20, Fr(1, 2000))):
    pf = profile(dl, N, h)
    P = pf["P"]; L = len(P)
    V, Wb, reg, info = regret_all_phases(P)
    mx = max((reg[i][s], i, s) for i in range(4) for s in range(L))
    mx0 = max(reg[i][0] for i in range(4))
    bound = 4*h + 20*Fr(2, 5)**N + 300*abs(sd["R"])
    # honest value against trial value: U_k - W_k = rho(k) D/(1-Q)
    assert mx[0] <= bound
    assert all(1 - info[i]["Lam"] >= Fr(1, 300) for i in range(4))
    print("N=%d h=%s period=%d steps=%s  max regret all phases=%s (player %d, phase %d, %s)  at phase 0=%s  bound=%s"
          % (N, h, L, pf["ms"], dec(mx[0], 10), mx[1], mx[2], pf["lab"][mx[2]], dec(mx0, 10), dec(bound, 10)))
    if (N, h) == (8, Fr(1, 100)):
        keep = (pf, V, Wb, reg, info, mx)

pf, V, Wb, reg, info, mx = keep
P = pf["P"]; L = len(P)
print()
print("WORKED INSTANCE N=8, h=1/100, period", L)
print("exact maximal regret =", mx[0].numerator.bit_length(), "bit numerator; decimal", dec(mx[0], 30))
print("phase  label   p0          p1          p2          p3          regret0      regret1      regret2      regret3")
for s in range(L):
    print("%3d  %-6s %s %s" % (s, pf["lab"][s], " ".join(dec(x, 9) for x in P[s]), " ".join(dec(reg[i][s], 10) for i in range(4))))
print("honest values at phase 0:", [dec(V[i][0], 12) for i in range(4)])
print("trial value at phase 0  :", [dec(x, 12) for x in pf["W"][0]])
print("max regret per player over phases:", [dec(max(reg[i]), 12) for i in range(4)])
print("survival of one period, honest:", dec(1 - (1 - info[0]["Lamb"]), 8), " opponents of i:", [dec(info[i]["Lam"], 8) for i in range(4)])
Dv = [Cn(sd, 8)[i] - pf["W"][0][i] for i in range(4)]
print("seam discrepancy:", [float(x) for x in Dv])
Qh = info[0]["Lamb"]
# identity U_0 = W_0 + D/(1-Q)
assert all(V[i][0] == pf["W"][0][i] + Dv[i]/(1 - Qh) for i in range(4))
print("identity V_0 = W_0 + D/(1-Q): exact")

# uniqueness of the root in the bracket
import sympy as sp
x = sp.symbols("x")
sdx = seed(x)
Rx = sp.together(sdx["R"])
num, den = sp.fraction(sp.cancel(Rx))
num = sp.Poly(num, x); den = sp.Poly(den, x)
print("degree of numerator, denominator of R:", num.degree(), den.degree())
fac = sp.factor_list(num.as_expr())
print("numerator factors (degree, multiplicity):", [(sp.Poly(f, x).degree(), m) for f, m in fac[1]], "constant", fac[0])
lo = sp.Rational(DM.numerator, DM.denominator); hi = sp.Rational(DP.numerator, DP.denominator)
print("roots of the numerator in [d-, d+]:", num.count_roots(lo, hi))
print("roots of the denominator in [0, 1/100]:", den.count_roots(0, sp.Rational(1, 100)))
big = [f for f, m in fac[1] if sp.Poly(f, x).degree() > 1]
print("irreducible factor of degree", sp.Poly(big[0], x).degree(), "has", sp.Poly(big[0], x).count_roots(lo, hi), "root in the bracket")
