# Section 6: the stored profile with 12,309 dates per period (48-bit dyadic probabilities).
# (1) it is the member N=18 with 4096 dates on each single-player stretch, rounded to multiples of 2^-48;
# (2) regret of every player at EVERY phase, enclosed rigorously: the data of each date are exact, the
#     recursions of Proposition 1 of the methods paper are run in interval arithmetic with outward rounding
#     to multiples of 2^-PREC.
# usage: python3 example_long_instance.py payoffs_201_2.json profile_period12309.json
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import game201 as g
from seed_family import *

g.load(sys.argv[1])
d = json.load(open(sys.argv[2], encoding="utf-8"))
rows = d["rows"]
L = len(rows)
assert L == d["period_length"] == 12309
P = [[Fr(x) for x in row] for row in rows]
assert all((x*2**48).denominator == 1 and 0 <= x < 1 for row in P for x in row)
# original rewards in the file equal the table
assert [[Fr(x) - 1 for x in r] for r in d["original_rewards"]] == [list(g.R[frozenset(i for i in range(4) if (m >> i) & 1)]) for m in range(1, 16)]

# (1) comparison with the family member
dl = simplest_between(DM, DP)
pf = profile(dl, 18, None, msteps=[4096, 4096, 4096])
Pf = pf["P"]
assert len(Pf) == L
start = pf["lab"].index("s0:1")
rot = Pf[start:] + Pf[:start]
maxdiff = max(abs(rot[s][j] - P[s][j]) for s in range(L) for j in range(4))
zero_same = all((rot[s][j] == 0) == (P[s][j] == 0) for s in range(L) for j in range(4))
print("stored profile = member N=18, 4096 dates per stretch, rotated to start at the player-0 stretch")
print("  largest difference of a probability: %.4e  (2^-49 = %.4e); zero pattern identical: %s" % (float(maxdiff), 2.0**-49, zero_same))
assert maxdiff <= Fr(1, 2**49) + Fr(1, 10**20) and zero_same
print("  largest probability on a single-player stretch: %.6e" % float(max(max(r) for r, l in zip(Pf, pf["lab"]) if l[0] == "s")))

# (2) rigorous enclosures
PREC = 640
ONE = 1 << PREC


def ex(x):
    x = Fr(x) * ONE
    assert x.denominator == 1
    return int(x)


def mul_exact(a, iv):          # a exact (scaled int), iv = (lo, hi) scaled ints
    lo, hi = iv
    if a >= 0:
        return ((a*lo) >> PREC, -((-(a*hi)) >> PREC))
    return ((a*hi) >> PREC, -((-(a*lo)) >> PREC))


def add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def sub(x, y):
    return (x[0] - y[1], x[1] - y[0])


def div_pos(x, y):             # x / y, y = (lo, hi) with lo > 0
    assert y[0] > 0
    lo = (x[0]*ONE)//y[1] if x[0] >= 0 else (x[0]*ONE)//y[0]
    hi = -((-x[1]*ONE)//y[0]) if x[1] >= 0 else -((-x[1]*ONE)//y[1])
    return (lo, hi)


def imax(x, y):
    return (max(x[0], y[0]), max(x[1], y[1]))


def pt(a):
    return (a, a)


def dec(n, digs=40):           # scaled int -> decimal string (truncated toward -infinity)
    sgn = "-" if n < 0 else ""
    n = abs(n)
    return sgn + str(n >> PREC) + "." + str(((n & (ONE - 1)) * 10**digs) >> PREC).zfill(digs)


regs = []
for i in range(4):
    Q = [ex(g.quit_value(i, P[s])) for s in range(L)]
    mu = [ex(g.cont_reward(i, P[s])) for s in range(L)]
    la = [ex(g.lam(i, P[s])) for s in range(L)]
    gs = [ex(P[s][i]*g.quit_value(i, P[s]) + (1 - P[s][i])*g.cont_reward(i, P[s])) for s in range(L)]
    lb = [ex((1 - P[s][i])*g.lam(i, P[s])) for s in range(L)]
    # deviator's lap
    Pi = pt(ONE); Th = pt(0); bestU = None
    for s in range(L):
        U = add(Th, mul_exact(Q[s], Pi))
        bestU = U if bestU is None else imax(bestU, U)
        Th = add(Th, mul_exact(mu[s], Pi))
        Pi = mul_exact(la[s], Pi)
    nu = div_pos(Th, sub(pt(ONE), Pi))
    W = imax(bestU, nu)
    W0 = W
    # honest lap
    Pb = pt(ONE); Tb = pt(0)
    for s in range(L):
        Tb = add(Tb, mul_exact(gs[s], Pb))
        Pb = mul_exact(lb[s], Pb)
    V = div_pos(Tb, sub(pt(ONE), Pb))
    V0 = V
    reg = [None]*L
    reg[0] = sub(W0, V0)
    for s in range(L - 1, 0, -1):
        V = add(pt(gs[s]), mul_exact(lb[s], V))
        W = imax(pt(Q[s]), add(pt(mu[s]), mul_exact(la[s], W)))
        reg[s] = sub(W, V)
    # closing the cycle: one more step must reproduce the enclosures of phase 0 (consistency check)
    Vc = add(pt(gs[0]), mul_exact(lb[0], V)); Wc = imax(pt(Q[0]), add(pt(mu[0]), mul_exact(la[0], W)))
    assert Vc[0] <= V0[1] and V0[0] <= Vc[1] and Wc[0] <= W0[1] and W0[0] <= Wc[1]
    regs.append(reg)
    print("player %d: opponents' survival of one period in [%s, %s]" % (i, dec(Pi[0], 12), dec(Pi[1], 12)))
    print("   regret at phase 0 of the stored rotation in [%s, %s]" % (dec(reg[0][0]), dec(reg[0][1])))
    m = max(range(L), key=lambda s: reg[s][0])
    print("   largest regret over all phases: phase %d, in [%s, %s], width < 2^-%d" % (m, dec(reg[m][0]), dec(reg[m][1]), PREC - (reg[m][1] - reg[m][0]).bit_length()))
lo = max(regs[i][s][0] for i in range(4) for s in range(L))
hi = max(regs[i][s][1] for i in range(4) for s in range(L))
print("maximum over players, phase 0 of the stored rotation: in [%s, %s]" % (dec(max(regs[i][0][0] for i in range(4))), dec(max(regs[i][0][1] for i in range(4)))))
print("maximum over players and all 12309 phases: in [%s, %s]" % (dec(lo), dec(hi)))
print("below 1/100000:", hi * 100000 < ONE)
h = max(max(r) for r, l in zip(Pf, pf["lab"]) if l[0] == "s")
print("bound by the argument of Section 6 for the profile before rounding, N=18, h = largest probability on a single-player stretch (%.6e): 4h + 20(2/5)^18 = %.6e" % (float(h), float(4*h + 20*Fr(2, 5)**18)))
