# Payoff table of game 201/2 and its polynomials in exact arithmetic (sympy / fractions).
# The table is typed from Table 1 of the paper (normalized rewards) and compared with the JSON
# file payoffs_201_2.json in the folder of this module.
import json, itertools, os
from fractions import Fraction as Fr
import sympy as sp

# normalized rewards r[S] = (r_0, r_1, r_2, r_3), S a frozenset of players
_T = {
 (0,): (0, -2, 3, -1), (1,): (-1, 0, 3, -2), (0, 1): (4, -4, -3, 0), (2,): (-2, -1, 0, 1),
 (0, 2): (1, 1, -4, 0), (1, 2): (-2, -1, -3, 0), (0, 1, 2): (2, 3, -2, -2), (3,): (3, 3, -3, 0),
 (0, 3): (-4, 4, -1, 4), (1, 3): (-2, -2, 2, 1), (0, 1, 3): (4, 3, -1, -4), (2, 3): (4, 2, 0, -3),
 (0, 2, 3): (4, 4, -3, 2), (1, 2, 3): (-3, -4, 4, -3), (0, 1, 2, 3): (0, -4, -2, 2)}
R = {frozenset(k): v for k, v in _T.items()}
NEVER = (-1, -1, -1, -1)

_JSON = os.path.join(os.path.dirname(os.path.abspath(__file__)), "payoffs_201_2.json")
def check_json():
    with open(_JSON, "r", encoding="utf-8") as f:
        d = json.load(f)
    for m, row in enumerate(d["masks1_to_15_original"], start=1):
        S = frozenset(i for i in range(4) if (m >> i) & 1)
        assert tuple(x - 1 for x in row) == R[S], (m, row)
    return True

a, s, b, c = sp.symbols('a s b c', real=True)      # odds of players 0,1,2,3
Z = [a, s, b, c]
p0, p1, p2, p3 = sp.symbols('p0 p1 p2 p3', real=True)
P = [p0, p1, p2, p3]

def subsets(lst):
    for k in range(len(lst) + 1):
        for comb in itertools.combinations(lst, k):
            yield comb

def A_odds(i, z=Z):
    """numerator of the payoff from quitting: D_i Q_i = A_i."""
    oth = [j for j in range(4) if j != i]
    e = 0
    for J in subsets(oth):
        term = sp.Integer(R[frozenset(J) | {i}][i])
        for j in J:
            term = term * z[j]
        e += term
    return sp.expand(e)

def B_odds(i, z=Z):
    """numerator of the rewards collected when i continues and somebody else quits: D_i N_i = B_i + X_i."""
    oth = [j for j in range(4) if j != i]
    e = 0
    for J in subsets(oth):
        if not J:
            continue
        term = sp.Integer(R[frozenset(J)][i])
        for j in J:
            term = term * z[j]
        e += term
    return sp.expand(e)

def D_odds(i, z=Z):
    e = 1
    for j in range(4):
        if j != i:
            e *= (1 + z[j])
    return sp.expand(e)

def H_odds(i, z=Z):
    return sp.expand(A_odds(i, z) - B_odds(i, z))

def Q_prob(i, p=P):
    """payoff from quitting, in the probabilities of the others (multiaffine)."""
    oth = [j for j in range(4) if j != i]
    e = 0
    for J in subsets(oth):
        term = sp.Integer(R[frozenset(J) | {i}][i])
        for j in oth:
            term = term * (p[j] if j in J else (1 - p[j]))
        e += term
    return sp.expand(e)

def F_prob(i, p=P):
    """expected reward of i collected at a date (all four act), zero if nobody quits: unconditional."""
    e = 0
    for J in subsets(range(4)):
        if not J:
            continue
        term = sp.Integer(R[frozenset(J)][i])
        for j in range(4):
            term = term * (p[j] if j in J else (1 - p[j]))
        e += term
    return sp.expand(e)

def score_odds(vec, z=Z):
    """sum over nonempty S of <vec, r(S)> prod_{j in S} z_j  (absorbed score in odds; divide by prod(1+z))."""
    e = 0
    for J in subsets(range(4)):
        if not J:
            continue
        term = sum(sp.nsimplify(vec[i]) * R[frozenset(J)][i] for i in range(4))
        for j in J:
            term = term * z[j]
        e += term
    return sp.expand(e)

def to_odds(expr):
    """substitute p_i = z_i/(1+z_i)."""
    return sp.simplify(expr.subs({P[i]: Z[i] / (1 + Z[i]) for i in range(4)}, simultaneous=True))

def to_prob(expr):
    return sp.simplify(expr.subs({Z[i]: P[i] / (1 - P[i]) for i in range(4)}, simultaneous=True))

# exact one-date step with Fractions: given probabilities p (list of 4 Fractions) and next value X, the value Y
def step(p, X):
    Y = [Fr(0)] * 4
    surv = Fr(1)
    for j in range(4):
        surv *= (1 - p[j])
    for J in subsets(range(4)):
        if not J:
            continue
        pr = Fr(1)
        for j in range(4):
            pr *= p[j] if j in J else (1 - p[j])
        for i in range(4):
            Y[i] += pr * R[frozenset(J)][i]
    return [Y[i] + surv * X[i] for i in range(4)]

def Qnum(i, p):
    oth = [j for j in range(4) if j != i]
    e = Fr(0)
    for J in subsets(oth):
        pr = Fr(1)
        for j in oth:
            pr *= p[j] if j in J else (1 - p[j])
        e += pr * R[frozenset(J) | {i}][i]
    return e

if __name__ == "__main__":
    print("json table agrees:", check_json())
    for i in range(4):
        print("A_%d =" % i, A_odds(i))
        print("B_%d =" % i, B_odds(i))
        print("H_%d =" % i, H_odds(i))
        print("Q_%d =" % i, Q_prob(i))
