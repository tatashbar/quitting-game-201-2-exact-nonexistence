# Polynomials of Game 201/2 in the odds of the players (exact arithmetic with sympy).
# Players 0,1,2,3.  A coalition is coded by the bit mask m = sum 2^i.
import json, itertools, os
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
JSON = os.path.join(HERE, "payoffs_201_2.json")

def load():
    d = json.load(open(JSON))
    orig = d["masks1_to_15_original"]
    return {m: tuple(x - 1 for x in orig[m - 1]) for m in range(1, 16)}

R = load()
N = 4
z = sp.symbols("z0 z1 z2 z3", nonnegative=True)
a, s, b, c = z   # odds of players 0,1,2,3

def mask_of(E):
    return sum(1 << j for j in E)

def subsets(S):
    S = list(S)
    for k in range(len(S) + 1):
        for E in itertools.combinations(S, k):
            yield E

def A(i, zz=z):
    oth = [j for j in range(N) if j != i]
    tot = 0
    for E in subsets(oth):
        t = R[mask_of(E) | (1 << i)][i]
        for j in E:
            t = t * zz[j]
        tot += t
    return sp.expand(tot)

def B(i, zz=z):
    oth = [j for j in range(N) if j != i]
    tot = 0
    for E in subsets(oth):
        if not E:
            continue
        t = R[mask_of(E)][i]
        for j in E:
            t = t * zz[j]
        tot += t
    return sp.expand(tot)

def Di(i, zz=z):
    t = 1
    for j in range(N):
        if j != i:
            t = t * (1 + zz[j])
    return t

def D(zz=z):
    t = 1
    for j in range(N):
        t = t * (1 + zz[j])
    return t

def H(i, zz=z):
    return sp.expand(A(i, zz) - B(i, zz))

def restrict(expr, mask):
    """set the odds of the players outside the support to zero"""
    sub = {z[j]: 0 for j in range(N) if not (mask >> j) & 1}
    return sp.expand(expr.subs(sub))

def odds_to_prob(expr, P):
    """substitute z_j = P_j/(1-P_j)"""
    return sp.simplify(expr.subs({z[j]: P[j] / (1 - P[j]) for j in range(N)}, simultaneous=True))

if __name__ == "__main__":
    for m in range(1, 16):
        print(m, R[m])
    for i in range(N):
        print("A%d =" % i, A(i))
        print("B%d =" % i, B(i))
        print("H%d =" % i, H(i))
