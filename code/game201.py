# Game 201/2: payoff table and one-date quantities, exact arithmetic.
# Usage: import game201; game201.load(path_to_json)
import json
from fractions import Fraction as Fr
from itertools import combinations

PLAYERS = (0, 1, 2, 3)
R = {}          # R[frozenset] = tuple of 4 Fractions (normalized: own solo 0, never -1)
NEVER = (Fr(-1),) * 4


def load(path, kappa=0):
    d = json.load(open(path, encoding="utf-8"))
    rows = d["masks1_to_15_original"]
    assert len(rows) == 15
    R.clear()
    for m in range(1, 16):
        S = frozenset(i for i in PLAYERS if (m >> i) & 1)
        R[S] = tuple(Fr(x) - 1 for x in rows[m - 1])
    assert d["mask0_never_original"] == [0, 0, 0, 0]
    for i in PLAYERS:
        assert R[frozenset([i])][i] == 0
    if kappa:
        S = frozenset(PLAYERS)
        v = list(R[S])
        v[1] += kappa
        R[S] = tuple(v)
    return R


def subsets(players):
    players = list(players)
    for k in range(len(players) + 1):
        for c in combinations(players, k):
            yield frozenset(c)


def pr(S, p, among):
    """probability that exactly the players of S (subset of among) quit, among 'among'"""
    x = 1
    for j in among:
        x = x * (p[j] if j in S else (1 - p[j]))
    return x


def quit_value(i, p):
    oth = [j for j in PLAYERS if j != i]
    return sum(pr(S, p, oth) * R[S | {i}][i] for S in subsets(oth))


def cont_reward(i, p):
    oth = [j for j in PLAYERS if j != i]
    return sum(pr(S, p, oth) * R[S][i] for S in subsets(oth) if S)


def lam(i, p):
    x = 1
    for j in PLAYERS:
        if j != i:
            x = x * (1 - p[j])
    return x


def honest(p):
    """(absorbed reward vector e, survival s) of one date"""
    e = [0, 0, 0, 0]
    for S in subsets(PLAYERS):
        if S:
            w = pr(S, p, PLAYERS)
            for i in PLAYERS:
                e[i] = e[i] + w * R[S][i]
    s = 1
    for j in PLAYERS:
        s = s * (1 - p[j])
    return e, s


def H(i, om):
    """threshold polynomial H_i in the odds om (dict or list)"""
    oth = [j for j in PLAYERS if j != i]
    tot = 0
    for S in subsets(oth):
        if not S:
            continue
        w = 1
        for j in S:
            w = w * om[j]
        tot = tot + w * (R[S | {i}][i] - R[S][i])
    return tot


def Anum(i, om):
    """numerator of the quit value: Q_i = Anum_i / prod_{j != i}(1+om_j)"""
    oth = [j for j in PLAYERS if j != i]
    tot = 0
    for S in subsets(oth):
        w = 1
        for j in S:
            w = w * om[j]
        tot = tot + w * R[S | {i}][i]
    return tot


def Bnum(i, om):
    oth = [j for j in PLAYERS if j != i]
    tot = 0
    for S in subsets(oth):
        if not S:
            continue
        w = 1
        for j in S:
            w = w * om[j]
        tot = tot + w * R[S][i]
    return tot
