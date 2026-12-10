# Game G_kappa (game 201/2 with kappa added to the reward of player 1 when all four quit): symbolic one-date
# quantities.  Usage: import game_kappa; game_kappa.setup(path_to_json)
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
import game201 as g

a, s, b, c, k = sp.symbols("a s b c kappa", real=True)
OM = [a, s, b, c]
p0, p1, p2, p3 = sp.symbols("p0 p1 p2 p3", real=True)
PP = [p0, p1, p2, p3]
ALL = frozenset(g.PLAYERS)
RK = {}


def setup(path):
    g.load(path)
    RK.clear()
    for S, v in g.R.items():
        RK[S] = [sp.Rational(x.numerator, x.denominator) for x in v]
    RK[ALL][1] = RK[ALL][1] + k
    return RK


def prod(xs):
    r = sp.Integer(1)
    for x in xs:
        r = r * x
    return r


def A(i, om=OM):
    oth = [j for j in g.PLAYERS if j != i]
    return sp.expand(sum(RK[S | {i}][i] * prod(om[j] for j in S) for S in g.subsets(oth)))


def B(i, om=OM):
    oth = [j for j in g.PLAYERS if j != i]
    return sp.expand(sum(RK[S][i] * prod(om[j] for j in S) for S in g.subsets(oth) if S))


def H(i, om=OM):
    return sp.expand(A(i, om) - B(i, om))


def Dm(i, om=OM):
    return prod(1 + om[j] for j in g.PLAYERS if j != i)


def Dall(om=OM):
    return prod(1 + om[j] for j in g.PLAYERS)


def Qp(i, p=PP):
    """payoff of player i from quitting, in the quit probabilities of the others"""
    oth = [j for j in g.PLAYERS if j != i]
    return sp.expand(sum(RK[S | {i}][i] * prod((p[j] if j in S else 1 - p[j]) for j in oth) for S in g.subsets(oth)))


def Cp(i, p=PP):
    """reward collected by player i when it continues, in the quit probabilities of the others"""
    oth = [j for j in g.PLAYERS if j != i]
    return sp.expand(sum(RK[S][i] * prod((p[j] if j in S else 1 - p[j]) for j in oth) for S in g.subsets(oth) if S))


def is_zero(e):
    if isinstance(e, sp.MatrixBase):
        return all(sp.expand(x) == 0 for x in e)
    return sp.expand(e) == 0


class Checker:
    def __init__(self):
        self.bad = 0

    def ok(self, name, cond):
        cond = bool(cond)
        if not cond:
            self.bad += 1
        print(("OK   " if cond else "FAIL ") + name)

    def zero(self, name, e):
        self.ok(name, is_zero(e))

    def done(self):
        print("ALL OK" if self.bad == 0 else "FAILURES: %d" % self.bad)
