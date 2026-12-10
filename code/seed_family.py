# Section 6: the cycle of values as rational functions of the parameter delta, the profiles, and the exact
# regret of a periodic profile (recursion of Proposition 1 of the methods paper).
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import game201 as g

DM = Fr(17701336629949856211112703, 6044629098073145873530880000)
DP = Fr(35402673259899712422225407, 12089258196146291747061760000)


class Iv:
    """closed interval with exact rational end points"""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        self.lo = Fr(lo)
        self.hi = Fr(lo if hi is None else hi)
        assert self.lo <= self.hi

    @staticmethod
    def c(x):
        return x if isinstance(x, Iv) else Iv(x)

    def __add__(self, o):
        o = Iv.c(o); return Iv(self.lo + o.lo, self.hi + o.hi)
    __radd__ = __add__

    def __neg__(self):
        return Iv(-self.hi, -self.lo)

    def __sub__(self, o):
        o = Iv.c(o); return Iv(self.lo - o.hi, self.hi - o.lo)

    def __rsub__(self, o):
        return Iv.c(o) - self

    def __mul__(self, o):
        o = Iv.c(o)
        c = (self.lo*o.lo, self.lo*o.hi, self.hi*o.lo, self.hi*o.hi)
        return Iv(min(c), max(c))
    __rmul__ = __mul__

    def __truediv__(self, o):
        o = Iv.c(o)
        assert o.lo > 0 or o.hi < 0, "division by an interval containing 0"
        return self * Iv(1/o.hi, 1/o.lo)

    def __rtruediv__(self, o):
        return Iv.c(o) / self

    def __pow__(self, n):
        r = Iv(1)
        for _ in range(n):
            r = r * self
        return r

    def __repr__(self):
        return "[%.12g, %.12g]" % (float(self.lo), float(self.hi))


def seed(dl):
    """all quantities of the cycle as functions of delta (Fraction or Iv)"""
    s = {}
    E = 30 - 30*dl - 12*dl*dl
    q = (83*dl - 11*dl*dl)/E
    o0 = 4*dl*(15*dl + 2)/E
    o1 = 7*dl/(5 + 6*dl)
    o3 = dl
    z = 3*q/(1 - q)
    c0 = (4*o1 - 4*o3 + 4*o1*o3)/((1 + o1)*(1 + o3))
    t = (4*o0 + 2*o3 - 3*o0*o3)/((1 + o0)*(1 + o3))
    w = (4*o0 + o1 - 4*o0*o1)/((1 + o0)*(1 + o1))
    sA = 1/((1 + o0)*(1 + o1)*(1 + o3))
    F0 = c0 + t - w/2 - t*w/26
    S = 6/((3 + t)*(2 + w))
    A = S*F0
    v = (3*z - 3*A + 4*A*z)/(1 - 3*A)
    x2 = 3*q + (1 - q)*v
    H2 = -7*o0 - 6*o1 + 3*o3 + o0*o1 - 2*o0*o3 + 2*o1*o3 - o0*o1*o3
    c2 = sA*(x2 + 3*o0 + 3*o1 - 3*o3 - 3*o0*o1 - o0*o3 + 2*o1*o3 - o0*o1*o3)
    F2 = c2 - t + 3*w/2 + 3*t*w/26
    B2 = S*F2
    ret2 = 3*(v + z)/(3 - 3*v - 4*z)
    Rr = B2 - ret2
    th0 = v/3
    th2 = (v + 3*z)/(3 - v)
    th3 = (v + z)/(3 - 2*v - 3*z)
    s.update(E=E, q=q, o0=o0, o1=o1, o3=o3, z=z, c0=c0, t=t, w=w, sA=sA, F0=F0, S=S, A=A, v=v, x2=x2, H2=H2,
             c2=c2, F2=F2, B2=B2, ret2=ret2, R=Rr, th0=th0, th2=th2, th3=th3)
    return s


def tn_wn(t, w, n):
    al = Fr(2, 5)**n
    be = Fr(1, 3)**n
    return 3*t*al/(3 + t - t*al), 2*w*be/(2 + w - w*be)


def Cn(sd, n):
    """value C_n before the n-th {1,3} date, counted backward from the {0,1,3} date"""
    t, w = sd["t"], sd["w"]
    al = Fr(2, 5)**n; be = Fr(1, 3)**n
    tn, wn = tn_wn(t, w, n)
    Sn = 6/((3 + t - t*al)*(2 + w - w*be))
    return [Sn*sd["F0"] - tn + wn/2 + tn*wn/26, -tn, Sn*sd["F2"] + tn - 3*wn/2 - 3*tn*wn/26, wn]


def ceil_fr(x):
    return -((-x.numerator)//x.denominator)


def steps(theta, h):
    """smallest integer m >= 1 with m h (1-theta) >= theta (1-h)"""
    m = ceil_fr(theta*(1 - h)/(h*(1 - theta)))
    return max(1, m)


def profile(dl, N, h, msteps=None):
    """the periodic profile: list of probability vectors (phase 0 first), list of trial values W_k
    (value before phase k), and labels.  dl must be a Fraction."""
    sd = seed(dl)
    P = []; W = []; lab = []
    z0 = Fr(0)
    v, z, q = sd["v"], sd["z"], sd["q"]
    # end of the return = trial value at the seam
    Wseam = [(3*z - v)/(3 - 3*v - 4*z), z0, 3*(v + z)/(3 - 3*v - 4*z), z0]
    # phases 0..N-1: {1,3} dates with index n = N-1,...,0
    for k in range(N):
        n = N - 1 - k
        tn, wn = tn_wn(sd["t"], sd["w"], n)
        P.append([z0, wn/(3 + wn), z0, tn/(5 + tn)])
        W.append(Wseam if k == 0 else Cn(sd, n + 1))
        lab.append("13:%d" % n)
    # {0,1,3}
    o = [sd["o0"], sd["o1"], z0, sd["o3"]]
    P.append([x/(1 + x) for x in o]); W.append(Cn(sd, 0) if N > 0 else Wseam); lab.append("013")
    X = [z0, -2*q, sd["x2"], 2*q]
    T = [z0, -2*q/(2 - q), (2*(1 - q)*v + 3*q)/(2 - q), 5*q/(2 - q)]
    Z = [z0, z0, v, z]
    P.append([q/2, z0, z0, z0]); W.append(X); lab.append("0a")
    P.append([q/(2 - q), z0, z0, z0]); W.append(T); lab.append("0b")
    M = [[g.R[frozenset([j])][i] for i in range(4)] for j in range(4)]
    cur = Z
    ms = []
    for idx, (j, th) in enumerate(((0, sd["th0"]), (2, sd["th2"]), (3, sd["th3"]))):
        m = steps(th, h) if msteps is None else msteps[idx]
        ms.append(m)
        end = [M[j][i] + (cur[i] - M[j][i])/(1 - th) for i in range(4)]
        for k in range(1, m + 1):
            qk = th/(m - (k - 1)*th)
            pv = [z0]*4; pv[j] = qk
            # value before substep k: survival of the first k-1 substeps is (m-(k-1)th)/m
            sv = (m - (k - 1)*th)/m
            W.append([M[j][i] + (cur[i] - M[j][i])/sv for i in range(4)])
            P.append(pv); lab.append("s%d:%d" % (j, k))
        cur = end
    assert cur == Wseam, "the return does not end at the seam value"
    return dict(P=P, W=W, lab=lab, sd=sd, ms=ms, Wseam=Wseam)


def stage_data(P):
    L = len(P)
    Q = [[g.quit_value(i, P[s]) for s in range(L)] for i in range(4)]
    mu = [[g.cont_reward(i, P[s]) for s in range(L)] for i in range(4)]
    la = [[g.lam(i, P[s]) for s in range(L)] for i in range(4)]
    return Q, mu, la


def regret_all_phases(P):
    """Proposition 1 of the methods paper: honest values V[i][s], best values Wb[i][s], regret, all phases."""
    L = len(P)
    Q, mu, la = stage_data(P)
    V = [[None]*L for _ in range(4)]; Wb = [[None]*L for _ in range(4)]
    info = []
    for i in range(4):
        # lap quantities of a deviator who continues
        Lam = Fr(1); The = Fr(0); U = []
        for s in range(L):
            U.append(The + Lam*Q[i][s])
            The += Lam*mu[i][s]; Lam *= la[i][s]
        assert Lam < 1
        nu = The/(1 - Lam)
        W0 = max(max(U), nu)
        # honest
        gs = [P[s][i]*Q[i][s] + (1 - P[s][i])*mu[i][s] for s in range(L)]
        lb = [(1 - P[s][i])*la[i][s] for s in range(L)]
        Lb = Fr(1); Tb = Fr(0)
        for s in range(L):
            Tb += Lb*gs[s]; Lb *= lb[s]
        assert Lb < 1
        V0 = Tb/(1 - Lb)
        V[i][0] = V0; Wb[i][0] = W0
        nxtV, nxtW = V0, W0
        for s in range(L - 1, 0, -1):
            nxtV = gs[s] + lb[s]*nxtV
            nxtW = max(Q[i][s], mu[i][s] + la[i][s]*nxtW)
            V[i][s] = nxtV; Wb[i][s] = nxtW
        # consistency of the cycle
        assert gs[0] + lb[0]*V[i][1 % L] == V0 or L == 1
        assert max(Q[i][0], mu[i][0] + la[i][0]*Wb[i][1 % L]) == W0 or L == 1
        info.append(dict(Lam=Lam, Lamb=Lb, nu=nu))
    reg = [[Wb[i][s] - V[i][s] for s in range(L)] for i in range(4)]
    return V, Wb, reg, info


def simplest_between(lo, hi):
    """simplest fraction strictly between lo and hi (Stern-Brocot)"""
    from math import floor
    def rec(lo, hi):
        fl = floor(lo)
        if fl + 1 < hi:
            return Fr(fl + 1)
        if lo == fl:
            # need x in (fl, hi) with hi <= fl+1: x = fl + 1/y, y > 1/(hi-fl)
            y = floor(1/(hi - fl)) + 1
            return fl + Fr(1, y)
        r = rec(1/(hi - fl), 1/(lo - fl))
        return fl + 1/r
    return rec(Fr(lo), Fr(hi))
