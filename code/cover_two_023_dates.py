# The two covers of the computer-assisted lemma of Section A.11 (closed intervals with rational endpoints,
# Python fractions, no floating point).
#
#   python3 cover_two_023_dates.py 13     system (C1): two dates {0,2,3} followed by {1,3};   box in (a, beta, gamma)
#   python3 cover_two_023_dates.py 013    system (C2): two dates {0,2,3} followed by {0,1,3}; box in (a, beta, gamma, delta)
#
# A box is DISCARDED when one of the tests below shows that it contains no solution of the system; a box that
# is not discarded is cut in two halves at the midpoint of one coordinate (coordinates taken in cyclic order,
# starting with a) and both closed halves are examined.  The program ends when no box is left.
# Every quantity is enclosed: for every point of the box the true value lies in the computed interval.
import sys
from fractions import Fraction as Fr

class Iv:
    __slots__ = ("lo", "hi")
    def __init__(self, lo, hi=None):
        self.lo = Fr(lo); self.hi = Fr(lo if hi is None else hi)
        if self.lo > self.hi:
            raise ValueError("empty interval")
    @staticmethod
    def of(x):
        return x if isinstance(x, Iv) else Iv(x)
    def __add__(self, o):
        o = Iv.of(o); return Iv(self.lo + o.lo, self.hi + o.hi)
    __radd__ = __add__
    def __neg__(self):
        return Iv(-self.hi, -self.lo)
    def __sub__(self, o):
        return self + (-Iv.of(o))
    def __rsub__(self, o):
        return Iv.of(o) + (-self)
    def __mul__(self, o):
        o = Iv.of(o)
        v = (self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi)
        return Iv(min(v), max(v))
    __rmul__ = __mul__
    def __truediv__(self, o):
        o = Iv.of(o)
        if not (o.lo > 0 or o.hi < 0):
            raise ZeroDivisionError("denominator interval contains 0")
        return self * Iv(1 / o.hi, 1 / o.lo)
    def __rtruediv__(self, o):
        return Iv.of(o) / self
    def meet(self, lo, hi=None):
        """intersection with [lo, hi] (hi None = +infinity); None if empty"""
        l = max(self.lo, Fr(lo)); h = self.hi if hi is None else min(self.hi, Fr(hi))
        return None if l > h else Iv(l, h)

def predecessor_bound(a, be, ga):
    """Enclosures at the second date: (x, U, W) = (Y_0, -Y_2, Y_3)/a, then the upper bound for -Y_1(t_2)/a that
    player 1 at the first date allows.  Returns ('tag', None) if the box is discarded, (None, bound) otherwise,
    and (None, None) if nothing can be said (the box must be cut)."""
    x = (be - 4 * ga + 4 * a * be * ga) / ((1 + a * be) * (1 + a * ga))
    U = (4 + 3 * a * ga) / ((1 + a) * (1 + a * ga))
    W = (4 - (3 - 2 * a) * be) / ((1 + a) * (1 + a * be))
    W = W.meet(0)
    if W is None or W.hi <= 0:
        return "current value of player 3 at the second date not positive", None
    den = 151 - 2 * a * x + 6 * a * W - 14 * a * U
    if den.lo <= 0:
        return None, None
    num = 35 * U - (49 - 2 * a * x) * W - 15 * x
    if num.hi <= 0:
        return "quadratic has no positive zero", None
    nu = Iv(0, (num / den).hi)                    # 0 < nu <= num/den because 6 a nu^2 >= 0
    mu = (W + 4 * nu) / (5 + 2 * a * nu)
    ka = (3 * nu - x) / 7
    if mu.hi <= 0 or ka.hi <= 0:
        return "odds of the first date not positive", None
    bound = 2 * mu.hi + (5 + (a * mu).hi + 6 * (a * nu).hi + 8 * (a * a * mu * nu).hi) * ka.hi
    return None, bound

def test13(box):
    a, be, ga = [Iv(l, h) for (l, h) in box]
    xo = 3 * be - 7 * ga
    Wo = 5 - (4 - 2 * a) * be
    Uo = 7 - (3 - 2 * a) * ga
    if Wo.hi < Fr(34, 21) or (a * Wo).lo > Fr(1, 4) or (xo + Wo).hi <= 0:
        return "(C1.1)"
    Wo = Wo.meet(Fr(34, 21))
    q1 = (a * Wo).meet(0, Fr(1, 4))               # q_1 = a W0 in (0, 1/4]
    zL = (Wo - xo / 4) / (1 - q1)                 # zeta_L
    if (a * zL).lo > Fr(2, 7):
        return "(C1.2)"
    if (Uo - (3 - 7 * a * zL) * Wo).lo > 0:
        return "(C1.3)"
    Gam = 2 * (1 - a * be) + (5 + a + 6 * a * be + 8 * a * a * be) * ga
    if (zL - Gam / 2).lo > 0:
        return "(C1.4)"
    tag, bound = predecessor_bound(a, be, ga)
    if tag:
        return "(C1.5/6): " + tag
    if bound is None:
        return None
    T = -2 - be + 3 * ga + a * be + 4 * a * ga + 2 * a * be * ga + 4 * a * a * be * ga
    now = (2 * zL - T) / ((1 + a) * (1 + a * be) * (1 + a * ga))
    if now.lo > bound:
        return "(C1.7)"
    return None

def test013(box):
    a, be, ga, de = [Iv(l, h) for (l, h) in box]
    xo = 3 * be - 7 * ga
    Wo = 5 - (4 - 2 * a) * be
    Uo = 7 - (3 - 2 * a) * ga
    if Wo.hi < Fr(19, 12) or (a * Wo).lo > Fr(11, 12) or (xo + Fr(21, 20) * Wo).hi <= 0:
        return "(C2.1)"
    Wo = Wo.meet(Fr(19, 12))
    q1 = (a * de).meet(0, Fr(1, 4))
    if q1 is None:
        return "(C2.2) q_1"
    e = (Wo - de) / (4 - 9 * q1)
    if e.hi <= 0 or (a * e).lo > Fr(1, 6):
        return "(C2.2) q_0"
    e = e.meet(0)
    j = (de - xo / 4) / (1 - q1)
    if j.hi <= 0 or (a * j).lo > Fr(2, 7):
        return "(C2.2) q_3"
    j = j.meet(0)
    q3 = (a * j).meet(0, Fr(2, 7))
    q0 = (a * e).meet(0, Fr(1, 6))
    if q3 is None or q0 is None:
        return "(C2.2)"
    l0 = 4 * e + 3 * de - 5 * q0 * de
    l1 = 3 * e - 4 * de + 3 * q0 * de
    if (Uo - ((1 - q3) * l0 + q3 * l1)).lo > 0:
        return "(C2.3)"
    rho = (4 - 9 * q3) * e + 2 * j
    Gam = 2 * (1 - a * be) + (5 + a + 6 * a * be + 8 * a * a * be) * ga
    if (rho - Gam).lo > 0:
        return "(C2.4)"
    tag, bound = predecessor_bound(a, be, ga)
    if tag:
        return "(C2.5/6): " + tag
    if bound is None:
        return None
    T = -2 - be + 3 * ga + a * be + 4 * a * ga + 2 * a * be * ga + 4 * a * a * be * ga
    now = (rho - T) / ((1 + a) * (1 + a * be) * (1 + a * ga))
    if now.lo > bound:
        return "(C2.7)"
    return None

def cover(box0, test, max_depth=60):
    stack = [(0, list(box0))]
    examined = 0; leaves = 0; deepest = 0; tags = {}
    n = len(box0)
    while stack:
        depth, box = stack.pop()
        examined += 1; deepest = max(deepest, depth)
        tag = test(box)
        if tag:
            leaves += 1; tags[tag] = tags.get(tag, 0) + 1
            continue
        if depth >= max_depth:
            print("NOT DECIDED at depth", depth, box); return False
        i = depth % n
        lo, hi = box[i]; mid = (lo + hi) / 2
        for half in ((lo, mid), (mid, hi)):
            nb = list(box); nb[i] = half
            stack.append((depth + 1, nb))
    print("boxes examined:", examined, " discarded (leaves):", leaves, " cut:", examined - leaves,
          " largest number of cuts on a branch:", deepest)
    for k in sorted(tags):
        print("   discarded by", k, ":", tags[k])
    print("COVER COMPLETE: no box left")
    return True

if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "13"
    if which == "13":
        print("system (C1), box 0<=a<=21/136, 0<=beta<=71/77, 0<=gamma<=5/7")
        cover([(Fr(0), Fr(21, 136)), (Fr(0), Fr(71, 77)), (Fr(0), Fr(5, 7))], test13)
    else:
        print("system (C2), box 0<=a<=17/57, 0<=beta<=205/204, 0<=gamma<=3/4, 0<=delta<=5")
        cover([(Fr(0), Fr(17, 57)), (Fr(0), Fr(205, 204)), (Fr(0), Fr(3, 4)), (Fr(0), Fr(5))], test013)
