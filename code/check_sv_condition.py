"""Condition (ii) of Proposition 2.2 of Solan and Vieille (2001) for game 201/2 (Section 2 of the paper).

Setting of Solan and Vieille (Mathematics of Operations Research 26 (2001), pp. 266, 269-270), in the raw
units of Table 1: payoff 0 if nobody ever quits; A.1: every player receives 1 from quitting alone;
rho = 2 max |r^i_S| (here 10); W = {w in [-rho, rho]^4 : w^j <= 1 for some j}; G(w) is the one-date game in
which joint continuation pays w and a nonempty quitting set S pays r_S.
Condition (ii): for every w in W, G(w) has an equilibrium x such that x is joint continuation c, or some
player who quits with positive probability under x receives at most 1.

We prove the statement
  S: for every w in [-rho, rho]^4 with w^j <= 1 for some j, every Nash equilibrium of G(w) other than c has
     a player who quits with positive probability and receives at most 1.
Since G(w) is a finite game, it has a Nash equilibrium, so S implies (ii).

Reduction. Normalized units: subtract 1 from every payoff, so quitting alone pays 0, w' = w - 1, and the box
becomes [LW, UW] = [-rho-1, rho-1]. Let q be the vector of quit probabilities; for player i and the set O of
the other players, Pr_i(T) = prod_{k in T} q_k prod_{k in O-T} (1-q_k) for T a subset of O;
  a_i(q) = sum_T Pr_i(T) r_i(T+i)      (payoff of quitting; it is the payoff of a player who quits with
                                        positive probability in an equilibrium),
  c_i(q) = sum_{T nonempty} Pr_i(T) r_i(T),   pi_i = Pr_i(empty);   payoff of continuing = w'_i pi_i + c_i.
Status of each player: 0 (q_i = 0), M (0 < q_i < 1), 1 (q_i = 1); K = players with status 1. An equilibrium
that violates S has a_i > 0 for every player i with status M or 1, and:
 * K empty: every pi_i > 0. A player with status M needs w'_i = (a_i - c_i)/pi_i in [LW, UW], that is
   LW pi_i <= a_i - c_i <= UW pi_i; a player with status 0 needs some w'_i in [(a_i - c_i)/pi_i, UW], that is
   a_i - c_i <= UW pi_i; and w'_j <= 0 for some j, which is possible if and only if c_j - a_j >= 0 for some j.
   One case for each j.
 * K nonempty: pi_i = 0 for every i outside K, and for i in K when K has two or more players; the w'_i of
   these players is free in [LW, UW], so "w'_j <= 0 for some j" can be met. Constraints: i outside K with
   status 0: c_i - a_i >= 0; with status M: c_i - a_i = 0; i in K, K with two or more players: a_i - c_i >= 0;
   K = {i}: some w'_i >= LW with w'_i pi_i + c_i <= a_i, that is a_i - c_i - LW pi_i >= 0.
For each of the 80 status patterns (not all 0) and each case, the set of violations is shown to be empty on a
cover of the closed box of the variables with status M by boxes obtained by bisection (the closed box contains
the open one, so emptiness there suffices). On each box of the final cover a certificate is found: a
nonnegative combination sum_l mu_l f_l + lam g of the constraints (f_l > 0 strict, g >= 0 or an equality with
either sign, mu not zero) whose upper bound on the box is <= 0, or a constraint g >= 0 with upper bound < 0.
Upper bounds are exact or rigorous:
 * boxes of quit probabilities ("q"): every function is multi-affine in q, so its range on a box is attained
   at the corners;
 * near q = 0 ("s", K empty, max_k q_k <= 1/8): q = t s with t = q_k0 the largest coordinate, s_k0 = 1,
   s_k in [0, 1]; every function f used there vanishes at q = 0 and is divided by t > 0 (the sign is kept);
   f/t = sum_d t^d g_d(s) with g_d multi-affine in s (exact range at the corners) and t^d enclosed on the
   interval of t.
All arithmetic is exact (fractions.Fraction); no floating-point number is used. The program reads and writes
no files; the payoff table is typed below from Table 1 of the paper.
Usage: python3 check_sv_condition.py
"""
import sys
import itertools as it
import random
from fractions import Fraction as Fr

N = 4
J = list(range(N))
D0 = Fr(1, 8)
MAXDEPTH = 40
COMBO1, COMBO2 = 6, 12   # bisection depths from which combinations of constraints are tried (speed only)
LAMS = [Fr(1, 8), Fr(1, 4), Fr(1, 2), Fr(1), Fr(2), Fr(4), Fr(8)]
WGRID = [Fr(1, 2), Fr(1), Fr(2)]

# Table 1 of the paper, raw units, rows in the order {0},{1},{0,1},{2},{0,2},{1,2},{0,1,2},{3},{0,3},{1,3},
# {0,1,3},{2,3},{0,2,3},{1,2,3},{0,1,2,3} = masks 1..15 (bit i for player i); nobody ever quits: (0,0,0,0).
TABLE = [(1, -1, 4, 0), (0, 1, 4, -1), (5, -3, -2, 1), (-1, 0, 1, 2), (2, 2, -3, 1), (-1, 0, -2, 1),
         (3, 4, -1, -1), (4, 4, -2, 1), (-3, 5, 0, 5), (-1, -1, 3, 2), (5, 4, 0, -3), (5, 3, 1, -2),
         (5, 5, -2, 3), (-2, -3, 5, -2), (1, -3, -1, 3)]


def mask(S):
    return sum(1 << k for k in S)


def setname(m):
    return '{' + ','.join(str(k) for k in J if m >> k & 1) + '}'


# ---------- multi-affine polynomials in q_0..q_3: dict frozenset -> Fraction ----------
def padd(*ps, coefs=None):
    out = {}
    for idx, p in enumerate(ps):
        c = 1 if coefs is None else coefs[idx]
        for m, v in p.items():
            out[m] = out.get(m, 0) + c * v
    return {m: v for m, v in out.items() if v != 0}


def build(r):
    """a[i], c[i], pi[i] as multi-affine polynomials in q (normalized rewards r[m][i])."""
    a, c = {}, {}
    for i in J:
        O = [k for k in J if k != i]
        pa, pc = {}, {}
        for tb in it.product((0, 1), repeat=3):
            T = [k for k, b in zip(O, tb) if b]
            rest = [k for k in O if k not in T]
            for ub in it.product((0, 1), repeat=len(rest)):
                U = frozenset(T + [k for k, b in zip(rest, ub) if b])
                sgn = (-1) ** sum(ub)
                pa[U] = pa.get(U, 0) + sgn * r[mask(T + [i])][i]
                if T:
                    pc[U] = pc.get(U, 0) + sgn * r[mask(T)][i]
        a[i] = {m: v for m, v in pa.items() if v != 0}
        c[i] = {m: v for m, v in pc.items() if v != 0}
    pi = {}
    for i in J:
        O = [k for k in J if k != i]
        pi[i] = {}
        for ub in it.product((0, 1), repeat=3):
            U = frozenset(k for k, b in zip(O, ub) if b)
            pi[i][U] = Fr((-1) ** sum(ub))
    return a, c, pi


def restrict(p, sig):
    """Substitute q_k = 0 (status 0) and q_k = 1 (status 1); keep the variables with status M."""
    out = {}
    for m, v in p.items():
        if any(sig[k] == 0 for k in m):
            continue
        mm = frozenset(k for k in m if sig[k] == 'M')
        out[mm] = out.get(mm, 0) + v
    return {m: v for m, v in out.items() if v != 0}


def ev(p, pt):
    s = Fr(0)
    for m, v in p.items():
        t = v
        for k in m:
            t *= pt[k]
        s += t
    return s


# ---------- ranges ----------
def qrange(p, box):
    """Exact range of a multi-affine polynomial on a box {k: (lo, hi)}."""
    ks = sorted(box)
    vals = [ev(p, dict(zip(ks, cor))) for cor in it.product(*[box[k] for k in ks])]
    return min(vals), max(vals)


def scale(p, k0):
    """f(q) with q_k0 = t, q_k = t s_k:  f/t = sum_d t^d g_d(s).  Returns {d: g_d}."""
    assert frozenset() not in p, 'function does not vanish at q = 0'
    out = {}
    for m, v in p.items():
        d = len(m) - 1
        sm = frozenset(k for k in m if k != k0)
        g = out.setdefault(d, {})
        g[sm] = g.get(sm, 0) + v
    return out


def srange(sp, tbox, sbox):
    """Enclosure of f/t = sum_d t^d g_d(s) on t in [tl, th] (tl >= 0) and s in sbox. For fixed t the function
    is multi-affine in s, so its range over the s-box is spanned by its values at the corners; at each corner
    it is a polynomial in t, enclosed term by term (t^d is monotone on [tl, th])."""
    tl, th = tbox
    ks = sorted(sbox)
    LO = HI = None
    for cor in it.product(*[sbox[k] for k in ks]):
        pt = dict(zip(ks, cor))
        lo = hi = Fr(0)
        for d, g in sp.items():
            gv = ev(g, pt)
            x1, x2 = gv * tl ** d, gv * th ** d
            lo += min(x1, x2)
            hi += max(x1, x2)
        LO = lo if LO is None or lo < LO else LO
        HI = hi if HI is None or hi > HI else HI
    return LO, HI


def sadd(p, q, lam):
    out = {d: dict(g) for d, g in p.items()}
    for d, g in q.items():
        h = out.setdefault(d, {})
        for m, v in g.items():
            h[m] = h.get(m, 0) + lam * v
    return out


# ---------- certificates ----------
def certify(strict, nonstrict, equal, rng, depth):
    """strict: polynomials > 0 at a violation; nonstrict: >= 0; equal: = 0.
    Returns the kind of certificate of emptiness on the box, or None."""
    for f in strict:
        if rng(f)[1] <= 0:
            return 'pos-fails'
    for g in nonstrict:
        if rng(g)[1] < 0:
            return 'nonstrict-fails'
    for h in equal:
        lo, hi = rng(h)
        if lo > 0 or hi < 0:
            return 'equality-fails'
    if depth < COMBO1:
        return None
    gs = list(nonstrict) + list(equal) + [{m: -v for m, v in h.items()} for h in equal]
    for f in strict:
        for g in gs:
            for lam in LAMS:
                if rng(padd(f, g, coefs=[1, lam]))[1] <= 0:
                    return 'combo'
    for f1, f2 in it.combinations(strict, 2):
        for lam in LAMS:
            if rng(padd(f1, f2, coefs=[1, lam]))[1] <= 0:
                return 'combo2'
    if len(strict) >= 3:
        for ws in it.product(WGRID, repeat=len(strict)):
            if rng(padd(*strict, coefs=list(ws)))[1] <= 0:
                return 'comboall'
    if depth < COMBO2:
        return None
    for g1, g2 in it.permutations(gs, 2):
        for lam in LAMS:
            if rng(padd(g1, g2, coefs=[1, lam]))[1] < 0:
                return 'combo-nonstrict'
    for f in strict:
        for g1, g2 in it.combinations(gs, 2):
            for l1 in LAMS:
                for l2 in LAMS:
                    if rng(padd(f, g1, g2, coefs=[1, l1, l2]))[1] <= 0:
                        return 'combo3'
    return None


def certify_scaled(strict, nonstrict, equal, rng, depth):
    for f in strict:
        if rng(f)[1] <= 0:
            return 'pos-fails'
    for g in nonstrict:
        if rng(g)[1] < 0:
            return 'nonstrict-fails'
    if depth < COMBO1:
        return None
    for f in strict:
        for g in nonstrict:
            for lam in LAMS:
                if rng(sadd(f, g, lam))[1] <= 0:
                    return 'combo'
    for f1, f2 in it.combinations(strict, 2):
        for lam in LAMS:
            if rng(sadd(f1, f2, lam))[1] <= 0:
                return 'combo2'
    if len(strict) >= 3:
        for ws in it.product(WGRID, repeat=len(strict)):
            tot = {}
            for f, wgt in zip(strict, ws):
                tot = sadd(tot, f, wgt)
            if rng(tot)[1] <= 0:
                return 'comboall'
    return None


def cover(strict, cases, regions, stats, opened, counts):
    """Bisection cover: every case (nonstrict constraints and equalities, together with the strict ones) is
    shown empty on every region. Near q = 0 only the first nonstrict constraint of a case, c_j - a_j >= 0, is
    used (it vanishes at q = 0); leaving out constraints only weakens the tests, so a certificate stays valid."""
    for kind, box0 in regions:
        if kind == 'q':
            mk = lambda f: f
            rngf = lambda box: (lambda f: qrange(f, box))
        else:
            k0 = int(kind[1:])
            mk = lambda f, k0=k0: scale(f, k0)
            rngf = lambda box: (lambda sp: srange(sp, box['t'], {k: v for k, v in box.items() if k != 't'}))
        for ns, eq in cases:
            st = [mk(f) for f in strict]
            nsm = [mk(g) for g in (ns if kind == 'q' else ns[:1])]
            eqm = [mk(h) for h in eq]
            stack = [(box0, 0)]
            while stack:
                box, depth = stack.pop()
                counts['examined'] += 1
                rng = rngf(box)
                if kind == 'q':
                    res = certify(strict, ns, eq, rng, depth)
                else:
                    res = certify_scaled(st, nsm, eqm, rng, depth)
                if res is not None:
                    stats[(kind[0], res)] = stats.get((kind[0], res), 0) + 1
                    continue
                if depth >= MAXDEPTH or not box:
                    opened.append((kind, {k: (str(x), str(y)) for k, (x, y) in box.items()}))
                    break
                key = max(box, key=lambda k: (box[k][1] - box[k][0]) / (D0 if k == 't' else 1))
                lo, hi = box[key]
                mid = (lo + hi) / 2
                b1 = dict(box); b1[key] = (lo, mid)
                b2 = dict(box); b2[key] = (mid, hi)
                stack += [(b1, depth + 1), (b2, depth + 1)]


def run_pattern(sig, a, c, pi, LW, UW, stats, opened, counts):
    A = [k for k in J if sig[k] != 0]
    K = [k for k in J if sig[k] == 1]
    M = [k for k in J if sig[k] == 'M']
    ra = {i: restrict(a[i], sig) for i in J}
    rc = {i: restrict(c[i], sig) for i in J}
    rp = {i: restrict(pi[i], sig) for i in J}
    strict = [ra[i] for i in A]
    if K:
        nonstrict, equal = [], []
        for i in J:
            g = padd(rc[i], ra[i], coefs=[1, -1])  # c_i - a_i
            if i not in K and sig[i] == 0:
                nonstrict.append(g)
            elif i not in K and sig[i] == 'M':
                equal.append(g)
            elif len(K) >= 2:
                nonstrict.append({m: -v for m, v in g.items()})
            else:
                # K = {i}: a_i - c_i - LW pi_i >= 0
                nonstrict.append(padd(ra[i], rc[i], rp[i], coefs=[1, -1, -LW]))
        cases = [(nonstrict, equal)]
        regions = [('q', {k: (Fr(0), Fr(1)) for k in M})]
    else:
        boxc = []
        for i in J:
            d_ = padd(ra[i], rc[i], coefs=[1, -1])  # a_i - c_i
            boxc.append(padd(rp[i], d_, coefs=[UW, -1]))        # w'_i <= UW (status 0 or M)
            if sig[i] == 'M':
                boxc.append(padd(d_, rp[i], coefs=[1, -LW]))    # w'_i >= LW (status M)
        cases = [([padd(rc[j], ra[j], coefs=[1, -1])] + boxc, []) for j in J]
        regions = []
        for k0 in M:
            box = {k: (Fr(0), Fr(1)) for k in M}
            box[k0] = (D0, Fr(1))
            regions.append(('q', box))
            regions.append(('s%d' % k0, {'t': (Fr(0), D0), **{k: (Fr(0), Fr(1)) for k in M if k != k0}}))
    counts['covers'] += len(cases) * len(regions)
    cover(strict, cases, regions, stats, opened, counts)


def main():
    raw = {m: [Fr(x) for x in TABLE[m - 1]] for m in range(1, 16)}
    print('game 201/2, Table 1 in raw units (payoff 0 for every player if nobody ever quits):')
    for m in range(1, 16):
        print('   ', setname(m), ' '.join(str(x) for x in TABLE[m - 1]))
    solo = [raw[1 << i][i] for i in J]
    print('payoff of each player from quitting alone:', ' '.join(str(x) for x in solo))
    print('A.1 (every player receives 1 from quitting alone):', all(x == 1 for x in solo))
    exc = [(i, m) for m in range(1, 16) for i in J if m >> i & 1 and raw[m][i] > 1]
    print('A.2 (no player receives more than 1 from a quitting set that contains it):', not exc,
          '; exceptions:', len(exc), '; for instance player %d, set %s, payoff %s'
          % (exc[0][0], setname(exc[0][1]), raw[exc[0][1]][exc[0][0]]) if exc else '')
    rho = 2 * max(abs(x) for m in raw for x in raw[m])
    print('rho = 2 max|r| =', rho, '; W = {w in [-%s,%s]^4 : w^j <= 1 for some j}' % (rho, rho))
    assert all(x == 1 for x in solo)
    r = {m: [raw[m][i] - 1 for i in J] for m in raw}  # normalized: quitting alone pays 0
    LW, UW = -rho - 1, rho - 1
    print("normalized units (raw minus 1): w' = w - 1 in [%s, %s]^4 with w'_j <= 0 for some j" % (LW, UW))
    a, c, pi = build(r)
    # the polynomials against direct evaluation at 50 rational points (seed 1)
    rnd = random.Random(1)
    for _ in range(50):
        q = [Fr(rnd.randint(0, 20), 20) for _ in J]
        for i in J:
            O = [k for k in J if k != i]
            A_ = C_ = P_ = Fr(0)
            for tb in it.product((0, 1), repeat=3):
                pr = Fr(1)
                for k, b in zip(O, tb):
                    pr *= q[k] if b else 1 - q[k]
                T = [k for k, b in zip(O, tb) if b]
                A_ += pr * r[mask(T + [i])][i]
                if T:
                    C_ += pr * r[mask(T)][i]
                else:
                    P_ += pr
            pt = dict(enumerate(q))
            assert ev(a[i], pt) == A_ and ev(c[i], pt) == C_ and ev(pi[i], pt) == P_
    print('polynomials a_i, c_i, pi_i agree with direct evaluation at 50 rational points: OK')
    pats = [s for s in it.product((0, 'M', 1), repeat=N) if any(x != 0 for x in s)]
    stats, opened = {}, []
    counts = {'examined': 0, 'covers': 0}
    for sig in pats:
        n0, e0, f0 = sum(stats.values()), counts['examined'], len(opened)
        run_pattern(sig, a, c, pi, LW, UW, stats, opened, counts)
        print('  pattern', ''.join(str(x) for x in sig), ': boxes examined', counts['examined'] - e0,
              '; final cover', sum(stats.values()) - n0, '; open', len(opened) - f0)
    print('patterns', len(pats), '; covers', counts['covers'],
          '; boxes of the final covers by kind (q: box of quit probabilities, s: scaled box near q = 0)'
          ' and certificate:')
    for k in sorted(stats):
        print('   ', k[0], k[1], stats[k])
    print('boxes examined', counts['examined'], '; boxes of the final covers', sum(stats.values()),
          '; open boxes', len(opened))
    for f in opened[:10]:
        print('   OPEN', f)
    if opened:
        print('NOT PROVED by these tests (an open box is not a counterexample).')
        sys.exit(1)
    print('PROVED: for every w in [-%s,%s]^4 with w^j <= 1 for some j, every Nash equilibrium of G(w) other '
          'than joint continuation has a player who quits with positive probability and receives at most 1 '
          '(raw units); hence condition (ii) of Proposition 2.2 of Solan and Vieille (2001) holds for game 201/2.'
          % (rho, rho))


if __name__ == '__main__':
    main()
