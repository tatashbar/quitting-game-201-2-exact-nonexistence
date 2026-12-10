# Exact proof that a polynomial is >= 0 (or > 0) on a box, by Bernstein coefficients
# and bisection, in rational arithmetic (fractions.Fraction). No floating point is used.
import itertools
from fractions import Fraction as Fr
from math import comb
import sympy as sp


def poly_to_dict(expr, vars_):
    p = sp.Poly(sp.expand(expr), *vars_)
    d = {}
    for mon, co in p.terms():
        co = sp.Rational(co)
        d[mon] = Fr(int(co.p), int(co.q))
    return d, [p.degree(v) for v in vars_]


def affine(coefs, degs, box):
    # substitute x_i = lo_i + w_i t_i ; return dense dict over 0..deg
    n = len(degs)
    cur = dict(coefs)
    for i in range(n):
        lo, hi = box[i]
        w = hi - lo
        new = {}
        for mon, co in cur.items():
            e = mon[i]
            # (lo + w t)^e = sum_k C(e,k) lo^(e-k) w^k t^k
            for k in range(e + 1):
                if lo == 0 and k != e:
                    continue
                c2 = co * comb(e, k) * (lo ** (e - k)) * (w ** k)
                if c2 == 0:
                    continue
                m2 = mon[:i] + (k,) + mon[i + 1:]
                new[m2] = new.get(m2, 0) + c2
        cur = new
    return cur


def bernstein(coefs, degs):
    # power basis on [0,1]^n -> Bernstein coefficients (dict over full index grid)
    n = len(degs)
    grid = list(itertools.product(*[range(d + 1) for d in degs]))
    cur = {g: coefs.get(g, Fr(0)) for g in grid}
    for i in range(n):
        d = degs[i]
        new = {}
        for g in grid:
            k = g[i]
            tot = Fr(0)
            for j in range(k + 1):
                gj = g[:i] + (j,) + g[i + 1:]
                c = cur[gj]
                if c != 0:
                    tot += c * Fr(comb(k, j), comb(d, j))
            new[g] = tot
        cur = new
    return cur


def prove(expr, vars_, box, strict=False, maxdepth=40, name="", quiet=False):
    """Prove expr >= 0 (strict: > 0) on the box. Returns (ok, boxes visited, leaves, max depth)."""
    coefs, degs = poly_to_dict(expr, vars_)
    box = [(Fr(lo), Fr(hi)) for lo, hi in box]
    stack = [(box, 0)]
    visited = leaves = 0
    md = 0
    ok = True
    while stack:
        bx, depth = stack.pop()
        visited += 1
        md = max(md, depth)
        bc = bernstein(affine(coefs, degs, bx), degs)
        mn = min(bc.values())
        if (mn > 0) or (mn == 0 and not strict):
            leaves += 1
            continue
        # vertex values are Bernstein coefficients at the corners: a negative one is a counterexample
        n = len(degs)
        bad = False
        for corner in itertools.product(*[(0, d) for d in degs]):
            v = bc[corner]
            if v < 0 or (strict and v == 0):
                bad = True
        if bad or depth >= maxdepth:
            ok = False
            if not quiet:
                print("  FAILED box", [(str(l), str(h)) for l, h in bx], "min", mn, "bad corner" if bad else "depth")
            break
        # bisect the widest side relative to the starting box
        i = max(range(n), key=lambda k: (bx[k][1] - bx[k][0]) / (box[k][1] - box[k][0]) if box[k][1] > box[k][0] else -1)
        lo, hi = bx[i]
        mid = (lo + hi) / 2
        b1 = list(bx); b1[i] = (lo, mid)
        b2 = list(bx); b2[i] = (mid, hi)
        stack.append((b1, depth + 1))
        stack.append((b2, depth + 1))
    if not quiet:
        print(("OK   " if ok else "FAIL ") + name + "  [%s on box; boxes %d, leaves %d, depth %d]"
              % (">0" if strict else ">=0", visited, leaves, md))
    return ok, visited, leaves, md


def prove_alt(main, alts, vars_, box, maxdepth=30, name="", quiet=False, maxboxes=20000):
    """On every box of a bisection cover: either main >= 0 on the box (all Bernstein coefficients >= 0),
    or one of the polynomials in alts is > 0 on the box (all Bernstein coefficients > 0).
    alts are conditions that exclude the box (they contradict a hypothesis)."""
    polys = [poly_to_dict(main, vars_)] + [poly_to_dict(e, vars_) for e in alts]
    box = [(Fr(lo), Fr(hi)) for lo, hi in box]
    n = len(vars_)
    stack = [(box, 0)]
    visited = leaves = md = 0
    used = [0] * len(polys)
    ok = True
    while stack:
        bx, depth = stack.pop()
        visited += 1
        md = max(md, depth)
        done = False
        for idx, (coefs, degs) in enumerate(polys):
            bc = bernstein(affine(coefs, degs, bx), degs)
            mn = min(bc.values())
            if (idx == 0 and mn >= 0) or (idx > 0 and mn > 0):
                used[idx] += 1
                done = True
                break
        if done:
            leaves += 1
            continue
        if depth >= maxdepth or visited > maxboxes:
            ok = False
            if not quiet:
                print("  FAILED box", [(str(l), str(h)) for l, h in bx])
            break
        i = max(range(n), key=lambda k: (bx[k][1] - bx[k][0]) / (box[k][1] - box[k][0]) if box[k][1] > box[k][0] else -1)
        lo, hi = bx[i]
        mid = (lo + hi) / 2
        b1 = list(bx); b1[i] = (lo, mid)
        b2 = list(bx); b2[i] = (mid, hi)
        stack.append((b1, depth + 1))
        stack.append((b2, depth + 1))
    if not quiet:
        print(("OK   " if ok else "FAIL ") + name + "  [boxes %d, leaves %d (by condition: %s), depth %d]"
              % (visited, leaves, used, md))
    return ok, visited, leaves, md
