# check_appendixA_A2_nocert.py -- checks of Section A.2. Exact arithmetic only (integers, sympy, z3 nlsat).
# Lemma f2:lem:nocert: no pattern with a player who quits with probability one satisfies the one-date
# conditions that do not involve a continuation value.
#
# A pattern gives every player a status: 0 (p = 0), m (0 < p < 1), 1 (p = 1), with at least one status 1.
# C = players with status 1, U = players with status m.  For a player i with C \ {i} nonempty,
#   E_i = sum over T subset of U \ {i} of  [ r_i((C\{i}) u T u {i}) - r_i((C\{i}) u T) ] * prod_{j in T} w_j,
# and the conditions are  E_i <= 0 (status 0),  E_i = 0 (status m),  E_i >= 0 (status 1),  w_j > 0 (j in U).
# The player who is the only one with status 1 gets no condition.
#
# The script
#  (1) builds E_i from the payoff table and checks that its coefficients are those of H_i (eq. f2:eq:H);
#  (2) repeats the mechanical test "one E_i has all its nonzero coefficients of one strict sign that the
#      status of i forbids" and counts the patterns it excludes;
#  (3) follows the proof printed in Section A.2 pattern by pattern and checks that each pattern is excluded by
#      the step the text assigns to it, with the polynomials printed in the text;
#  (4) decides every one of the 65 systems with z3 (nonlinear real arithmetic) as a second exact check.
import itertools, sys, os
import sympy as sp
import z3
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # python3 -I does not add the script folder
import appendix_polys

R = appendix_polys.R
a, s, b, c = appendix_polys.Z
W = [a, s, b, c]

def subsets(lst):
    for k in range(len(lst) + 1):
        for comb in itertools.combinations(lst, k):
            yield comb

def E_poly(i, C, U):
    """E_i for certain set C and mixing set U, from the table."""
    Ci = frozenset(C) - {i}
    assert Ci
    e = sp.Integer(0)
    for T in subsets([j for j in sorted(U) if j != i]):
        Wset = Ci | frozenset(T)
        coeff = R[Wset | {i}][i] - R[Wset][i]
        term = sp.Integer(coeff)
        for j in T:
            term *= W[j]
        e += term
    return sp.expand(e)

def E_from_H(i, C, U):
    """the same, read off H_i: keep the monomials that contain all w_j, j in C\{i}; delete these factors;
    put w_j = 0 for the players outside C u U."""
    H = sp.Poly(appendix_polys.H_odds(i), *W)
    Ci = frozenset(C) - {i}
    e = sp.Integer(0)
    for mon, coeff in H.terms():
        assert all(d in (0, 1) for d in mon)
        Sm = frozenset(j for j in range(4) if mon[j] == 1)
        if not Ci <= Sm:
            continue
        rest = Sm - Ci
        if not rest <= (frozenset(U) - {i}):
            continue
        term = coeff
        for j in rest:
            term *= W[j]
        e += term
    return sp.expand(e)

patterns = [st for st in itertools.product("0m1", repeat=4) if "1" in st]
assert len(patterns) == 65 == 3**4 - 2**4

def sets(st):
    C = frozenset(i for i in range(4) if st[i] == "1")
    U = frozenset(i for i in range(4) if st[i] == "m")
    return C, U

# (1) E_i from the table equals E_i read off H_i
n1 = 0
for st in patterns:
    C, U = sets(st)
    for i in range(4):
        if C - {i}:
            assert sp.expand(E_poly(i, C, U) - E_from_H(i, C, U)) == 0
            n1 += 1
print("(1) E_i from the table = E_i read off H_i:", n1, "polynomials, all equal")

# (2) the mechanical strict-sign test
def strict_sign(e):
    """+1 / -1 if e is not zero and all its nonzero coefficients have that sign, else 0."""
    if e == 0:
        return 0
    cs = sp.Poly(e, *W).coeffs()
    if all(x > 0 for x in cs):
        return 1
    if all(x < 0 for x in cs):
        return -1
    return 0

def forbidden(status, sign):
    # status 0 needs E <= 0, m needs E = 0, 1 needs E >= 0
    return (status == "0" and sign > 0) or (status == "m" and sign != 0) or (status == "1" and sign < 0)

by_sign, rest = [], []
for st in patterns:
    C, U = sets(st)
    hit = None
    for i in range(4):
        if C - {i}:
            sg = strict_sign(E_poly(i, C, U))
            if forbidden(st[i], sg):
                hit = (i, sg)
                break
    (by_sign if hit else rest).append(st)
print("(2) excluded by the strict sign of one E_i:", len(by_sign), " not excluded this way:", len(rest),
      ["".join(x) for x in rest])
assert len(by_sign) == 61 and sorted("".join(x) for x in rest) == sorted(["1mm0", "1mmm", "11mm", "m011"])

# (3) the proof of the text, pattern by pattern
def E0(st, i):
    """E_i with the letters of the idle players put to zero (already the case by construction)."""
    C, U = sets(st)
    return E_poly(i, C, U)

def text_step(st):
    C, U = sets(st)
    # Step A: 1 in C  =>  0 in C   (E_0 > 0)
    if 1 in C and 0 not in C:
        assert strict_sign(E0(st, 0)) == 1
        return "A"
    # Step B: 3 in C  =>  p_1 = 0   (E_1 < 0)
    if 3 in C and st[1] != "0":
        assert strict_sign(E0(st, 1)) == -1
        return "B"
    # Step C: {0,2} in C  =>  3 in C   (E_3 > 0)
    if 0 in C and 2 in C and 3 not in C:
        e = E0(st, 3)
        assert strict_sign(e) == 1 and sp.expand(e - (2 + 4*s if st[1] == "m" else (4 if st[1] == "1" else 2))) == 0
        return "C"
    # Step D: {0,3} in C  =>  p_2 = 0   (E_2 < 0)
    if 0 in C and 3 in C and st[2] != "0":
        e = E0(st, 2)
        assert strict_sign(e) == -1
        return "D"
    Cs = tuple(sorted(C))
    assert Cs in [(0, 1), (0, 3), (3,), (2, 3), (0,), (2,)], Cs
    if Cs == (2,):
        e = E0(st, 0)                       # 3 + 4s + 3sc with the idle letters zero
        full = 3 + 4*s + 3*s*c
        sub = {W[j]: 0 for j in range(4) if st[j] == "0"}
        assert sp.expand(e - full.subs(sub)) == 0 and strict_sign(e) == 1 and st[0] != "1"
        return "C={2}"
    if Cs in [(3,), (0, 3)]:
        assert st[1] == "0"                 # by step B
        e = E0(st, 0)
        assert e == -7                      # -7 + 6s + 3sb with s = 0
        if st[0] != "0":
            return "C={3},{0,3}: E_0=-7"
        assert Cs == (3,)
        e2 = E0(st, 2)
        assert e2 == 3 and st[2] != "1"     # 3 - 2a + 2s - as with a = s = 0; player 2 is not certain
        return "C={3}: E_2=3"
    if Cs == (2, 3):
        assert st[1] == "0"
        e2, e3 = E0(st, 2), E0(st, 3)
        aa = a if st[0] == "m" else 0
        assert sp.expand(e2 - (3 - 2*aa)) == 0 and sp.expand(e3 - (-4 + 2*aa)) == 0
        # 3 - 2a >= 0 and -4 + 2a >= 0 are incompatible: their sum is -1
        assert sp.expand(e2 + e3) == -1
        return "C={2,3}"
    if Cs == (0, 1):
        sub = {W[j]: 0 for j in (2, 3) if st[j] == "0"}
        assert sp.expand(E0(st, 1) - (-2 + 2*b - c - 8*b*c).subs(sub)) == 0
        assert sp.expand(E0(st, 2) - (1 - c).subs(sub)) == 0
        assert sp.expand(E0(st, 3) - (-4 + 4*b).subs(sub)) == 0
        # E_1 >= 0 forces b >= 1 > 0; then 2 mixes, c = 1; then 3 mixes, b = 1; then E_1 = -9
        assert (-2 + 2*b - c - 8*b*c).subs({b: 1, c: 1}) == -9
        return "C={0,1}"
    if Cs == (0,):
        sub = {W[j]: 0 for j in (1, 2, 3) if st[j] == "0"}
        assert sp.expand(E0(st, 3) - (5 + 2*b + 4*s*(b - 1)).subs(sub)) == 0
        assert sp.expand(E0(st, 1) - (2*(b - 1) - c*(1 + 8*b)).subs(sub)) == 0
        return "C={0}"
    raise AssertionError

count = {}
for st in patterns:
    k = text_step(st)
    count[k] = count.get(k, 0) + 1
print("(3) steps of the text and number of patterns each excludes:")
for k in ["A", "B", "C", "D", "C={2}", "C={3},{0,3}: E_0=-7", "C={3}: E_2=3", "C={2,3}", "C={0,1}", "C={0}"]:
    print("     %-24s %2d" % (k, count.get(k, 0)))
assert sum(count.values()) == 65
# the generic polynomials printed in the text
assert sp.expand(5 - 4*s + 2*b + 4*s*b - (5 + 2*b + 4*s*(b - 1))) == 0
assert sp.expand(-2 + 2*b - c - 8*b*c - (2*(b - 1) - c*(1 + 8*b))) == 0

# (4) z3 decides every one of the 65 systems
zv = [z3.Real(n) for n in ("a", "s", "b", "c")]
def to_z3(e):
    p = sp.Poly(e, *W)
    tot = z3.RealVal(0)
    for mon, coeff in p.terms():
        term = z3.RealVal(int(coeff))
        for j in range(4):
            for _ in range(mon[j]):
                term = term * zv[j]
        tot = tot + term
    return tot

n_unsat = 0
for st in patterns:
    C, U = sets(st)
    sol = z3.Solver()
    for j in U:
        sol.add(zv[j] > 0)
    for i in range(4):
        if C - {i}:
            e = to_z3(E_poly(i, C, U))
            if st[i] == "0":
                sol.add(e <= 0)
            elif st[i] == "m":
                sol.add(e == 0)
            else:
                sol.add(e >= 0)
    r = sol.check()
    assert r == z3.unsat, (st, r)
    n_unsat += 1
print("(4) z3: systems without solution:", n_unsat, "of 65")
print("ALL CHECKS PASSED")
