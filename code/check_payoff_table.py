# Checks the payoff table printed in the paper (Table 1) and some numbers of Section 3 against the payoff file.
# usage: python3 check_payoff_table.py <LaTeX source that contains Table 1> payoffs_201_2.json
import json, re, sys
from fractions import Fraction as F
from itertools import product

tex = open(sys.argv[1], encoding="utf-8").read()
js = json.load(open(sys.argv[2], encoding="utf-8"))
raw = js["masks1_to_15_original"]
never_raw = js["mask0_never_original"]

# ---- 1. the table, entry by entry
rows = {}
for ln in tex.split("\n"):
    m = re.match(r"^\$\\\{([0-3,]+)\\\}\$((?:\s*&\s*\$-?\d+\$){8})\\\\\s*$", ln)
    if m:
        S = tuple(int(x) for x in m.group(1).split(","))
        vals = [int(x) for x in re.findall(r"\$(-?\d+)\$", m.group(2))]
        rows[S] = vals
    m = re.match(r"^nobody, ever((?:\s*&\s*\$-?\d+\$){8})\\\\\s*$", ln)
    if m:
        rows["never"] = [int(x) for x in re.findall(r"\$(-?\d+)\$", m.group(1))]
assert len(rows) == 16, len(rows)
bad = 0
order = [k for k in rows if k != "never"]
for idx, S in enumerate(order):
    mask = sum(1 << i for i in S)
    assert mask == idx + 1, ("row order", S)          # rows are in the order of the record
    r = raw[mask - 1]
    if rows[S][:4] != r or rows[S][4:] != [x - 1 for x in r]:
        bad += 1
        print("MISMATCH", S, rows[S], r)
if rows["never"][:4] != never_raw or rows["never"][4:] != [x - 1 for x in never_raw]:
    bad += 1
    print("MISMATCH never")
print("table rows compared: 16; entries compared:", 16 * 8, "; mismatches:", bad)

def r(i, S):          # normalized reward
    mask = sum(1 << j for j in S)
    return raw[mask - 1][i] - 1

# ---- 2. simple facts stated in the text
allraw = [x for row in raw for x in row]
print("raw entries in [%d,%d]; own solo raw:" % (min(allraw), max(allraw)), [raw[(1 << i) - 1][i] for i in range(4)])
print("max |normalized|:", max(abs(x - 1) for x in allraw))
print("r_0,r_1 at {0,1,2}:", r(0, (0, 1, 2)), r(1, (0, 1, 2)), "; raw of player 0 at {0,1}:", raw[2][0])
print("largest reward in a pair for a member:", max(r(i, (i, j)) if i < j else r(i, (j, i)) for i in range(4) for j in range(4) if i != j))

# ---- 3. Theorem 3(a): quit minus continue at (1,1,1/2,1/2), as polynomials a + b*kappa
p = [F(1), F(1), F(1, 2), F(1, 2)]
for i in range(4):
    quit0 = quit1 = cont0 = F(0)
    others = [j for j in range(4) if j != i]
    for bits in product([0, 1], repeat=3):
        pr = F(1)
        for j, b in zip(others, bits):
            pr *= p[j] if b else 1 - p[j]
        if pr == 0:
            continue
        S = tuple(sorted([j for j, b in zip(others, bits) if b]))
        Sq = tuple(sorted(S + (i,)))
        quit0 += pr * r(i, Sq)
        if i == 1 and Sq == (0, 1, 2, 3):
            quit1 += pr
        assert S, "an opponent quits for certain"
        cont0 += pr * r(i, S)
    print("player", i, "quit:", quit0, "+", quit1, "kappa; continue:", cont0, "; difference:", quit0 - cont0, "+", quit1, "kappa")

# ---- 4. singleton reward vectors: determinant (normalized) and affine independence
def det(M):
    M = [[F(x) for x in row] for row in M]
    n, d = len(M), F(1)
    for c in range(n):
        piv = next((k for k in range(c, n) if M[k][c] != 0), None)
        if piv is None:
            return F(0)
        if piv != c:
            M[c], M[piv] = M[piv], M[c]
            d = -d
        d *= M[c][c]
        for k in range(c + 1, n):
            f = M[k][c] / M[c][c]
            M[k] = [x - f * y for x, y in zip(M[k], M[c])]
    return d
solo = [[r(i, (j,)) for i in range(4)] for j in range(4)]
print("det of normalized singleton vectors:", det(solo))
diff = [[solo[j][i] - solo[0][i] for i in range(4)] for j in range(1, 4)]
# affine independence: the three difference vectors have rank 3 (some 3x3 minor is nonzero)
minors = [det([[row[c] for c in range(4) if c != drop] for row in diff]) for drop in range(4)]
print("3x3 minors of the difference vectors:", minors)

# ---- 5. sum of the odds of the three single-player stretches (decimal values of the construction)
v, z = F("0.04614407408722436159"), F("0.02456762194535269436")
s0, s2, s3 = (3 - v) / 3, (3 - 2 * v - 3 * z) / (3 - v), (3 - 3 * v - 4 * z) / (3 - 2 * v - 3 * z)
odds = [(1 - s) / s for s in (s0, s2, s3)]
print("z_j:", [float(1 - s) for s in (s0, s2, s3)], "sum of odds:", float(sum(odds)), "< 1/10:", sum(odds) < F(1, 10))
