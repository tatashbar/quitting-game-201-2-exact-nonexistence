# Programs for the paper on game 201/2

This folder contains the programs for the computer-assisted steps of the paper, and for the finite
computations that the text states. The output of each program, as printed by the command in the table, is
in the subfolder `outputs`, one file `outputs/<program>.txt` for each program, `<program>` being the name of the program without its
extension, or `outputs/<program>_<argument>.txt` for the two programs that are run twice, with different arguments
(`cover_support0.py` with 40 and 64, `cover_two_023_dates.py` with 13 and 013). The first line of each output file is the command.

## Requirements and how to run

- Python 3.11 was used for the saved outputs; any Python 3.8 or later should do. Packages: `sympy` (the outputs were made with 1.14.0) and
  `z3-solver` (made with 5.4.1.0; used only by `check_appendixA_A2_caps.py`, `check_appendixA_A2_nocert.py`,
  `check_escape_game.py` and, as a second method, by `check_appendixA_A5_A7_clock.py`). Everything else is the
  Python standard library (`fractions`, `itertools`, `math`, `json`, `hashlib`, `collections`, `pathlib`,
  `random`, `time`).
- Node.js (made with 26.15.0) only for `cover_support0_alt.js`; it uses no package.
- Run every command from this folder, for example `python3 cover_support0.py 40`. The payoff table is read
  from `payoffs_201_2.json` in this folder (the rewards of the 15 nonempty coalitions, never quitting = 0;
  the record of game 201/2 in the collection). Programs that take the file name as an argument are called
  with `payoffs_201_2.json`.
- `check_payoff_table.py` takes as first argument the LaTeX file of the paper that contains Table 1
  (in the outputs: `../paper/game201.tex`).
- `example_long_instance.py` reads the stored profile `profile_period12309.json` (1.6 MB; probabilities
  that are multiples of 2^-48, one row per date of a period of 12,309 dates).
- Run times are those of one core of a personal computer. The longest program takes about 90 seconds; all
  of them together take about 10 minutes. No program prints its run time, and the saved outputs contain no
  timing lines.
- `check_appendixA_A4_compact.py` and `check_appendixA_A8_nonzero.py` also write their output to
  `<program>_out.txt` in this folder.

## Arithmetic

All programs use exact rational arithmetic (Python `fractions.Fraction`, SymPy rationals, Python and
JavaScript integers), or interval arithmetic whose endpoints are rational numbers or integers in units of
2^-P, with every rounding outward. No step of a proof uses floating-point numbers. Some programs print a
decimal approximation next to an exact value; these decimals are for reading only. The answers of the solver
z3 (`unsat`) come without a certificate. The shared modules are:

| module | content |
|---|---|
| `section4_polys.py` | the polynomials of Section 4 in the odds of the players, from the payoff table (SymPy) |
| `bernstein.py` | the Bernstein test: exact Bernstein coefficients of a polynomial on a box, with bisection (fractions) |
| `game201.py` | the payoff table and the one-date quantities (fractions) |
| `game_kappa.py` | the game with the parameter kappa added to the reward of player 1 when all four quit (SymPy) |
| `seed_family.py` | the cycle of values of Section 6 as rational functions of delta, the profiles, the exact regret of a periodic profile, rational interval arithmetic |
| `appendix_polys.py` | the payoff table of Appendix A and its polynomials, the exact one-date step (SymPy, fractions) |

In the column "count is of", "boxes examined" counts every box that the program looks at, including the boxes
that it cuts in two; "boxes of the final cover" counts only the boxes that are not subdivided. For a cover
by bisection, examined = 2 x final - 1.

## Steps on which a proof depends (Tables `fr:tabB1` and `fr:tabB1x` of Appendix B)

| statement | program and command | what is checked; counts printed | count is of | arithmetic | time (s) |
|---|---|---|---|---|---|
| `f2:al:lem:cover` (no date with support {0}) | `python3 cover_support0.py 40` | cover of the rectangle of the two parameters: 14995 boxes, 7497 split, 7498 rejected (15 by step (a), 1761 by (b1), 5722 by (b3)), at most 19 splits on a branch; nothing open | boxes examined (14995); of the final cover: 7498 | integer intervals in units of 2^-40, outward | 11 |
| same | `python3 cover_support0.py 64` | the same cover with units of 2^-64: the same counts | boxes examined (14995); of the final cover: 7498 | integer intervals in units of 2^-64, outward | 12 |
| same | `node cover_support0_alt.js` | second implementation of the same cover: 14995 boxes, 7498 leaves, 0 open | boxes examined (14995); of the final cover: 7498 | JavaScript integers (BigInt) in units of 2^-40, outward | 7 |
| `f2:o:lem:cover` (a), `ex:EEC` (two dates {0,2,3} then {1,3}) | `python3 cover_two_023_dates.py 13` | 117 boxes, 58 cut, 59 discarded: 9 by (C1.1), 1 by (C1.2), 20 by (C1.3), 4 by (C1.4), 25 by (C1.7); at most 12 cuts | boxes examined (117); of the final cover: 59 | rational intervals | 1 |
| `f2:o:lem:cover` (b), `ex:EEC` (two dates {0,2,3} then {0,1,3}) | `python3 cover_two_023_dates.py 013` | 20535 boxes, 10267 cut, 10268 discarded: 626 by (C2.1); 6906 by (C2.2)-(C2.4) (1526 + 5342 + 38); 78 by (C2.5)/(C2.6); 2658 by (C2.7); at most 24 cuts | boxes examined (20535); of the final cover: 10268 | rational intervals | 75 |
| `ex:EEC` | `python3 cover_two_023_dates_13_alt.py` | second program for the first cover: 117 boxes, depth 12 | boxes examined (117) | rational intervals | 1 |
| `ex:EEC` | `python3 cover_two_023_dates_013_alt.py` | second program for the second cover: 20535 boxes, depth 24 | boxes examined (20535) | rational intervals | 79 |
| `ex:propB` (end of a run of dates with support {0,2,3}) | `python3 cover_run_023_mesh96.py` | one cover for each length m = 1..5: 1, 75, 491, 1223, 3843 boxes (depths 0, 10, 14, 16, 21) | boxes examined (of the final covers: 1, 38, 246, 612, 1922) | integer intervals in units of 2^-96, outward; integer square roots | 15 |
| `ex:propB` | `python3 cover_run_023_mesh80.py` | second program for m = 4 and m = 5: 1345 and 4121 boxes | boxes examined (of the final covers: 673, 2061) | integer intervals in units of 2^-80, outward; integer square roots | 89 |
| `ex:propC` (a), (e); `ex:propD` | `python3 check_section4_bernstein.py` | norm: charts with 1, 7, 1 boxes; budget: 21, 39, 21 boxes; exit into {1,2,3}: charts with 5, 1, 1 boxes at each end of the interval; exit into {0,1,2,3}: charts with 1, 7, 1, 1 boxes; gain at a date of class R: one box | boxes examined (of the final covers: norm 1, 4, 1; budget 11, 20, 11; exit {1,2,3} 3, 1, 1; exit {0,1,2,3} 1, 4, 1, 1; gain 1) | Bernstein test, fractions | 29 |
| `ex:propC` (c) (clock) | `python3 check_section4_clock.py` | two charts | both: 73 and 39 boxes examined, of which 37 and 20 are not subdivided | Bernstein test, fractions | 6 |
| `th:recv` (i) | `python3 check_threshold_boxes.py payoffs_201_2.json` | four charts, one box each, 162 Bernstein coefficients each, smallest 7/2, 5/2, 64/9, 8/25 | boxes (one per chart, not subdivided) | Bernstein test, fractions | 9 |
| `th:recv` (iv) | same program | Phi(Y) >= 0 with one box per chart; second inequality: 1, 7, 1, 21 boxes examined, of which 1, 4, 1, 11 are not subdivided; of these, 0, 1, 0, 3 closed by a hypothesis | both: examined 1, 7, 1, 21; final cover 1, 4, 1, 11 | Bernstein test, fractions | (same run) |
| `po:num` (c), (d) (the root d_*) | `python3 check_seed_polynomial.py`; `python3 example_worked_instance.py payoffs_201_2.json` | numerator of rho = constant times d times P, P of degree 13 irreducible, 3 real roots, 1 in (0, 1/100); signs of P at the two ends; denominator without root in [0, 1/100] (this count is printed by `example_worked_instance.py`) | roots (Sturm counts) | exact (SymPy) | 8 |
| `po:num` (a), (b), (c) | `python3 check_seed_interval.py payoffs_201_2.json` | rho(d-) > 0 > rho(d+), d+ - d- < 10^-28; the strict inequalities of (a), among them the sum 0.0835000... < 1/11; the four probabilities 0.0069768, 0.0037173, 0.0077710, 0.0048654 > 1/300; rho on the interval within +-8.0e-27, so abs(rho) < 10^-24; the cycle checked against the one-date game | checks (38) | rational interval arithmetic | 1 |

## Finite computations stated in the text, and computations on which no proof depends (Table `fr:tabB2`)

| statement | program and command | what is checked; counts printed | count is of | arithmetic | time (s) |
|---|---|---|---|---|---|
| `tab:game` (Table 1) and numbers of Section 3 | `python3 check_payoff_table.py ../paper/game201.tex payoffs_201_2.json` | 16 rows, 128 entries of Table 1 compared with the payoff file: 0 mismatches; minors and the other numbers of Section 3 | entries | fractions (the line with the odds z_j is printed in decimals, for reading only) | 0.2 |
| `f2:lem:box` (payoffs a player can guarantee) | `python3 check_appendixA_A2_box.py` | seven averages for each player; lower bounds -6/5, -2, -7/3, -8/7 and upper bounds 4, 4, 3, 1 | cases (seven per player) | fractions | 4 |
| `f2:lem:nocert` (65 patterns) | `python3 check_appendixA_A2_nocert.py` | 65 patterns, 61 excluded by the sign of one difference, 4 by a short computation; the proof of the text pattern by pattern; the 65 systems unsatisfiable by z3 | cases (patterns) | integers, SymPy, z3 (nonlinear real arithmetic) | 4 |
| `th:nocert` (65 patterns with kappa) | `python3 check_threshold_identities.py payoffs_201_2.json` | 60 of 65 patterns excluded by a sign for 0 <= kappa <= 9, five remain; 61 on [0,8) and at kappa = 0; with all identities of Section 5 (82 checks) | cases (patterns); checks | SymPy rationals | 4 |
| identities of Section 4 | `check_section4_rows_cone.py`, `check_section4_cone_positivity.py`, `check_section4_cone_successions.py`, `check_section4_run02.py`, `check_section4_propA_propB.py` (no argument) | row formulas, cone lemma, receiver bounds, run of dates with support {0,2} after a date with support {0,2,3}, Proposition A, analytic part of Proposition B and of Lemma `ex:EEC` (24, 5, 24, 20, 14 checks) | checks | SymPy rationals; Bernstein test | 3, 4, 5, 5, 4 |
| `ex:block` (constant 176100) and classes R, C | `python3 check_section4_propD_constants.py` | dates of classes R and C, dates without player 2; L = 190074389/1080 < 176100; range of Phi from -8 to 115/21 (37 checks) | checks | SymPy rationals; Bernstein test | 4 |
| constants of `ex:propC` (d), (e) | `python3 check_section4_propC_constants.py` | nine inequalities between constants; then a test of (d) at 200000 random rational points (seed 7), which is not part of a proof | checks; sample points | fractions | 82 |
| identities of Section 5 | `python3 check_threshold_text.py payoffs_201_2.json` | further statements of Section 5 (42 checks) | checks | SymPy rationals | 3 |
| identities of Section 6 | `python3 check_seed_identities.py payoffs_201_2.json` | every formula of Section 6 derived again from the payoff table (50 checks) | checks | SymPy rationals | 6 |
| identities of Appendix A, Section A.2 | `python3 check_appendixA_A2_caps.py` | `lem:caps`, `f2:b:lem:cur1`, `f2:b:lem:q0`: 30 identities, 47 decisions by z3, corner values | checks | fractions, SymPy, z3 | 7 |
| Section A.3 | `python3 check_appendixA_A3_supports.py` | every identity and numerical inequality of the section: 160 passed, 0 failed | checks | SymPy rationals, fractions | 8 |
| Section A.4 | `python3 check_appendixA_A4_compact.py` | the compact set K*: 213 checks, 0 failed | checks | SymPy rationals, fractions | 16 |
| Sections A.5 to A.7 | `python3 check_appendixA_A5_A7_clock.py` | blocks, clock limit, marks: 49 checks, 0 failed (includes seeded random rational chains and 20000 exact samples, which are not part of a proof) | checks | SymPy rationals, fractions; z3 as a second method | 7 |
| Section A.8 | `python3 check_appendixA_A8_nonzero.py` | accumulation points with a nonzero value: 134 checks, 0 failures | checks | SymPy rationals, fractions | 4 |
| Section A.9 | `python3 check_appendixA_A9_zero.py` | accumulation points with value zero: 111 passed, 0 failed | checks | SymPy rationals, fractions | 7 |
| Section A.10 | `python3 check_appendixA_A10_limit.py` | from the limit to an equilibrium: 14 checks, 0 failed (identities also tested on seeded random rational data) | checks | fractions | 8 |
| Section A.11 | `python3 check_appendixA_A11_successions.py` | successions that cannot occur: 91 checks, all OK | checks | SymPy rationals | 6 |
| Section A.12 | `python3 check_appendixA_A12_runs.py` | runs of dates with support {0,2}: 96 checks | checks | SymPy rationals, fractions | 5 |
| Section A.13 | `python3 check_appendixA_A13_support023.py` | players 0, 2 and 3 quit together: 78 checks | checks | SymPy rationals, fractions | 5 |
| Section A.14 | `python3 check_appendixA_A14_pair.py` | no equilibrium avoids the pair: 61 passed, 0 failed (potential identity also on 400 seeded random rational dates; exact grid test) | checks | SymPy rationals, fractions | 10 |
| examples for `thm:approx` (Section 6) | `python3 example_worked_instance.py payoffs_201_2.json` | exact regret at every phase of profiles sigma_{N,h} with d_* replaced by 217549662233/74288571880196; worked instance N = 8, h = 1/100, period 21: maximal regret 0.008164626442924... (player 0, phase 13 counted from 0), bound 0.0531072 | phases | fractions | 9 |
| Table `po:tab` | `python3 example_table.py payoffs_201_2.json` | the rows of the table of the worked instance (LaTeX) | rows | fractions | 0.3 |
| the profile with period 12,309 (Section 6) | `python3 example_long_instance.py payoffs_201_2.json profile_period12309.json` | the stored profile agrees with the variant of the member N = 18 described in Section 6 (4096 dates on each stretch, probabilities rounded to multiples of 2^-48, zeros kept); regret at the first phase 0.0000099111420958012313518221060579548...; largest over all phases 0.0000099112297747693876161954564900745...; largest probability on a single-player stretch 1.032432e-05; below 1/100000 | phases | exact data; interval arithmetic in units of 2^-640, outward | 48 |
| the remark in Section 2 that game 201/2 satisfies the escape-game conditions of Simon (2007) | `python3 check_escape_game.py payoffs_201_2.json` | for continuation payoffs 1 < x_i <= 5 (the largest reward of each player is 5), the one-date game has no equilibrium other than joint continuation: one system for each of the 80 ways in which each player quits with probability 0, strictly between 0 and 1, or 1, not all 0; z3 answers `unsat` for all 80 | cases (80 systems) | z3, nonlinear real arithmetic; solver answers, no certificate | 3 |
| the remark in Section 2 that game 201/2 satisfies condition (ii) of Proposition 2.2 of Solan and Vieille (2001) | `python3 check_sv_condition.py` | for every continuation vector w in [-10,10]^4 with some coordinate at most 1 (10 is twice the largest absolute reward), every equilibrium of the one-date game in which joint continuation pays w, other than joint continuation, has a player who quits with positive probability and receives at most 1: covers of the quit probabilities by boxes for each of the 80 ways in which each player quits with probability 0, strictly between 0 and 1, or 1, not all 0; 321 covers, 1171 boxes examined, 746 boxes of the final covers, none open; the payoff table is typed in the program, which takes no argument and reads no file | boxes examined (1171); of the final covers: 746 | fractions | 22 |
