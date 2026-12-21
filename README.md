# Game 201/2: Exact Nonexistence and the Unattained Zero-Regret Infimum

Tohid Atashbar. Version v1.3, 14 December 2026. Not yet peer reviewed.

Series. This paper is Part 3 of a series on undiscounted quitting games. Part 1:
[A Finite Certificate for Exact-Equilibrium Nonexistence in Cyclic Quitting Games](https://github.com/tatashbar/quitting-games-nonexistence-certificate),
doi:10.5281/zenodo.25037246. Part 2:
[Logarithmic-Period Approximation in Tournament Quitting Games](https://github.com/tatashbar/tournament-quitting-games-logarithmic-period),
doi:10.5281/zenodo.25039623. Part 4:
[Robust Nonattainment of Nash Equilibrium in a Four-Player Quitting Game](https://github.com/tatashbar/quitting-game-robust-nonattainment),
doi:10.5281/zenodo.25067942. Part 5:
[Exact Nonexistence and Logarithmic Periods in Forked Quitting Games](https://github.com/tatashbar/quitting-games-forked-nonexistence),
doi:10.5281/zenodo.25072200. Part 6:
[Public-State Complexity of Targeted Equilibria in Quitting Games](https://github.com/tatashbar/quitting-games-public-state-complexity),
doi:10.5281/zenodo.25077892. Part 7:
[Private Memory Tradeoffs in Quitting Games](https://github.com/tatashbar/quitting-games-private-memory),
doi:10.5281/zenodo.25078036. Part 8:
[The Rank Boundary for Periodic Equilibrium in Quitting Games](https://github.com/tatashbar/quitting-games-rank-boundary),
doi:10.5281/zenodo.25080276. Part 9:
[Joint Quitting in Approximate Equilibria of Quitting Games](https://github.com/tatashbar/quitting-games-joint-quitting),
doi:10.5281/zenodo.25080673. Part 10:
[Exact Equilibrium and Infinite Clocks in Three-Player Quitting Games](https://github.com/tatashbar/quitting-games-infinite-clocks),
doi:10.5281/zenodo.25102385. Part 11:
[The Cost of Restricting Who Can Quit Together](https://github.com/tatashbar/quitting-games-restricted-supports),
doi:10.5281/zenodo.25181579. Further parts are in preparation. Each part can be read on its own. The current list of
parts, with a link to the repository of each (paper, programs and saved outputs), is at
https://github.com/tatashbar/tatashbar/blob/main/REPOSITORIES.md (section Quitting games).

Archived on Zenodo: https://doi.org/10.5281/zenodo.25059070 (all versions). Version 1.3: https://doi.org/10.5281/zenodo.25204718 . Version 1.2: https://doi.org/10.5281/zenodo.25107942 . Version 1.1: https://doi.org/10.5281/zenodo.25068367 . Version 1.0: https://doi.org/10.5281/zenodo.25059071 .


## What this is

A paper (`paper/game201.pdf`, with its LaTeX source) and the programs for its computer-assisted steps, with
their saved outputs (`code/` and `code/outputs/`).

## Summary

In an undiscounted quitting game each player chooses at every date whether to continue or to quit, and the game
ends as soon as somebody quits. Solan (2001) showed that a three-player game of this kind can have no exact Nash
equilibrium although it has approximate equilibria of every precision (Solan 1999). The paper studies one
four-player game, given by a table of integer payoffs and labelled 201/2, which has neither the cyclic nor the
tournament structure of the games treated in the two companion papers
(https://github.com/tatashbar/quitting-games-nonexistence-certificate and
https://github.com/tatashbar/tournament-quitting-games-logarithmic-period). Earlier notes in the public repository elazarg/UniformEquilibrium (folder math/exports,
17 and 18 November 2026) state the absence of exact equilibrium for other four-player tables and, for some
of them, periods of order log(1/epsilon); game 201/2 is not among those tables, and the proofs of the notes were not
verified here. It proves three results.

1. The game has no exact Nash equilibrium in independent strategies. The proof covers all strategies and
   assumes neither stationarity nor periodicity.
2. For every integer N >= 1 and every h in (0,1) an explicit periodic profile, with period at most
   N + 6 + 1/(10h), has regret at most 4h + 40 (2/5)^N at every phase, against arbitrary unilateral deviations,
   including never quitting. So the infimum of the regret over all profiles is zero, and it is not attained.
3. If the reward of player 1 when all four players quit together is raised by kappa >= 0 and nothing else is
   changed, an exact equilibrium exists if and only if kappa >= 9. At and above the threshold there is an exact
   equilibrium in which players 0 and 1 quit at the opening date and players 2 and 3 quit there with probability 1/2.

Limits. The results are about one payoff table and about one of its entries; no other game is classified, and
nothing is claimed for a decrease of that entry. They concern exact equilibria and regret in independent
strategies, without correlation and without public signals. The proof of the first result, and with it the
nonexistence part of the third, is computer-assisted: several steps are finite computations in exact rational
arithmetic or in interval arithmetic with rational endpoints, among them covers in which 14,995, 20,535, 3,843
and 117 boxes are examined; these cannot be checked by hand. The bound of the second result also rests on a
computation (Lemma 6.2 of the paper): the location of one root of a polynomial of degree 13 and the
verification of finitely many strict inequalities on an interval around it, both in exact rational arithmetic. The existence of approximate equilibria, and of periodic ones, is not the contribution: subject
to finite verifications described in the paper, it follows from Propositions 2.2 to 2.4 of Solan and Vieille (2001)
and from the escape-game theorem of Simon (2007). The existence of approximate equilibria also follows, without
any finite verification, from a later theorem of Schiffner (2026); that theorem does not give periodic ones. What is
proved is the explicit periodic profile, its period and the bound on its regret; the period is of order 1/epsilon for regret
epsilon and is not claimed to be the smallest possible. No positive lower bound on regret is claimed.

Changes from version 1.2. The passages on the existence of approximate equilibria, in the abstract (one new
sentence) and in Section 2 of the paper, now mention a theorem of Schiffner (2026), which gives approximate
equilibria in every quitting game, though not periodic ones. The reference list has three new entries. No
theorem, proof, number or program was changed.

Changes from version 1.1. The description of the results of Solan and Vieille (2001) and of the definition of
an escape game of Simon (2007) in Section 2 is corrected, and the existence of periodic approximate equilibria of
game 201/2 is credited to Solan and Vieille. The program `code/check_sv_condition.py`, which verifies the condition
of Solan and Vieille used in Section 2, is added, with its saved output. No theorem, proof or number was changed.

Changes from version 1.0. A footnote on the title names the series of which this paper is a part and the other
parts. No statement, proof, number or program was changed.

## How to run

Python 3.11 was used for the saved outputs; any Python 3.8 or later should do. `code/README.md` gives the command of each program, the statement of the paper that it
supports and what it needs beyond the standard library. The saved outputs are in `code/outputs/`,
one file `<program>.txt` for each program, `<program>` being the name of the program without its
extension, or `<program>_<argument>.txt` for the two programs that are run twice, with different arguments
(`cover_support0.py` with 40 and 64, `cover_two_023_dates.py` with 13 and 013). To rebuild the paper: `pdflatex game201.tex`, three times, in `paper/`; the
reference list is written out in the source, so no bibliography program is needed.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Claude Fable 5.2
(Anthropic) and Astra 6.2 (OpenAI), inside his own AI modeling tool, Economic Modeling Studio ("The Studio"),
https://github.com/tatashbar/Economic-Modeling-Studio, under the author's direction and step-by-step guidance;
see the section of that name in the paper. The author has read the statements of the results and followed the overall structure of the proofs, but has not checked every argument line by line. The line-by-line verification was delegated to separate AI-assisted checks of the arguments, with corrections where needed. The author is responsible for the content and for any errors.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive
Board, or IMF management.

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *Game 201/2: Exact Nonexistence and the Unattained Zero-Regret Infimum.* Version 1.3, 14 December 2026. https://doi.org/10.5281/zenodo.25059070 (all versions); https://github.com/tatashbar/quitting-game-201-2-exact-nonexistence.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
