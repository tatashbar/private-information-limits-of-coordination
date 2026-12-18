# Private Information and the Limits of Coordination: Exact Implementation, Hidden Correlation, and Computation

Tohid Atashbar. Version v1.0, 12 December 2026. Not yet peer reviewed.

Archived on Zenodo: https://doi.org/10.5281/zenodo.25109693 (all versions). Version 1.0: https://doi.org/10.5281/zenodo.25109694 .

## What this is

A paper (`paper/private_information_limits.pdf`, with its LaTeX source `paper/private_information_limits.tex`) and the
programs that check its constructions on finite instances, with their saved outputs. Repository:
private-information-limits-of-coordination.

- `paper/`: the paper and its source.
- `code/`: eleven Python programs and `README.md`, which describes every program.
- `code/outputs/`: the saved output of each program.

## The question

A designer who sees the payoff state sends private messages to the players of a coordination game, and the
players coordinate in the least equilibrium. Which targets can be implemented exactly when the messages may not be
correlated (one product law of messages in each state), may be correlated only through a hidden scenario (a
mixture of a bounded number of product laws), or may be combined with a public announcement?

## What is in the paper

1. A player-count threshold (Section 2). With binary actions, one favorable state with constant gains and adverse
   states with pure costs, exact full adoption with conditionally independent messages is decided by a linear
   program with two players and is NP-complete for every fixed number of players from three on, even with a
   uniform prior, unary rational data and the promise that two product laws per state suffice. With additive
   pairwise effects the problem is polynomial with three players and NP-complete with four. Weighted potential
   costs and balanced directed networks remove the gap between independent and correlated messages.
2. A subset test for potential games (Section 3). When payoff signs are common within each state and the
   potentials share player weights, a statewise product target is implementable with independent messages exactly
   when it passes subset inequalities and a pooled condition for nonadopters.
3. A sharp hidden cap (Section 4). n product components per state always suffice in the binary model; for
   n = 11, 14, 15 and every n >= 17 some game with one adverse state needs all n, also with public disclosure under
   a uniform per-branch cap.
4. Exact numerical barriers (Section 5). With free public disclosure and three players, comparing a sum of square
   roots with an integer reduces to exact implementation; with two players and opposite state preferences, a strict
   comparison of (log x)^2 with (log y)(log z) for rationals x, y, z > 1 reduces to it.
5. Several thresholds (Section 6). In a two-player multilevel family with a vanishing bonus, independent messages
   work for every small bonus exactly when the tier offsets take one value or two values whose difference is a
   reciprocal 1/L; the smallest bonus is of the order of the distance to this set; the feasible set is not
   semialgebraic; with three or more distinct offsets the number of hidden components must grow like the inverse
   bonus.

Section 1.1 states, for each pair of results that could look contradictory, the hypothesis that separates them.

## What is known and is used as such

The subset inequalities of Section 3 are the sequential obedience conditions of Morris, Oyama and Takahashi
(2024, Appendix A.4, Proposition A.2) for potential games, applied to product outcomes after dividing by the
common weights; their necessity follows from their Theorem A.1(1). What is new there is sufficiency with
conditionally independent messages, the bound of n + m labels per player up to the boundary of the feasible set,
the backward construction and the closure statement. The upper bound of Section 4 combines their order
representation with a Caratheodory count. The comparison theorem for three independent variables is due to
Trybula (1961) in the form of Suck (2002). The coordinates, clocks and control of Section 5.2 are taken from
Atashbar (2026), When Independent Signals Cannot Reach the Limit (Zenodo, doi:10.5281/zenodo.25108505); the
density argument of Section 6.5 adapts that of Atashbar (2026), Hidden Randomness in Coordination Games (Zenodo,
doi:10.5281/zenodo.25108196), and the necessity machinery of Section 6 follows Atashbar (2026), When Does a Finite
Seed Suffice? (Zenodo, doi:10.5281/zenodo.25108768). The hardness of zero private dependence with succinct
pairwise gains and a growing number of players is in Atashbar (2026), A Uniform Information Frontier for
Coordination Games (Zenodo, doi:10.5281/zenodo.25108379); neither hardness result implies the other.

## Limits

- Binary actions except in Section 6, which treats one two-player multilevel family; finite supermodular games,
  a fixed prior, explicit payoff tables, whose size grows as 2^n in the number of players.
- Section 5.1 shows hardness relative to the sum-of-square-roots problem, not NP-hardness or membership in any
  class. Section 5.2 reduces a strict comparison of products of logarithms; its equality case is decidable under the
  four exponentials conjecture, which is open; nothing is claimed about undecidability.
- The sharpness in Section 4 covers n = 11, 14, 15 and every n >= 17; the cap is not attained for n = 2, and the
  other sizes are open.
- A remark on additive approximation in Section 2 is a sketch.
- The programs check finite instances: no program tests a general theorem, NP membership, the three-player
  decision algorithm, necessity in Section 3, the gluing for n > 11 in Section 4, the branch reduction of
  Section 5.1, the necessity argument of Section 5.2 or the lower bounds of Section 6, and no program builds a game
  of Section 5.1.
- The checks share the limits of AI-assisted checking. The results have not yet been peer reviewed.

## How to check

The programs need Python 3 and use only the standard library and exact arithmetic. Run every command from the
folder `code/`; each finishes in about a second:

- `python3 -I -B check_orders.py`: two-player witness, base item table, hybrid switching step, integer PARTITION
  fixtures (Section 2).
- `python3 -I -B check_calibration.py`: the uniform-prior rational calibration of the three-player reduction.
- `python3 -I -B check_affine.py`: four-player item table, a directed four-cycle, comparison boundary points.
- `python3 -I -B check_multistate.py`: four-state example and weak two-state recursion (Section 3).
- `python3 -I -B check_pair_cut.py`: the numbers of the example of Section 3.5.
- `python3 -I -B check_guards.py`: block tables, guards, determinant and interior point for n = 11 (Section 4).
- `python3 -I -B check_logarithms.py`: the rational game of Section 5.2 and certified signs.
- `python3 -I -B check_radicals.py`: constants and encoding arithmetic of Section 5.1.
- `python3 -I -B check_spectrum.py`: five designs of Section 6 with the least best response.
- `python3 -I -B check_windows.py`: the window inequalities of Theorem 14.
- `python3 -I -B check_many_offsets.py`: the correlated many-offset design.

`code/README.md` says what each program checks and what it does not check. The saved outputs are in
`code/outputs/`.

To build the paper, run `pdflatex private_information_limits.tex` three times in `paper/`. The reference list is
written out in the source, so no bibliography program is needed.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Astra 6.2 (OpenAI)
and Claude Fable 5.2 (Anthropic), inside his own AI modeling tool, Economic Modeling Studio ("The Studio"),
https://github.com/tatashbar/Economic-Modeling-Studio, under the author's direction and step-by-step guidance;
the results and proofs were obtained mainly with Astra 6.2; Claude Fable 5.2 was used for checks and
corrections. See the section of that name in the paper. The author has read the statements of the results and followed the overall structure of the proofs, but has not checked every argument line by line. The line-by-line verification was delegated to a second AI system, Claude Fable 5.2, which checked the arguments separately and corrected them where needed. The author is responsible for the content and for any
errors.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive
Board, or IMF management.

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

> This repository is part of my **experiments** with [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio), using different AI models ([summary of all repositories](https://github.com/tatashbar/tatashbar/blob/main/REPOSITORIES.md)). I choose each problem, suggest how to attack it, and guide the work step by step. I follow the main reasoning, and accept it, reject it, or suggest another way. I usually do not read every line of the texts or the code, except in specific cases. So if you ask me later about a specific line, I will most probably need to go back and read it to refresh my memory. Any errors are mine. The results are not yet peer reviewed.
