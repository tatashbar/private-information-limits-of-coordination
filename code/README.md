# Code

Eleven self-contained Python 3 programs for "Private Information and the Limits of Coordination". They use only the standard library and exact rational or integer arithmetic (`fractions.Fraction`, Python integers). No program reads or writes data files and none uses the network; each only prints. The saved output of each program is in `outputs/`, under the name of the program.

The statements of the paper are established by its proofs. The programs check finite instances of the constructions and the arithmetic of the reductions. No program tests a general theorem, NP membership, the three-player decision algorithm of Theorem 6, necessity in Section 3, the gluing for n > 11 in Section 4, or the lower bounds of Section 6. No program builds a game of Section 5.1 or a design for it, none tests the branch reduction of Section 5.1 or the necessity argument of Section 5.2, and none solves a design of Section 5. No general quantifier-elimination routine and no oracle for unresolved logarithmic comparisons is included.

Run times below were measured with Python 3.11 on a Windows 11 machine; each program finishes in about a second or less. Run every command from this folder. On Windows the printed lines end with CRLF; compare with `diff -u --strip-trailing-cr`.

The programs `check_orders.py`, `check_pair_cut.py`, `check_guards.py`, `check_radicals.py` and `check_spectrum.py` were first written in JavaScript; the exact Python versions here reproduce the recorded output of the JavaScript programs, except for the changes of printed labels stated below.

## check_orders.py (Section 2)

Command: `python3 -I -B check_orders.py` (under a second).

What it checks: a two-player witness (one adverse state split 1/2-1/2 over the orders 12 and 21, expected costs (2,2) below the budget 9/4, label funding); the base item table D_i(S) = 10 - 2|S| + I_i(S) (range [6,11], strictly decreasing costs, only the orders 123 and 321 reach total 24); the combinatorial step of the hybrid argument: on all twenty pairs of rank triples with six distinct ranks, one in order 123 and one in order 321, a single coordinate replacement cannot switch between the two orders; and six integer PARTITION fixtures in an earlier normalization (item states with prior proportional to the weights, slack 1/(1000A)), with the rounding gap and the funding of the one- and two-product designs.

What it does not check: the inequality alpha*beta <= 2*delta, the rounding bound 9*delta, or ties in the hybrid argument; the uniform-prior rational calibration of the text (see `check_calibration.py`). The labels K=1 / K=2 are read off the subset-sum decision, not computed from a product design. A part of the JavaScript program that checked margins appearing nowhere in the paper was dropped, so the last line now reads `Exact costs, hybrid order check and funding: PASS`.

## check_calibration.py (Section 2)

Command: `python3 -I -B check_calibration.py` (under a second).

What it checks: for four rational PARTITION instances (two yes, two no), the Bezout decomposition with 0 <= b_t < q_t and |b_0| <= m; that the gain in G minus the calibration costs equals 8A + eta exactly; 136 eta < 2/L; positivity and strict decrease of every table entry; the item order costs (10,8,6) and (6,8,10) with every other order at least 25; the calibration costs (d_t at 123, entries within 4 of d_t, order sums 3 d_t plus inversions); endpoint costs 8A +- 2 Delta with |Delta| >= 1/L; exact reserve funding of the two-product design and, in yes instances, of the one-product design. It takes M = 8 max(numerator) + 6, one admissible choice.

What it does not check: the direction from a one-product design to an exact partition (rounding of all product laws), which quantifies over all designs and is proved in the text.

## check_affine.py (Section 2)

Command: `python3 -I -B check_affine.py` (under a second).

What it checks: the four-player item table of Proposition 7 (exactly 1342 and 4123 reach total 40, the next total is 41, the cost vectors 10 +- (1,-1/2,3/2,-2), row ranges at most 7, and that removing any one actor leaves the two orders different, the combinatorial hybrid condition); a directed four-cycle with one actor outside the cycle, priced at zero, that both helps and is helped by cycle actors (cyclic prices solving lambda_{j+1} u_j - lambda_j v_j = 1, price-weighted minima projecting onto the four rotations); and four points of the three-player comparison boundary (vertices and an edge midpoint of the upper face, and its centroid).

What it does not check: the inequality alpha*beta <= 3*delta, the comparison theorem, Proposition 5, Theorem 4 or the decision algorithm of Theorem 6. The four-cycle is not the shortest imbalanced cycle of its component.

## check_multistate.py (Section 3)

Command: `python3 -I -B check_multistate.py` (about a second).

What it checks: strict positive own differences and the signs of all cross differences at every cube vertex; a four-state example with two favorable and two adverse potentials (strict cuts on all subsets and strict low inequalities, the reverse schedule in the game with favorable priors scaled by 999/1000, and a forward check in the true game in which each paid label has strictly positive gain against its planned predecessors and the endpoint equals the target); and the weak two-state example of Section 3.5 (the pair cut {1,2} exactly zero, the reverse recursion with a child call, and the weak-target deformation for eps = 1/10, 1/100, 1/1000). The paid path is printed in forward order.

What it does not check: the four-state example needs no child call, so the recursive step is exercised only by the two-state example; the bound it asserts on paid stages is n*m - 1 in total, not the per-player bound n + m. Player weights are one; no weights are recovered from payoff tables. It computes no least equilibrium of an arbitrary design and does not test necessity.

## check_pair_cut.py (Section 3)

Command: `python3 -I -B check_pair_cut.py` (under a second).

What it checks: the numbers of the example of Section 3.5: y2 = 2805/20116 makes the cut {1,2} exactly zero; the cuts and pooled low inequalities of the weak target and of the targets with y2 changed by +1/1000 (only the pair cut becomes negative) and -1/1000 (all cuts positive); a backward peel of the weak target (paid moves 1, 2, 1, 3; the first move of player 1 is stopped by the singleton cut of player 2, printed as `"why": 2`) and of the strict target in the game with favorable gains scaled by 999/1000.

What it does not check: the peel uses a simpler rule than the recursion of the text (it moves a player of a first minimal tight set) and ignores exhaustion of the favorable coordinate, which is harmless in this example; it does no forward incentive check and no deformation.

## check_guards.py (Section 4)

Command: `python3 -I -B check_guards.py` (under a second).

What it checks: for the blocks A, B (7 players) and C (6 players), all orders are enumerated: the minima 20235, 5356, 11, the minimum orders and their fibers by shared order (A 5/1/1, B 5/1/1, C 4/2/1), isolation within fibers, and the guard facts used in the gluing; for one copy of A and B (n = 11), the 10 x 10 difference determinant -1626336796461784796633310747638568 (the paper prints its absolute value) and the C private minor; the representation of every n from 17 to 2000 as 11 + 4k + 3c; that the point x_0 + (Q^-1, ..., Q^-d) is strictly inside the simplex, with M = d!(1+B_0)^d as in the text; and an independent subset dynamic program that gives the same minima and minimum orders.

What it does not check: only the 11-actor fixture is tested; larger n, replicated blocks and copies of C follow from the gluing argument of the text. The reserve cushion: the program computes the denominator of eta only; the inequalities that make the choice of eta work are proved in Section 4 and are not tested. Two printed labels were changed: line 4 now reads `Moment target simplex: PASS; reserve cushion denominator computed`, and line 6 says `enumeration`.

## check_logarithms.py (Section 5.2)

Command: `python3 -I -B check_logarithms.py` (under a second). With three rationals greater than one, `python3 -I -B check_logarithms.py x y z` checks that triple; `--dump-instance` prints the constructed payoff table and target.

What it checks: it builds the rational game of Section 5.2 from x, y, z (rho = 4, A = x y^2, B = x^4 z^2, C = x^3), checks 0 < d_i, y_i^f < 1, positivity, k = 1, l = rho, I = h, J = kappa h, the sector ordering at the rational endpoints named in the text, and recovers A, B, C from the game; it certifies the sign of (log y)(log z) - (log x)^2 by exact enclosures of logarithms, directly and through 3 log A log B - log C (log B + 4 log A), and, if neither resolves, tests multiplicative dependence of x and y exactly. Otherwise it prints UNRESOLVED.

What it does not check: it does not construct a signal design or compute a least equilibrium; the equivalence of implementation with the logarithmic comparison, including necessity, is proved in the text.

## check_radicals.py (Section 5.1)

Command: `python3 -I -B check_radicals.py` (under a second).

What it checks: k0^2 - 9/4 = s0^2; the window 1.65 < k* < 1.67 for X/K in [.998, 1.002]; the derivative bounds behind "below .415 at t_0" and "above .48 at t = 2"; r_1 > .425; for each radicand the exact identity S_j^2 - 9 D_j^2 = d_j, u_j/v_j >= .99 and S_j^2 in [d_j, 1.0001^2 d_j]; the window for K; positivity of p and R; B^2 - (K/9)^2 = (3K/(18 s0))^2, so R is the threshold at X = K; and the strict sign for one instance with X < K and one with X > K (two radicals each, M = 1024).

What it does not check: it builds no game, no design, no reserve curve H(t), no caps F(beta) and no threshold T, and does not test the branch reduction or the polar argument of Section 5.1.

## check_spectrum.py (Section 6)

Command: `python3 -I -B check_spectrum.py` (under a second).

What it checks: five small designs, three independent reciprocal ones (delta = 1/2, 1/7, 1/3) and two correlated two-index ones (delta = 2/5, 4/7), with a = b = m + 2 and P = 2. For each: the total-cost identity over all serialized interleavings of one A-type's and one B-type's crossings; positivity and monotonicity of costs; that each label's planned bill is the same at every tier and that the favorable marginals sum to one; and the least best response, by simultaneous iteration from zero, reaching the top (`"iterations"` counts its steps).

What it does not check: it does not enumerate orders of the designs and does not search over signal laws. The last line checks only a divisibility predicate, not a game; it now reads `spectrum predicate controls PASS (arithmetic only: 2/5, 4/7 and three levels not in the predicate)`.

## check_windows.py (Section 6)

Command: `python3 -I -B check_windows.py` (under a second).

What it checks: rational instances of the inequalities used in the proof of Theorem 14: at midpoints for L < 40, 2r(delta - r) >= dist/2, dist >= delta^2/4 and 120 eps < dist/2 with eps = delta^2/4096; the truncated-budget inequality 2 delta (1 - J delta) >= min(delta, 1/J - delta) on a grid; and the label bound at L = 2^h for h up to 64.

What it does not check: these inequalities hold in general by short algebra, so the program is a check of the constants (C_0 = 120), not evidence for the theorem.

## check_many_offsets.py (Section 6)

Command: `python3 -I -B check_many_offsets.py` (about a second).

What it checks: it builds the correlated J, J+D design for two offset vectors with three or more levels (0, 1/4, 3/5 at eps = 1/12; 4/5, 1/5, 1/3, 1/5, 3/5 at eps = 1/18), with H = 1 + ceil(2K/eps): the law of D and its tails; that A's maximal planned debit equals g_A exactly; that B's interior labels pay exactly g_B per unit of mass and the boundary excess is at most K/H; and that the favorable budgets sum below one and strictly fund every planned same-label tier. "H components upper" is the component count of this construction.

What it does not check: it does not iterate best responses (the least equilibrium follows from the induction in the text), does not test the lower bound of Theorem 15, and does not build the pure-G top label. It asserts that every atom of D is positive, so it does not cover offsets whose spread is exactly one.
