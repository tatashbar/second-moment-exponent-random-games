# The Second-Moment Exponent of the Number of Nash Equilibria in Random Bimatrix Games Is Attained at a Symmetric Point

Tohid Atashbar. Version v1.0, 15 December 2026. Not yet peer reviewed.

Archived on Zenodo: https://doi.org/10.5281/zenodo.25253441 (all versions). Version 1.0: https://doi.org/10.5281/zenodo.25253442 .

## What this is

A note (`paper/second_moment_exponent_note.pdf`, with its LaTeX source `paper/second_moment_exponent_note.tex`), the programs behind its computer-assisted steps, and their saved outputs.

- `paper/`: the note and its source.
- `code/`: the programs and `README.md`, which describes every program, what it checks, its command, its run time and the statement it supports.
- `outputs/`: the saved output of each program.
- `run_all.sh`: reruns every program and writes the new outputs to `outputs_rerun/`, for comparison with `outputs/`.

## The question

Let N_n be the number of Nash equilibria, mixed ones included, of an n x n bimatrix game whose 2n^2 payoffs are independent standard normal. An earlier paper by the author, "The Typical Random Game Has Fewer Nash Equilibria Than the Average" (https://doi.org/10.5281/zenodo.25111642, all versions; numbering of version 1.1), shows in its Theorem 14 that beta_2 = lim (1/n) log E N_n^2 exists and equals the supremum of an explicit function F_alpha(x, y) of the support fraction alpha and the two overlap fractions x, y. Its Conjecture 4 states that beta_2 equals beta_2^sym, the value of a symmetric tilt problem defined there.

## What is in the note

1. Theorem 1 (global). Taking Theorem 14 of the earlier paper as given, beta_2 = beta_2^sym, so Conjecture 4 holds. The supremum is attained at a point (alpha, x, x) with 0 < x < alpha < 1/2, and the same value is attained in the symmetric tilt problem. The proof bounds the two-overlap problem by its diagonal through an increasing-differences argument, removes the two entropy variables by a Gibbs step, and locates a maximiser of the remaining two-variable function in the rectangle R = [0.280, 0.288] x [0.764, 0.772] of correlations and thresholds by interval arithmetic; at that maximiser the upper bound is a value of the symmetric tilt problem.
2. Theorem 2 (local). On the cube of half-width 2.5 x 10^-6 around (alpha, x, y) = (0.3275115, 0.1312141, 0.1312141), F is strictly concave, with Hessian at most -1.4587 times the identity; it has exactly one stationary point there, which is its maximiser on the cube and satisfies x = y.

## Status of the claims

- Taken from the earlier paper: Theorem 14 (the existence of beta_2 and its variational representation); the definitions of F_alpha and of the symmetric tilt problem; the closed form of the cumulant function (its Remark 21); and the lower bound beta_2 >= 0.5715780 (its Theorem 1).
- Proved in the text: the lemmas and propositions of Sections 2 and 3 other than Propositions 17 and 18, the tail bounds as inequalities between explicit constants, the deduction of Theorem 1, and the deductions of Section 4.
- Proved with computer assistance, by the programs in `code/`: the exterior cover (Proposition 17, `global_exterior_cover.js`, with a second cover by a different method, `exterior_cover_second.py`, that agrees); the inequalities on R of Proposition 18 (`global_witness_region.js`); the decimal values of the two tail constants (`global_lower_bound_and_tails.js`); and the numerical inequalities of Section 4 (the five `local_*.js` programs). The program `global_lower_bound_and_tails.js` also repeats the value 0.5715780 of the earlier paper; this is not needed.

## Limits

- Theorem 1 is an equality of values, proved given Theorem 14 of the earlier paper, which is not reproved here.
- A global maximiser of the reduced profile lies in R and its Gibbs point attains the supremum with x = y, but uniqueness of the global maximiser is not proved.
- Theorem 2 is local. The inner optima of the points of its cube fill only a small part of R, so the two theorems together do not give uniqueness either.
- The computer-assisted steps are interval computations by the named programs, not formal proofs. The truncation remainders of the series are bounded in the text, not by the programs; the second cover relies on the directed rounding of the interval type of mpmath.
- Independent standard normal payoffs only. The results have not yet been peer reviewed.

## How to check

The JavaScript programs need Node.js 12 or later and no packages; the second cover needs Python 3 with mpmath. Run each command from the folder `code/`, for instance `node global_exterior_cover.js`; `code/README.md` gives every command and run time. `run_all.sh` reruns everything (set `NODE` and `PYTHON` if the defaults `node` and `python3` do not apply). To build the note, run `pdflatex second_moment_exponent_note.tex` three times in `paper/`; the reference list is written out in the source, so no bibliography program is needed.

## How this work was carried out

The modeling work in this note was carried out by the author with the use of two AI systems, Astra 6.2 (OpenAI) and Claude Fable 5.2 (Anthropic), under the author's direction and step-by-step guidance. See the section of that name in the note. The author has read the statements of the results and followed the overall structure of the proofs, but has not checked every argument line by line. The line-by-line verification was delegated to a second AI system, Claude Fable 5.2, which checked the arguments separately and corrected them where needed. The author is responsible for the content and for any errors.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive Board, or IMF management.

## Licence

Note, saved outputs and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *The Second-Moment Exponent of the Number of Nash Equilibria in Random Bimatrix Games Is Attained at a Symmetric Point.* Version 1.0, 15 December 2026. https://doi.org/10.5281/zenodo.25253441 (all versions); https://github.com/tatashbar/second-moment-exponent-random-games.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
