# Programs for "The Second-Moment Exponent of the Number of Nash Equilibria in Random Bimatrix Games Is Attained at a Symmetric Point"

All `*.js` programs use outward-rounded interval arithmetic on integers times 10^-18 (JavaScript BigInt), no packages, no file or network access. They print one result and stop with an error if a tested inequality fails. Floating point is used only to choose trial values, which decide nothing.

`exterior_cover_second.py` is a second, separately written interval cover of the same region as `global_exterior_cover.js`, in Python with the interval type of mpmath (96 bits); it evaluates Phi_2 by Owen's T function instead of quadrature.

Run from this folder. Requirements: Node.js 12 or later; Python 3 with mpmath (pip install mpmath).

Saved outputs are in `../outputs/`. `../run_all.sh` reruns everything and writes the new outputs to `../outputs_rerun/`, so they can be compared with the saved ones (set `NODE` to a Node.js executable and `PYTHON` to a Python 3 with mpmath if the defaults `node` and `python3` do not apply). The second cover also prints its run time; that line is kept out of the saved output. Times are on one core of a desktop computer.

| Program | Command | Time | What it checks | Statement it supports |
|---|---|---|---|---|
| `global_exterior_cover.js` | `node global_exterior_cover.js` | 22 s | min over z of W below the lower end of exp(.571578/2) on [0,.98] x [0,3] outside R = [.280,.288] x [.764,.772]: 1,184 boxes tested, 662 accepted, 14 set aside in R, 0 unresolved, worst bound 1.330811603803085997 | Proposition 17 (exterior), Theorem 1 |
| `exterior_cover_second.py` | `python3 exterior_cover_second.py` | 21 s | the same cover by a separately written program: 377 boxes accepted, 0 unresolved, worst bound 1.330811607615686; also the two tail constants | Proposition 17 (second cover) |
| `global_witness_region.js` | `node global_witness_region.js` | 1 s | on all of R: dW/dz at z = 0 at most -0.014320, at z = 0.3 at least 0.024915; W_2 at most 0.209617 for z in [0,.3]; Phi(t)^2 at least 0.603125 | Proposition 18 (witness region), Theorem 1 |
| `global_lower_bound_and_tails.js` | `node global_lower_bound_and_tails.js` | 1 s | tail constants 1 + 1.5 e^-4.5 < 1.0166635 and max of Phi(t) + .7 e^(-t^2/2) < 1.3107022; objective at the known point at least 0.571578008273657870 (repeats a value of the earlier paper; not needed) | Lemma 16 (tails) |
| `check_global_outputs.py` | `python3 check_global_outputs.py` | <1 s | tests the three saved global outputs against the inequalities used in the proof | Theorem 1 |
| `local_low_correlation.js` | `node local_low_correlation.js` | 3 s | low correlations and the first reference value (half-width 5e-5) | Proposition 21, Theorem 2 |
| `local_far_correlation.js` | `node local_far_correlation.js` | 71 s | far correlations, the tail inequality, reference value H (on C) | Proposition 21, Theorem 2 |
| `local_window.js` | `node local_window.js` | 37 s | brackets, concavity and end slopes on the correlation window (half-width 5e-5) | Proposition 21, Theorem 2 |
| `local_outer_hessian.js` | `node local_outer_hessian.js` | 9 s | narrow brackets; enclosure of the Hessian of F on C | Theorem 2 |
| `local_outer_gradient.js` | `node local_outer_gradient.js` | 1 s | inner residual; enclosure of the gradient of F at X_c | Theorem 2 |

The statement numbers refer to version 1.0 of the note.
