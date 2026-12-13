# When entering one turn earlier changes escape into capture at a fold of cycles

The [A4 paper](paper.pdf) and [LaTeX source](paper.tex) are self-contained.
The main example in Sections 5–7 is the **modified Hindmarsh–Rose neuron**.
The source for Sections 2–4, including the sharp counterexample, and the
vector artwork for Figure 1 are unchanged from the preceding edition.

## What changes at the switch

Write `E = 10^6 ε`. Only the coefficient ε of the slow equation varies
in the nominal experiment. From the same initial state, count voltage
maxima at strictly positive times. Copy the entire state at the first
maximum at or below the threshold and stop the recovery equation **in
the copy only**. The signed load is `b = -z` in the notation of
[Burke et al., equations (4)–(5) and Figure 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC3496470/).
The peak rule and the release are specified in (5.2)–(5.3).

| Range of E | First qualifying peak | Frozen copy |
|---|---:|---|
| 9.5 through just below E_f | 13 | Attracting cycle |
| E_f in (9.6666, 9.6667) | 13 | Cycle at the fold |
| Strictly between E_f and E_s | 13 | Finite exit, then rest |
| E_s in (9.9871, 9.9872) through 10.2 | 12 | Attracting cycle |

At every E from 9.8 through 10.2 both peaks are present. Freezing at
12 gives capture and freezing at 13 gives escape even at **the same E**.
The increasing loads on the two separate branches can therefore produce
a downward jump of the selected load. Figure 3 compares the two copies
over the entire bracket for E_s.

Theorem 3.1 uses the normalized offset at one reference rate, the
derivative at the earlier peak and the load gained in one turn.
For the application these give strict margins 0.0087 and 0.0024.
Convergence to rest after exit requires the additional planar estimate
(6.12). No conclusion about the eventual behavior of the original
trajectory with recovery still active is needed.

Corollary 5.2 permits simultaneous threshold shifts of magnitude at most
2.5e-7 and additive feedback of magnitude at most 3e-4 before rate
scaling, with the support condition in (5.5). Its quantitative conclusion
concerns the switch in [9.8, 10.2]. The wider class of small smooth
perturbations in Theorem 4.1 gives local exit versus capture. The
unperturbed values of E_f and E_s are not universal constants.

## Running locally

Run commands from the directory containing this README. The principal
verification uses C++20 with signed `__int128`, GNU Make and Python 3
with its standard library. All verification is offline. No external
trajectory data are needed.

| Command | Operation |
|---|---|
| `make verify` | Check the distributed files against SHA256SUMS. |
| `make quick` | Recheck the numerical deductions from both archived interval tables and the graph bounds using exact fractions. |
| `make check` | Reintegrate the equations and derivatives on the full domains, check the inequalities, and compare the resulting TSV files byte for byte to the standard tables. |
| `make refine` | Repeat with a finer grid, higher Taylor order and higher precision. |
| `make physical` | Optional independent interval integrations in physical time with python-flint, including peak detection and a check of the derivatives of the frozen map. |
| `make pdf` | Run pdfLaTeX three times using the included vector figures. |
| `make figures` | Regenerate all three vector figures using Matplotlib. |

Run `make verify` before regenerating the PDF or figures. A different TeX or
Matplotlib installation can change their bytes. The build directory defaults
to `.build` and may be changed by passing `BUILD=/path/to/directory` to make.
No compiled executable is shipped. The proof and figure targets check for
failed bounds and return a nonzero exit status on failure.

The tested environment used GNU C++ 15.2, Python 3.14, pdfTeX 1.40.28 with
TeX Live 2025, python-flint 0.9.0 (FLINT 3.6.0) and Matplotlib 3.11.1.
The last two Python packages are needed only for `make physical` and
`make figures`, respectively. The A4 sources use amsart, geometry, Latin
Modern, amsmath, amssymb, mathtools, microtype, graphicx, booktabs, xcolor
and hyperref.

## What to inspect

The verification algorithm and its error bounds are in Appendix A.
All paths below are relative to [reproduction](reproduction/).

* `interval.hpp` parses the decimal inputs as integer ratios. It uses
  outward rounding on a dyadic grid and checks endpoint range. All grid
  operations and decimal exports use integers. `jet.hpp` implements the
  first variations and half the second variation in the radius.
* `model.hpp` contains the original data, root enclosure, angular charts
  and the fields used for tube bounds. In the frozen calculation the
  second coordinate is the equilibrium voltage c. In the moving calculation
  it is the normalized load gain w.
* `flow.hpp` proves inclusion of the augmented solution on each cell,
  computes the Taylor polynomial and remainder, and propagates the global
  derivatives. The central trajectory is enclosed separately.
* `feedback.hpp` treats the change in feedback as an independent bounded
  scalar input on the last turn. It estimates differences at equal angle
  and uses no derivatives of the feedback perturbation.
* `enclose.cpp` produces `normal.tsv` and, when built with `-DREFINED`,
  `fine.tsv`. Each non-comment row gives a key and inclusive lower and
  upper endpoints rounded outwards to 15 places after the decimal point.
  `audit.py` verifies the inequalities, including domain checks, the
  support restriction, the location of the fold, and the margins of the
  theorem. `make quick` alone does not recompute the enclosures.
* `contrast.cpp` produces `contrast.tsv` and `contrast-fine.tsv` for
  Figure 3. Rows give the quantity, grid index and bounds.
  `plot_bounds.py` checks the zero brackets and interpolation bound.
  Figure 2 uses the proven slope and drift bounds directly.
* `physical_time.py` integrates in the original variables with the
  harmless shift X−1. Time steps have length 1/32. A degree-104 Taylor
  polynomial and an interval coefficient of order 105 are used in the
  moving equations. A sign test on velocity or acceleration excludes
  missed extrema in each cell. Interval Newton iteration encloses the
  event when the endpoint signs differ. The frozen calculation uses
  degree 52. Only after detecting each peak are archived bounds consulted.
  For the seven sampled rates, the six successive secants of the gate
  residual, both normalized loads and their difference are checked
  against the corresponding derivative bounds.
* `physical_derivatives.py` integrates the first and second variational
  equations independently at three frozen inputs. At a peak time T the
  second derivative of the returned voltage in its initial value a is
  `X_aa(T) − X_at(T)^2/X_tt(T)`. Omitting the peak-time correction would
  give a different result. The sign is reversed for the displacement in
  the coordinate x = 1.29 − X. Both physical-time tests are point checks.
  The uniform proof comes from the angular calculation.
  `physical-expected.txt` records the reference output.

## Terminology

The [literature note](RELATED-WORK.md) distinguishes stopping the
parameter after a warning, phase tipping, spike adding, and the choice
of the first eligible peak in the present experiment.
