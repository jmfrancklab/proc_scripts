# Notes on `fixing_herm` and `fixing_herm_noexp`

## Historical scope

This comparison concerns the branches **before Atahan Garip began working on them**:

- `fixing_herm`: `335717fd` (John Franck, April 18, 2025).
- `fixing_herm_noexp`: `d0dc8267` (John Franck, April 1, 2025).

These are the local branch tips. The later remote commits, including the 2026 merge of `master`, defensive checks, synthetic tests, and scalar compatibility fixes, are outside this comparison. The last shared ancestor is `79fe6061`, reached through merges from `fixing_herm` into `fixing_herm_noexp`; the history includes exchanges between the branches rather than a single clean split.

## Why choosing a frequency window matters

Automatic signal-window selection is a central subject of this work.
It supplies both the frequency region used to estimate phase/echo timing
and the region ultimately integrated:

- `fid_from_echo` takes an expanded frequency slice
  before transforming to time and running the Hermitian
  test to determine echo timing (equivalent to a
  first-order phase correction).
  A narrower slice helps establish the relative signs
  before averaging for that test; after centering,
  `zeroth_order_ph` determines the
  frequency-independent phase from the echo-center
  point.
- `rough_table_of_integrals` uses the narrow window for
  zeroth-order phase estimation and the final integral,
  and an expanded window for pathway selection and
  rough alignment.
<!-- TODO ☐:  the following would be better organized as a bullet list -->
- End users are intended to start from scripts like
  `examples/proc_Ep.py` (enhancement) or
  `examples/proc_FIR.py` (inversion recovery):
  both call `rough_table_of_integrals` to
  orchestrate bounds detection, zeroth-order phasing,
  pathway selection, echo processing, alignment, and
  integration before experiment-specific fitting.
  For echoes, that routine passes the selected data and
  bounds to `fid_from_echo`, which prepares the
  expanded slice and calls `hermitian_function_test`
  for first-order phasing.
  `examples/Hermitian_Phasing.py` demonstrates the
  lower-level timing algorithm rather than this
  complete workflow.
  The exponential branch has an unfinished keyword
  rename in this connection, described below.

The window excludes out-of-band noise from phase and alignment estimates and defines which frequencies contribute to the integral, including for ordinary FIDs. That role predates these branches; their purpose is to improve its reliability, especially when the initial time origin gives a poor estimate of the echo center.

## What was inherited, and what changed?

**Nested thresholding was already in the base code.** Commit `0f7ab496` (June 30, 2023) introduced the selection of low-threshold intervals containing a half-height interval. The pre-branch code also already joined nearby fragments when their gaps were smaller than the widest selected fragment, rejecting more widely separated peaks; that logic appears in `6a02465f` (June 27, 2024). Both commits entered `master` through [PR #76, `jf_review_actual`](https://github.com/jmfrancklab/proc_scripts/pull/76), merged as `5a69cf75` on July 18, 2024. This is shared ancestry with branches such as `Ret_freq_slice` and `Use_rough_table`, not a new algorithm introduced by the two branches under discussion.

The March–April 2025 work builds on that algorithm:

- `96bdc796` adds a third, lower threshold (default 3%, below the existing 50% and 10% levels), a configurable smoothing width, averaged baseline regions, first-point half weighting for the FID transform, and the first sliding-exponential experiment. Both historical branch tips contain this commit; `fix_proc_fir` also contains it, but `master` does not in the inspected history.
- `8dc46ae9` adds receiver-response compensation to the no-exp detector; `ec92a0e1` brings the same operation into the exponential branch. Both historical tips therefore have it.
- Weighted zeroth-order phase estimation appears in `fb983857` on the no-exp branch and `b9218a55` on the exponential branch. Both default to amplitude weighting, reducing the influence of weak points in the covariance phase estimate.
- The exponential branch later distinguishes
  `inh_guess` (the width used for echo localization)
  from `hom_guess` (spectral smoothing), renames
  `find_peakrange`/`peakrange` to
  `det_inh_bounds`/`inh_bounds`, and adds
  `echo_like=False`.
  These are called “guesses” because they are supplied
  working estimates (defaults 250 and 30 Hz), not
  fitted linewidths. The [April 3–4
  notes](/home/jmfranck/notebook/inprocess/shared/coding_fixes.tex:126)
  explain the distinction: the echo-localization
  template should cover the inhomogeneous bandwidth,
  whereas smoothing uses a homogeneous-width scale. Too
  small an `inh_guess` makes the time-domain template
  too broad and can move the maximum toward zero.
  Commit `c4611da5` also attempts to simplify the
  threshold chain and subtract the smoothing width from
  the detected full width.

These are intended improvements, not evidence that the April exponential snapshot is fully working.

## What is the digital filter?

**Yes: this is the sinc receiver response discussed in the Guinness paper.** Its receiver characterization identifies a sinc-shaped amplitude response consistent with boxcar averaging during receiver oversampling. See [Guinness, Beaton, and Franck, §IV.2.C–D and §S6.1](https://arxiv.org/html/2403.03943v2). The supplemental preprocessing code contains the same `dig_filter` expression as this repository.


The receiver FPGA applies this digital filter in real
time during acquisition.
Subsequently, `proc_spincore_generalproc_v1` in
`load_data.py` stores its response as `dig_filter =
np.sinc(f / SW)` and divides the spectrum by it to undo
the amplitude attenuation.
Here NumPy's normalized sinc is `sin(pi*x)/(pi*x)` and
`SW` is in Hz.
For bounds detection, the code multiplies a copy by
that response again: this restores the acquired
spectral weighting and avoids the noise rise caused by
dividing by the sinc toward the spectral edges.
The [March 31
notes](/home/jmfranck/notebook/inprocess/shared/coding_fixes.tex:60)
explicitly call for this multiplication before peak
finding.

## What role does the sliding exponential play?

It estimates a **coarse echo center before frequency-window selection**. In `fixing_herm`, `det_inh_bounds` correlates the magnitude time envelope with `exp(-pi * inh_guess * abs(t))`, shifts a working copy to the estimated center, and takes its nonnegative-time side to build the spectrum used for bounds. The Hermitian test still determines the final echo timing in `fid_from_echo`.

The April 2025 implementation is inline in `det_inh_bounds`; there is no separate `find_exponential_echo_center` function yet. It already divides the correlation by an overlap denominator constructed from the squared exponential and a step function, restricts the denominator to values above 1% of its maximum, and rejects estimated centers at or below 0.5 ms. Those experimental choices should be distinguished from the later 2026 validation work.

`fixing_herm_noexp` removes the locator in `6dcbf7a4` and uses the existing time axis to slice at `t >= 0`. It does **not** reset the acquisition start to zero: preprocessing may already have subtracted the experimental `tau`. Its bounds therefore rely on that existing time-origin estimate, with precise Hermitian centering following afterward. The commit message, “examples work,” supports interpreting this branch as a working fallback at the time, although no historical examples were rerun for this review.

## Was `fit_envelope` moved earlier, and does it affect processing?

**An early call was added, but its fitted linewidth is not used by that call's processing workflow.** Commit `c7306787` inserts `fit_envelope` into `rough_table_of_integrals` immediately after bounds selection and before pathway selection, phase correction, Hermitian centering, and integration. `fixing_herm` retains it; `fixing_herm_noexp` removes it in `6dcbf7a4`.

The [notes state the intended
use](/home/jmfranck/notebook/inprocess/shared/coding_fixes.tex:97):
fit the homogeneous decay early so that its linewidth
determines an additive extension of the inhomogeneous
bounds, replacing an arbitrary slice multiplier.
The fitted noise level would also set the
bound-detection threshold.
The early fit is marked as running on March 18;
connecting its linewidth and noise estimates to these
operations remains an [unfulfilled
plan](/home/jmfranck/notebook/inprocess/shared/coding_fixes.tex:173).
At `335717fd`, the call discards the returned
linewidth, so it supplies diagnostics only; the
intended processing use is clear but unfinished.

## State of the historical work

The [March 17
diagnosis](/home/jmfranck/notebook/inprocess/shared/coding_fixes.tex:5)
was that an excessively narrow autoslice made the
time-domain dwell large, pushing the Hermitian test's
aliasing exclusion (`min_echo`) to 28 ms.
The intended solution therefore goes beyond echo
localization: detect the full inhomogeneous peak, then
extend its bounds using the homogeneous linewidth so
that the complex signal needed for phasing and the
tails needed for integration are included.
The `det_inh_bounds`/`inh_bounds` renames express this
useful distinction and should be retained.

The [expansion
plan](/home/jmfranck/notebook/inprocess/shared/coding_fixes.tex:74)
estimates a noise-based threshold fraction `f` and adds
a homogeneous-width margin to the detected bounds:
`lambda_h * (10 - sqrt(1-f)/(2*sqrt(f)))`.
This extends the threshold crossing toward the notes'
target of ±10 homogeneous linewidths.
It was a proposed prescription, with the conversion
from the envelope fit to `lambda_h` still to be
connected, rather than a completed replacement for the
slice multipliers.

The April exponential snapshot also has concrete unfinished connections in the reviewed paths:

- `det_inh_bounds` computes `narrow_ranges` but calls `filter_ranges(wide_ranges, peakrange)` before assigning `peakrange`, which would raise an `UnboundLocalError` if reached.
- `rough_table_of_integrals` passes `frq_half=...` to `fid_from_echo`, whose parameter has been renamed `half_range`.
- Its automatic bounds call does not forward its `echo_like` flag, so ordinary-FID integration still requests the default echo locator despite the detector's new bypass option.

These findings come from reading the pinned source and
history, not executing the old branches.
They are unfinished implementation details around the
documented plan: retain the bounds terminology, use the
envelope-derived homogeneous width and noise level to
control slicing, and improve preliminary echo
localization.
The notes already propose a folded-normal template for
the last of these.


## Forward-looking: folded-normal echo localization and the denominator

The [notes explicitly propose a folded-normal-type
echo](/home/jmfranck/notebook/inprocess/shared/coding_fixes.tex:201)
to remove the spurious maximum at zero, but have no
completion marker for that experiment.
They record replacing the denominator's exponential
with its square on April 3, 2025; **the April code uses
`ratio = thiscorrel / energy_denom`, without a square
root**.
The square root appears later in `090589d6` (Atahan
Garip, August 28, 2026), whose comment identifies it as
normalization by the template's L2 norm to avoid bias
toward the acquisition boundary.
This later change is relevant here only to explain the
formula in the question.

To make the shift convention explicit, write the
correlation at candidate center `tau` as an integral,
with `m(t) = |s(t)|`, `e_tau(t) =
exp(-pi*lambda*|t-tau|)`, and `h(t)` the acquired-data
mask (a Heaviside function in the historical
approximation):

$$
C(\tau)=\int h(t)e_\tau(t)m(t)\,dt,
\qquad E(\tau)=\int h(t)e_\tau(t)^2\,dt.
$$

Your overlap interpretation is correct: `E(tau)` is the
inner product of the candidate template with that same
template truncated by `h`.
Equivalently it is `(e^2 ⋆ h)(tau)` with the convention
`(a ⋆ b)(tau) = integral a(t-tau)b(t) dt`.
It is not generally the whole correlation function `e ⋆
(e*h)`, which shifts only one of the two exponentials;
the same candidate shift must be used in both factors
of the self-overlap.

Both denominator choices have a mathematical
interpretation.
For the trial model `m(t) ≈ A*e_tau(t)`, least squares
on the fixed acquired interval gives
$$
\widehat A(\tau)=\frac{C(\tau)}{E(\tau)},
\qquad
\min_A\int h(t)[m(t)-Ae_\tau(t)]^2dt
=\int h(t)m(t)^2dt-\frac{C(\tau)^2}{E(\tau)}.
$$
Thus `C/E` estimates the amplitude at each trial
center, whereas maximizing `|C|/sqrt(E)` selects the
center giving the smallest residual after fitting that
amplitude.
Maximizing the fitted amplitude alone need not select
the best-fitting center. This derivation supplies a
reason for the square root independent of noise
folding; it does not establish that the exponential is
the right model for these echoes. In particular,
`sqrt(E)` contains no noise parameter and does not
model the magnitude noise floor.

The proposed folded-normal template addresses that
model mismatch directly.
Using the [envelope formula in the
notes](/home/jmfranck/notebook/inprocess/new_odnp.tex:28),
set `y_tau(t) = A*e_tau(t)` and
$$
e'_\tau(t)=\sigma\sqrt{\frac{2}{\pi}}
\exp\!\left[-\frac{y_\tau(t)^2}{2\sigma^2}\right]
+y_\tau(t)\operatorname{erf}\!\left[\frac{y_\tau(t)}{\sqrt{2}\sigma}\right].
$$
This approaches the noise floor `sigma*sqrt(2/pi)` in
the tails, so it could improve localization when a pure
exponential gives the wrong overlap near the
acquisition start.
Improvement remains to be demonstrated.
A direct next experiment is to fit this expected
envelope over the fixed, finite acquisition interval
while varying the center, amplitude, and width, with
noise estimated from the data.
A simple substitution into the correlation ratio needs
care: the template now has a nonzero floor, and its
dependence on `A` is nonlinear, so the
amplitude-elimination derivation above does not carry
over unchanged.
A finite mask is necessary when including that floor in
overlap integrals.

One modeling distinction matters for that experiment:
the folded-normal mean applies to the absolute value of
a real Gaussian-noisy signal, as in the notebook
demonstration.
The locator takes a complex magnitude; with independent
equal-variance Gaussian noise in both quadratures, its
exact distribution is
[Rice](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.rice.html).
The folded-normal template can still be evaluated as
the proposed approximation, but its adequacy should be
checked against that complex-noise case.
Changing the template and choosing an overlap
normalization address different parts of the problem.
