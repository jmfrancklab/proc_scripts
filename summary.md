# Notes on `fixing_herm` and `fixing_herm_noexp`

## Historical scope

This comparison concerns the branches **before Atahan Garip began working on them**:

- `fixing_herm`: `335717fd` (John Franck, April 18, 2025).
- `fixing_herm_noexp`: `d0dc8267` (John Franck, April 1, 2025).

These are the local branch tips. The later remote commits, including the 2026 merge of `master`, defensive checks, synthetic tests, and scalar compatibility fixes, are outside this comparison. The last shared ancestor is `79fe6061`, reached through merges from `fixing_herm` into `fixing_herm_noexp`; the history includes exchanges between the branches rather than a single clean split.

## Why choosing a frequency window matters

Automatic signal-window selection is a central subject of this work. It supplies both the frequency region used to estimate phase/echo timing and the region ultimately integrated:

- `fid_from_echo` takes an expanded frequency slice before transforming to time and running the Hermitian test. A narrower slice establishes the signal sign/zeroth-order phase.
<!-- TODO ☐:  here, you have to distinguish between zeroth-order phase and hermitian test for first-order phase -->
- `rough_table_of_integrals` uses the narrow window for phase estimation and the final integral, and an expanded window for pathway selection and rough alignment.
<!-- TODO ☐:  the following doesn't make sense -- "the integration routine is intended..." I think what you're saying is that the end user is supposed to run the integration routine and/or the rough table of integrals, and that that routine is responsible for (1) determining the frequency bounds (2) slicing and passing the slice to hermitian test (3) zeroth order phasing, etc.  Actually -- in either case, use this last bullet to clarify this -- where is the end-user expected to go for the routine that orchestrates all of these? (use process ep, or process ir, etc, as examples of a "final" processing script example vs. the hermitian test examples and such, which are lower level examples)  -->
- For echoes, the integration routine is intended to pass its bounds into `fid_from_echo`, keeping the two stages consistent. The exponential branch has an unfinished keyword rename in this connection, described below.

The window excludes out-of-band noise from phase and alignment estimates and defines which frequencies contribute to the integral, including for ordinary FIDs. That role predates these branches; their purpose is to improve its reliability, especially when the initial time origin gives a poor estimate of the echo center.

## What was inherited, and what changed?

**Nested thresholding was already in the base code.** Commit `0f7ab496` (June 30, 2023) introduced the selection of low-threshold intervals containing a half-height interval. The pre-branch code also already joined nearby fragments when their gaps were smaller than the widest selected fragment, rejecting more widely separated peaks; that logic appears in `6a02465f` (June 27, 2024). Both commits entered `master` through [PR #76, `jf_review_actual`](https://github.com/jmfrancklab/proc_scripts/pull/76), merged as `5a69cf75` on July 18, 2024. This is shared ancestry with branches such as `Ret_freq_slice` and `Use_rough_table`, not a new algorithm introduced by the two branches under discussion.

The March–April 2025 work builds on that algorithm:

- `96bdc796` adds a third, lower threshold (default 3%, below the existing 50% and 10% levels), a configurable smoothing width, averaged baseline regions, first-point half weighting for the FID transform, and the first sliding-exponential experiment. Both historical branch tips contain this commit; `fix_proc_fir` also contains it, but `master` does not in the inspected history.
- `8dc46ae9` adds receiver-response compensation to the no-exp detector; `ec92a0e1` brings the same operation into the exponential branch. Both historical tips therefore have it.
- Weighted zeroth-order phase estimation appears in `fb983857` on the no-exp branch and `b9218a55` on the exponential branch. Both default to amplitude weighting, reducing the influence of weak points in the covariance phase estimate.
<!-- TODO ☐:  why are the following called "guess"?? (refer read-only to the notes in ~/notebook/inprocess if you need to to figure out the answers -- in those notes standard latex followed by empty lines are unfulfilled plans, while ones followed by \o are filled out.  You can use the notes not only here, but to help explain other things  -->
- The exponential branch later distinguishes `inh_guess` (the width used for echo localization) from `hom_guess` (spectral smoothing), renames `find_peakrange`/`peakrange` to `det_inh_bounds`/`inh_bounds`, and adds `echo_like=False`. Commit `c4611da5` also attempts to simplify the threshold chain and subtract the smoothing width from the detected full width.

These are intended improvements, not evidence that the April exponential snapshot is fully working.

## What is the digital filter?

**Yes: this is the sinc receiver response discussed in the Guinness paper.** Its receiver characterization identifies a sinc-shaped amplitude response consistent with boxcar averaging during receiver oversampling. See [Guinness, Beaton, and Franck, §IV.2.C–D and §S6.1](https://arxiv.org/html/2403.03943v2). The supplemental preprocessing code contains the same `dig_filter` expression as this repository.


<!-- TODO ☐:  what you say below is just incorrect.  The digital filter is applied in realtime on an FPGA -- it is NOT imposed by software!!!, and while "undoing" may not be the most optimal choice of wording "undoing the digital filter" is certainly closer to  reality than your obtuse jibber jabber here -->

Specifically, `proc_spincore_generalproc_v1` in `load_data.py` stores `dig_filter = np.sinc(f / SW)` and divides the spectrum by it to correct the receiver's amplitude response. Here NumPy's normalized sinc is `sin(pi*x)/(pi*x)` and `SW` is in Hz. The bound detector **multiplies a copy by the stored response**, undoing that earlier division so that its noise baseline is flatter. Calling this “undoing the digital filter” was imprecise: it undoes the software receiver-response correction for window detection. The corrected processing data remain intact. This operation does not guarantee removal of every source of colored noise.

## What role does the sliding exponential play?

It estimates a **coarse echo center before frequency-window selection**. In `fixing_herm`, `det_inh_bounds` correlates the magnitude time envelope with `exp(-pi * inh_guess * abs(t))`, shifts a working copy to the estimated center, and takes its nonnegative-time side to build the spectrum used for bounds. The Hermitian test still determines the final echo timing in `fid_from_echo`.

The April 2025 implementation is inline in `det_inh_bounds`; there is no separate `find_exponential_echo_center` function yet. It already divides the correlation by an overlap denominator constructed from the squared exponential and a step function, restricts the denominator to values above 1% of its maximum, and rejects estimated centers at or below 0.5 ms. Those experimental choices should be distinguished from the later 2026 validation work.

`fixing_herm_noexp` removes the locator in `6dcbf7a4` and uses the existing time axis to slice at `t >= 0`. It does **not** reset the acquisition start to zero: preprocessing may already have subtracted the experimental `tau`. Its bounds therefore rely on that existing time-origin estimate, with precise Hermitian centering following afterward. The commit message, “examples work,” supports interpreting this branch as a working fallback at the time, although no historical examples were rerun for this review.

## Was `fit_envelope` moved earlier, and does it affect processing?

**An early call was added, but its fitted linewidth is not used by that call's processing workflow.** Commit `c7306787` inserts `fit_envelope` into `rough_table_of_integrals` immediately after bounds selection and before pathway selection, phase correction, Hermitian centering, and integration. `fixing_herm` retains it; `fixing_herm_noexp` removes it in `6dcbf7a4`.

<!-- TODO ☐:  the following two paragraphs are too verbose -- see the earlier comment about the notes, and use them to figure out the intention here -->
The distinction is between running a fit and applying its result. The routine transforms `s` to time, calls `fit_envelope(s, fl=fl)` without assigning its return value, and transforms back. `fit_envelope` fits a separate magnitude envelope and returns `lambda_L`; it does not apply an apodization or timing correction to `s`. Even its plotted `L2G(...)` curve is only plotted. Thus the fit executes and supplies diagnostics, but the estimated linewidth does not determine the window, exponential template, alignment, or integral. It can still interrupt processing if the fit fails.

This does **not** mean envelope fitting was never used for processing. Earlier nutation code, for example `b3e6d737`, calls it after `fid_from_echo` and uses the returned `lambda_L` for exponential weighting and correlation alignment. In the tracked Python files at `335717fd`, however, the early integration call is the only call site besides the function definition. The accurate description is an experiment with fitting earlier, without yet connecting that early fit to downstream parameters. The sliding exponential uses the supplied `inh_guess`, not the fitted linewidth.

## State of the historical work

<!-- TODO ☐:  it's not clear to me what this last section is adding.  Certainly, the function renames are certainly good, and something we want, but I think you need to spend some time reading the notes to figure out the intention here.  -->

The branches explore the same processing problem, with the no-exp version retaining the simpler time-origin assumption and the exponential version attempting preliminary echo localization and a clearer bounds API. The shared thresholding foundation and receiver-response compensation should be separated from that experimental locator when evaluating the work.

The April exponential snapshot also has concrete unfinished connections in the reviewed paths:

- `det_inh_bounds` computes `narrow_ranges` but calls `filter_ranges(wide_ranges, peakrange)` before assigning `peakrange`, which would raise an `UnboundLocalError` if reached.
- `rough_table_of_integrals` passes `frq_half=...` to `fid_from_echo`, whose parameter has been renamed `half_range`.
- Its automatic bounds call does not forward its `echo_like` flag, so ordinary-FID integration still requests the default echo locator despite the detector's new bypass option.

These findings come from reading the pinned source and history, not executing the old branches. They prevent treating `fixing_herm` as an already validated replacement. The remaining scientific question is whether coarse exponential localization improves automatic window selection enough to retain; connecting the early envelope fit to processing is a separate, unfinished decision.


<!-- TODO ☐:  
(address in new / forward looking section)
returning to the formula for the echo centering,
which I understand currently looks like:
$$R(\tau)=\frac{\left|e_\tau \star |s|\right|}{\sqrt{e_\tau^2 \star h}},
\qquad
e_\tau(t)=e^{-\pi\lambda|t-\tau|}$$
I would specifically propose that using the folded normal (e'_tau) in place of the current e_tau should work better.
I need to know where the sqrt in the denominator (which appears to be in the code, and may or may not be mentioned in the notes) comes from. As I understand it, in the e_tau^2 \star h, this is equivalent to what we would expect from (e_tau) \star (e_tau * h) (due to the unique properties of the heaviside function, h). Therefore, the term (e_tau \star s)/(e_tau^2 \star h) would actually be justified, while the sqrt is probably a hack that's really just approximating the folded normal. Please review the notes to comment on this.
-->
