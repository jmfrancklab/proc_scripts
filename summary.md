# Notes on `fixing_herm` and `fixing_herm_noexp`

## Branch-history caveat

I looked at the current remote tips, since my local branches are stale:

- `origin/fixing_herm`: `090589d6` (2026-08-28); local tip `335717fd` (2025-04-18)
- `origin/fixing_herm_noexp`: `8e6b797d` (2026-08-28); local tip `d0dc8267` (2025-04-01)

The two branches share the initial work through `79fe6061` and then split. `fixing_herm` subsequently merged current `master`, whereas `fixing_herm_noexp` did not, so a whole-tree diff makes them look much more different than they really are.

## My current reading of the work

### 1. How central is choosing a frequency window?

It is central—arguably the main subject of these branches. Most of the substantial changes are not to the Hermitian cost function itself, but to the automatic determination of the frequency range containing the signal (`find_peakrange`, later renamed `det_inh_bounds`). The work tries to make this range reliable despite a displaced echo, shaped noise from a digital filter, low SNR, isolated spikes, or a peak broken into several nearby threshold crossings.

The detected center and half-width are used in several ways:

- `fid_from_echo` first takes a relatively wide frequency slice before transforming to the time domain and running the Hermitian test. It also uses a narrower range to establish the signal sign/zeroth-order phase. This keeps out-of-band noise and other features from corrupting the echo-centering and phasing calculation.
- `rough_table_of_integrals` uses the narrow range to determine the overall phase/sign and as the final frequency interval that is actually integrated. An expanded version is used for pathway selection and rough alignment.
- When `rough_table_of_integrals` is processing echo-like data, it passes the already determined bounds into `fid_from_echo`, so the same window serves both the Hermitian-processing and integration stages.

Thus the window is not merely a private detail of Hermitian phasing. It is also the definition of which spectral points count as signal in the integration workflow, including the non-echo path. The code documents where the range is passed and reused, but the reason it is so important is mostly implicit and scattered among comments: it excludes noise/background from phase estimation and alignment and prevents the final integral from depending on an arbitrary hand-picked slice. I do not see one pre-existing note that explains this complete rationale in one place.

### 2. What is specifically being improved?

Both branches build an FID-side magnitude spectrum, smooth and baseline it, and use nested thresholds to find the signal-bearing range. The nested thresholds are intended to ignore isolated spikes while still joining nearby fragments of one broad peak. Before doing this, a stored digital filter is undone on a copy so its shaped noise does not bias the result. There are also better diagnostics and amplitude-weighted zeroth-order phasing, so many low-amplitude points do not overwhelm the strong signal in the covariance phase estimate.

The branches differ mainly in how they decide where the FID side begins.

`fixing_herm_noexp` is the simpler/control version. Commit `6dcbf7a4` removes the experimental exponential echo locator. `find_peakrange` simply treats the acquisition origin as time zero, retains the nonnegative-time side, and transforms that to obtain the spectrum used for bounds. The existing `hermitian_function_test` later supplies the precise echo time inside `fid_from_echo`. This preserves the older API (`find_peakrange`, `frq_half`, and the `peakrange` property) and appears to have provided a working fallback while the exponential method was uncertain.

`fixing_herm` is the more ambitious version. It renames the operation to `det_inh_bounds`, stores `inh_bounds`, distinguishes the guessed inhomogeneous width from the smoothing width, and adds `echo_like=False` for ordinary FIDs. The old `find_peakrange` entry point deliberately raises an obsolescence error. Recent commits add much more defensive handling and synthetic tests for noise, spikes, fragmented or multiple peaks, digital filtering, physical units, plotting, and ordinary FIDs.

### 3. What role does the sliding exponential decay play?

The template is actually a symmetric decaying exponential, approximately `exp(-pi * width * abs(t))`. Early commits experimented first with explicitly sliding this template and then with doing the same operation as a Fourier-domain correlation. In the current `fixing_herm` tip this has become the separate `find_exponential_echo_center` function.

Its job is to obtain a **coarse echo center before choosing the frequency window**. `det_inh_bounds` shifts a working copy to this estimated center, retains the decaying side as an FID, and uses that FID to estimate the inhomogeneous spectral bounds. This avoids constructing the bound-detection spectrum from the wrong part of a displaced echo.

It does not replace the Hermitian test. The Hermitian symmetry cost still supplies the final timing correction used by `fid_from_echo`; the exponential result is mainly an upstream aid to making the frequency window. It is therefore indirectly important to both phasing and integration whenever automatic bounds are used. It is not mathematically essential—the no-exp branch exists precisely as a working alternative—but it is operationally required by the default `echo_like=True` path in `fixing_herm` and can reject processing when it cannot find a credible interior center. `echo_like=False` bypasses it.

The August 2026 version normalizes the correlation by available template-overlap energy and rejects boundary maxima, insufficient overlap, non-finite data, and acquisitions too short to leave a usable decay. This is meant to prevent the template from reporting a false center near an acquisition boundary. One slightly unfinished-looking detail is that when explicit frequency bounds are supplied directly to `fid_from_echo`, it computes and stores an exponential `echo_center` but does not otherwise use that value in the subsequent Hermitian calculation.

### 4. Was `fit_envelope` moved earlier in processing?

Yes. Historically, `fit_envelope` was used after `fid_from_echo` had centered/phased the echo, and its fitted linewidth was then used for matched filtering or Lorentzian-to-Gaussian apodization/alignment. At the branch point, the function still existed and was exported, but the then-current `rough_table_of_integrals` did not call it.

Commit `c7306787` adds a call near the beginning of `rough_table_of_integrals`: immediately after determining the frequency range, but before pathway selection, zeroth-order phasing, Hermitian centering, and integration. This confirms my recollection that the fit was being tried at an earlier processing stage.

However, in this branch version the returned linewidth is ignored. The call fits and plots the envelope but does not feed the result into the exponential locator, frequency-window detector, phasing, alignment, apodization, or final integral. It is therefore effectively an early diagnostic (with the possibility of raising a fit error), not yet an active processing correction. `fixing_herm` retains this early call; `fixing_herm_noexp` removes it in `6dcbf7a4` along with the first exponential experiment. The fitted envelope and the sliding exponential correlation are consequently separate ideas in the code as it stands.

## Overall interpretation

These do not look like two independent features intended to survive separately. `fixing_herm_noexp` appears to be the stable fallback/control, while `fixing_herm` develops a preliminary exponential echo locator so that the shared frequency-window logic works for displaced and difficult echoes. Much of the generally useful no-exp hardening—weighted phase estimation, digital-filter compensation, robust thresholds, and unit-safe scalar handling—has since appeared independently in `fixing_herm`.

The remaining real design decision is whether exponential pre-localization should be a required part of automatic bound detection for echo-like data, optional/fallback behavior, or omitted. The current `fixing_herm` tip has the newer tests and is synchronized with `master`, so it is the more natural structural destination if this is resumed. Integration should be selective rather than a blind merge of `fixing_herm_noexp`, since that branch preserves the old API and an old snapshot of the rest of the repository.
