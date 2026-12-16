r"""Noise and pauses in the cumulant RMS
=====================================

Noise adds to the RMS difference between every pair of adjacent spectra, so
a cumulant that simply sums these differences keeps growing whenever spectra
are acquired, even while the spectrum itself does not change.
Here, the transition of :ref:`sphx_glr_auto_examples_cumulant_sampling.py`
is sampled with 100 spectra, with noise whose standard deviation is one tenth
of the peak signal, and the transition is paused at its midpoint for 0 to 500
additional spectra.

With the noise correction (the default), the terminal cumulant stays close
to the noise-free value for every pause and within 3.5% of the
value with no pause.
Setting ``subtract_noise=False`` (intended only for this demonstration)
shows that, without the subtraction, the cumulant depends on how long the
transition paused.
"""

import matplotlib.pyplot as plt
import numpy as np
from pyspecdata import nddata, plot

from pyspecProcScripts import cumulant_rms

pause_lengths = (0, 20, 100, 500)
count = 100
snr = 10  # peak signal / noise standard deviation
linewidth = 1.0
travel = 3.1 * linewidth
np.random.seed(0)
# synthetic field axis, from which every spectrum is generated
field = nddata(np.linspace(-12.0, 12.0, 4001), "$B_0$")
field["$B_0$"] = np.linspace(-12.0, 12.0, 4001)


def gaussian_derivative(center):
    """Return a Gaussian derivative with standard deviation ``linewidth``."""
    offset = (field - center) / linewidth
    return -offset * np.exp(-0.5 * offset**2) / linewidth


def paused_transition(pause, noisy=True):
    """Spectra along the three-line transition, paused for ``pause`` spectra
    at its midpoint."""
    motion = np.linspace(0.0, 1.0, count)
    motion = nddata(
        np.concatenate(
            [
                motion[: count // 2],
                np.full(pause, motion[count // 2]),
                motion[count // 2 :],
            ]
        ),
        "spectrum",
    )
    motion["spectrum"] = np.arange(count + pause)
    spectra = (
        gaussian_derivative(-6.0 * linewidth + travel * motion)
        + gaussian_derivative(0.0)
        + gaussian_derivative(6.0 * linewidth - travel * motion)
    )
    if noisy:
        spectra.add_noise(lambda x: abs(x).max() / snr)
    return spectra


# no noise to subtract from the reference
noise_free = cumulant_rms(
    paused_transition(0, noisy=False), "spectrum", subtract_noise=False
)["spectrum", -1].item()
noisy = {pause: paused_transition(pause) for pause in pause_lengths}
corrected = {p: cumulant_rms(d, "spectrum") for p, d in noisy.items()}
uncorrected = {
    p: cumulant_rms(d, "spectrum", subtract_noise=False)
    for p, d in noisy.items()
}

figure, axes = plt.subplots(1, 3, figsize=(13, 4), constrained_layout=True)
plot(noisy[0]["spectrum", 0], ax=axes[0])
axes[0].set(
    xlabel=r"field / Gaussian linewidth $\sigma$",
    ylabel="derivative signal (a.u.)",
    title="First spectrum (SNR 10)",
)
# The uncorrected curves overlap (each just runs longer), so draw them
# narrower for longer pauses to keep all of them visible.
for j, (pause, width) in enumerate(zip(pause_lengths, (4.5, 3, 1.8, 0.9))):
    plot(corrected[pause], color=f"C{j}", alpha=0.5, label=f"{pause}", ax=axes[1])
    plot(
        uncorrected[pause], color=f"C{j}", ls="--", lw=width, alpha=0.5, ax=axes[1]
    )
axes[1].axhline(noise_free, color="k", lw=0.8, ls="--", alpha=0.5)
# pyspecdata's plot fixes the limits of each curve; rescale for all of them
axes[1].relim()
axes[1].autoscale()
axes[1].set(
    xlabel="spectrum index",
    ylabel="cumulant RMS",
    yscale="log",
    title="Corrected (solid) and uncorrected (dashed)",
)
axes[1].legend(title="pause (spectra)")
x = np.arange(len(pause_lengths))
axes[2].bar(
    x - 0.2,
    [corrected[p]["spectrum", -1].item() for p in pause_lengths],
    0.4,
    label="noise subtracted",
)
axes[2].bar(
    x + 0.2,
    [uncorrected[p]["spectrum", -1].item() for p in pause_lengths],
    0.4,
    label="subtract_noise=False",
)
axes[2].axhline(
    noise_free, color="k", lw=0.8, ls="--", alpha=0.5, label="noise-free"
)
axes[2].set(
    xticks=x,
    xticklabels=[str(p) for p in pause_lengths],
    xlabel="pause (spectra)",
    ylabel="terminal cumulant RMS",
    yscale="log",
)
axes[2].legend()

plt.show()
