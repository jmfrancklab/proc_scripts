r"""Noise and pauses in the cumulant RMS
=====================================

Noise adds to the RMS difference between every pair of adjacent spectra, so
a cumulant that simply sums these differences keeps growing whenever spectra
are acquired, even while the spectrum itself does not change.
Here, the transition of :ref:`sphx_glr_auto_examples_cumulant_sampling.py`
is sampled with 100 spectra, with noise whose standard deviation is one tenth
of the peak signal, and the transition is paused at its midpoint for 0 to 500
additional spectra.

With the noise subtracted (the default), the cumulant is the same for every
pause and close to the noise-free value.
Setting ``subtract_noise=False`` (intended only for this demonstration)
shows that, without the subtraction, the cumulant depends on how long the
transition paused.
"""

import matplotlib.pyplot as plt
import numpy as np
from pyspecdata import nddata

from pyspecProcScripts import cumulant_rms

pause_lengths = (0, 20, 100, 500)
count = 100
snr = 10  # peak signal / noise standard deviation
linewidth = 1.0
travel = 3.1 * linewidth
field = np.linspace(-12.0, 12.0, 4001)
rng = np.random.default_rng(0)


def gaussian_derivative(field_axis, center):
    """Return a Gaussian derivative with standard deviation ``linewidth``."""
    offset = (field_axis - center) / linewidth
    return -offset * np.exp(-0.5 * offset**2) / linewidth


def paused_transition(pause, noisy=True):
    """Spectra along the three-line transition, paused for ``pause`` spectra
    at its midpoint."""
    motion = np.linspace(0.0, 1.0, count)
    motion = np.concatenate(
        [
            motion[: count // 2],
            np.full(pause, motion[count // 2]),
            motion[count // 2 :],
        ]
    )
    spectra = np.array(
        [
            gaussian_derivative(field, -6.0 * linewidth + travel * value)
            + gaussian_derivative(field, 0.0)
            + gaussian_derivative(field, 6.0 * linewidth - travel * value)
            for value in motion
        ]
    )
    if noisy:
        peak = abs(spectra[0]).max()
        spectra = spectra + peak / snr * rng.standard_normal(spectra.shape)
    data = nddata(spectra, ["spectrum", "$B_0$"])
    data.setaxis("spectrum", np.arange(len(motion))).setaxis("$B_0$", field)
    return data


# no noise to subtract from the reference
noise_free = cumulant_rms(
    paused_transition(0, noisy=False), "spectrum", subtract_noise=False
)
noisy = {pause: paused_transition(pause) for pause in pause_lengths}
corrected = {p: cumulant_rms(d, "spectrum") for p, d in noisy.items()}
uncorrected = {
    p: cumulant_rms(d, "spectrum", subtract_noise=False)
    for p, d in noisy.items()
}

figure, axes = plt.subplots(1, 3, figsize=(13, 4), constrained_layout=True)
axes[0].plot(field / linewidth, noisy[0]["spectrum", 0].data.real)
axes[0].set(
    xlabel=r"field / Gaussian linewidth $\sigma$",
    ylabel="derivative signal (a.u.)",
    title="First spectrum (SNR 10)",
)
# The uncorrected curves overlap (each just runs longer), so draw them
# narrower for longer pauses to keep all of them visible.
for pause, width in zip(pause_lengths, (4.5, 3, 1.8, 0.9)):
    line = axes[1].plot(
        corrected[pause]["spectrum"],
        corrected[pause].data,
        alpha=0.5,
        label=f"{pause}",
    )[0]
    axes[1].plot(
        uncorrected[pause]["spectrum"],
        uncorrected[pause].data,
        "--",
        color=line.get_color(),
        lw=width,
        alpha=0.5,
    )
axes[1].axhline(noise_free.data[-1], color="k", lw=0.8, ls="--", alpha=0.5)
axes[1].set(
    xlabel="spectrum index",
    ylabel="cumulant RMS",
    yscale="log",
    title="Corrected (solid) and uncorrected (dashed)",
)
axes[1].legend(title="pause (spectra)")
labels = [str(p) for p in pause_lengths]
x = np.arange(len(pause_lengths))
axes[2].bar(
    x - 0.2, [corrected[p].data[-1] for p in pause_lengths], 0.4,
    label="noise subtracted",
)
axes[2].bar(
    x + 0.2, [uncorrected[p].data[-1] for p in pause_lengths], 0.4,
    label="subtract_noise=False",
)
axes[2].axhline(noise_free.data[-1], color="k", lw=0.8, ls="--", alpha=0.5, label="noise-free")
axes[2].set(
    xticks=x,
    xticklabels=labels,
    xlabel="pause (spectra)",
    ylabel="terminal cumulant RMS",
    yscale="log",
)
axes[2].legend()

plt.show()
