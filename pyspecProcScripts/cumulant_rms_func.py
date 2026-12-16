import numpy as np

from .svd_denoise_func import svd_denoise


def cumulant_rms(
    d,
    indirect_dim,
    direct_dim="$B_0$",
    noise_fraction=0.05,
    subtract_noise=True,
    quadrature_threshold=64,
):
    r"""Return the normalized cumulative RMS change along an indirect axis.

    This diagnostic follows how much the ESR spectrum changes from one
    indirect point to the next.  Smooth alignment should reduce sharp
    horizontal-jitter artifacts, making this cumulant smoother along the
    indirect dimension.

    Each spectrum is normalized to unit RMS amplitude *before* differencing,

    .. math::

      \hat{s}_j(B_0) = \frac{s_j(B_0)}{\sqrt{\int |s_j(B_0)|^2\,dB_0}},

    so that a lineshape comparison is not
    dominated by the narrowest spectra in the
    series.
    (Because ESR spectra are acquired as
    derivatives, a narrow line has much larger
    peak amplitude than a broad line of
    comparable absorption intensity.)
    Without this normalization, the cumulant
    would be biased against detecting real
    shape change in broad, low-intensity
    spectra.

    The RMS difference between adjacent normalized spectra is

    .. math::

      \Delta_i = \sqrt{\int |\hat{s}_{i+1}(B_0)-\hat{s}_i(B_0)|^2\,dB_0},

    which is already dimensionless (each :math:`\hat{s}_j` has unit RMS
    amplitude), giving the cumulant simply as

    .. math::

      C_i = \sum_{k=1}^{i}\Delta_k.

    For a continuously varying spectrum, the corresponding quantity is the
    path length traced by the normalized spectrum.  This discrete sum
    converges toward that sampling-independent path length as the indirect
    axis is sampled more densely.  Very coarse sampling replaces curved
    portions of the path by chords and can therefore underestimate its
    length.  In particular, the intentionally coarse five-spectrum case in
    :ref:`sphx_glr_auto_examples_cumulant_sampling.py` is about 5--6 percent
    below the densely sampled result.  This is sampling discretization, not a
    dependence of the physical units on the number of spectra: the cumulant
    remains dimensionless.

    Along ``direct_dim``, the cumulant is also invariant to the number of
    field-axis points.
    See
    :ref:`sphx_glr_auto_examples_cumulant_field_sampling.py`.

    Noise adds to every step, so that, left in, it makes the cumulant grow
    whenever spectra are acquired, even while the spectrum does not change.
    First, :func:`svd_denoise` gives denoised spectra :math:`c_k`, which
    retain only the noise along the kept components, with energy
    :math:`E_{noise}` per spectrum.
    Then, steps with squared RMSD above ``quadrature_threshold`` times
    the estimated noise term :math:`2N_k^2E_{noise}`, with :math:`N_k`
    the normalization of :math:`c_k`, use

    .. math::

      \Delta'_k = \sqrt{\Delta_k^2-2N_k^2E_{noise}}.

    Closer to the noise, this is biased upward (the length of a noisy step
    is a folded, or noncentral chi, variable), so the step is instead
    projected onto the direction in which the normalized denoised spectra
    change across it,

    .. math::

      \Delta'_k = \frac{1}{\sqrt{\int t_k^2\,dB_0}}
      \int(\hat{c}_{k+1}-\hat{c}_k)\,t_k\,dB_0,

    .. math::

      t_k = \sum_{j=1}^{r_k}(\hat{c}_{k+1+j}-\hat{c}_{k-j}).

    The direction pools up to four spectra on each side of the step.
    Near the ends, :math:`r_k` is the number of available pairs, and a step
    with no pair uses its own direction. Pooling reduces uncertainty in
    the direction. Excluding the two spectra of the step prevents
    independent scan noise from systematically adding to the projection.
    The cumulant returned is then :math:`C'_i=\sum_{k=1}^{i}\Delta'_k`.
    See :ref:`sphx_glr_auto_examples_cumulant_noise_pause.py`.

    The discrete implementation uses ``np.diff`` along ``indirect_dim``.
    The common field-axis scale factor cancels, so all integrals use a mean.

    Parameters
    ==========
    noise_fraction: float, default 0.05
        Passed to :func:`svd_denoise`.
    subtract_noise: bool, default True
        Setting this to ``False`` skips both steps.
        This is **only** intended for the test and example that demonstrate
        why the noise must be removed (without it, cumulants of the same
        transition differ depending on how many spectra were acquired);
        do not use it for analysis.
    quadrature_threshold: float, default 64
        Multiplier of the estimated squared noise for switching from
        projection to quadrature. Must be at least 1. Use ``np.inf``
        for projection at every step.
    """
    if subtract_noise:
        if not quadrature_threshold >= 1:
            raise ValueError("quadrature_threshold must be at least 1")
        d, E_noise = svd_denoise(d.real, indirect_dim, direct_dim, noise_fraction)
    spectrum_rms = (d.real**2).mean(direct_dim).run(np.sqrt)
    cumulant = d.real / spectrum_rms
    # pyspecdata's diff divides by the axis spacing, so use np.diff, whose
    # same-length wrapper generates a final point that we drop.
    if subtract_noise:
        def pooled_secants(spectra, axis):
            """Sum the flanking secants at every step along the acquisition axis."""
            spectra = np.moveaxis(spectra, axis, 0)
            # {{{ contract a sliding view against symmetric flanking windows
            # Each window contains four earlier scans, the two scans of the step,
            # and four later scans. Truncate both flanks equally at the boundaries.
            windows = np.lib.stride_tricks.sliding_window_view(
                np.pad(spectra, [(4, 5), *([(0, 0)] * (spectra.ndim - 1))]), 10, axis=0
            )
            k = np.arange(len(spectra))
            width = np.minimum(k, len(spectra) - 2 - k)
            distance = np.array([4, 3, 2, 1, 0, 0, 1, 2, 3, 4])
            weights = (distance <= width[:, None]) * np.array(
                [-1, -1, -1, -1, 0, 0, 1, 1, 1, 1]
            )
            # At the two ends only the step itself is available. The extra last
            # row keeps the nddata axis intact until the caller slices it off.
            weights[[0, -2], 4:6] = [-1, 1]
            direction = np.einsum("ij,i...j->i...", weights, windows)
            # }}}
            return np.moveaxis(direction, 0, axis)

        projection = cumulant.C.run(pooled_secants, indirect_dim)[indirect_dim, :-1]
    cumulant.run(np.diff, indirect_dim)
    cumulant = cumulant[indirect_dim, :-1]
    if subtract_noise:
        noise_term = 2 * E_noise / spectrum_rms[indirect_dim, :-1] ** 2
        # steps near the noise take the projection instead of the quadrature
        # result; .data because a mask along one axis is a plain array
        if np.isinf(quadrature_threshold):
            near_noise = np.ones(cumulant.shape[indirect_dim], dtype=bool)
        else:
            near_noise = (
                (cumulant**2).mean(direct_dim) <= quadrature_threshold * noise_term
            ).data
        projection = projection[indirect_dim, near_noise]
        direction_rms = (projection**2).mean(direct_dim).run(np.sqrt)
        direction_rms[indirect_dim, direction_rms.data == 0] = 1
        projection /= direction_rms
        projection *= cumulant[indirect_dim, near_noise]
        projection.mean(direct_dim)
    cumulant **= 2
    cumulant.mean(direct_dim)
    if subtract_noise:
        cumulant -= noise_term
        # zeroing first only keeps the (possibly negative) near-noise values
        # out of the square root
        cumulant[indirect_dim, near_noise] = 0
        cumulant.run(np.sqrt)
        cumulant[indirect_dim, near_noise] = projection
    else:
        cumulant.run(np.sqrt)
    cumulant.run(np.cumsum, indirect_dim)
    return cumulant
