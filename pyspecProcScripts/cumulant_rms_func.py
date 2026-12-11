import numpy as np


def cumulant_rms(
    d,
    indirect_dim,
    direct_dim="$B_0$",
    subtract_noise=True,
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

    Noise does not cancel in :math:`\Delta_i`: each recorded spectrum is
    :math:`s_k=s'_k+n_k`, where the noise :math:`n_k` has the same energy
    :math:`E_{noise}=\int|n_k|^2\,dB_0` in every spectrum, so with
    :math:`N_k=1/\sqrt{\int|s_k|^2\,dB_0}`,

    .. math::

      \Delta_k^2 \approx {\Delta'_k}^2 + 2N_k^2E_{noise},

    where :math:`\Delta'_k` is the step between the noise-free spectra.
    Left in, this term makes the cumulant grow with the number of spectra
    acquired, even where the spectrum does not change.
    The cumulant returned is therefore :math:`C'_i=\sum_{k=1}^{i}\Delta'_k`.

    Because :math:`\Delta_k` is the length of a noisy difference vector
    (a noncentral chi, or Rice, variable -- the multidimensional folded
    normal), :math:`\sqrt{\Delta_k^2-2N_k^2E_{noise}}` is biased upward
    whenever the noise dominates the step.
    It is therefore used only for steps with
    :math:`\Delta_k^2>4\cdot 2N_k^2E_{noise}`.
    Smaller steps are instead projected onto the direction along which the
    spectrum is changing,

    .. math::

      \Delta'_k = \frac{\int(\hat{s}_{k+1}-\hat{s}_k)\,t_k\,dB_0}
      {\sqrt{\int|t_k|^2\,dB_0-E_{t_k}}},

    where :math:`t_k` is the mean of the :math:`L` normalized spectra after
    the step minus the mean of the :math:`L` before it (excluding
    :math:`\hat{s}_k` and :math:`\hat{s}_{k+1}`, so that its noise is
    independent of the step's), :math:`E_{t_k}` is the noise energy of
    :math:`t_k`, and :math:`L` is the smallest value for which
    :math:`\int|t_k|^2\,dB_0>4E_{t_k}`.
    The noise in the projection averages to zero instead of folding into a
    positive bias.

    :math:`E_{noise}` is half the mean-square difference between the two
    (unnormalized) spectra in the series that differ least.

    See :ref:`sphx_glr_auto_examples_cumulant_noise_pause.py`.

    The discrete implementation uses ``np.diff`` along ``indirect_dim``.
    The common field-axis scale factor cancels, so all integrals use a mean.

    Parameters
    ==========
    d: nddata
        Spectra along ``direct_dim``, arranged along ``indirect_dim``.
    indirect_dim: str
        The dimension along which the cumulant accumulates.
    direct_dim: str, default ``"$B_0$"``
        The spectral (field) dimension.
    subtract_noise: bool, default True
        Setting this to ``False`` sets the estimated :math:`E_{noise}` to
        zero.
        This is **only** intended for the test and example that demonstrate
        why the noise must be subtracted (without it, cumulants of the same
        transition differ depending on how many spectra were acquired);
        do not use it for analysis.
    """
    spectrum_rms = (
        d.real.run(lambda x: abs(x) ** 2).mean(direct_dim).run(np.sqrt)
    )
    normalized = d.real / spectrum_rms
    # pyspecdata wraps np.diff with its same-length internal difference helper;
    # the final point is generated by that helper, so drop it explicitly.
    steps_squared = (
        normalized.C.run(np.diff, indirect_dim)[indirect_dim, :-1]
        .run(lambda x: abs(x) ** 2)
        .mean(direct_dim)
    )
    E_noise = _noise_energy(d, indirect_dim, direct_dim)
    if not subtract_noise:
        E_noise = 0.0
    # 2 N_k^2 E_noise, with N_k the normalization of the earlier spectrum of
    # each step
    noise_term = 2 * E_noise / spectrum_rms[indirect_dim, :-1] ** 2
    resolved = (steps_squared > 4 * noise_term).data
    step_estimate = (steps_squared - noise_term).run(
        lambda x: np.sqrt(np.clip(x, 0, None))
    )
    if not resolved.all():
        step_estimate.data[~resolved] = _projected_steps(
            normalized, spectrum_rms, indirect_dim, direct_dim, E_noise
        )[~resolved]
    return step_estimate.run(np.cumsum, indirect_dim)


def _noise_energy(d, indirect_dim, direct_dim):
    """Half the mean-square difference (mean over ``direct_dim``) between the
    two unnormalized spectra that differ least; see :func:`cumulant_rms`.

    The minimum runs over every pair of spectra, which needs the matrix of
    pairwise inner products; pyspecdata has no native pairwise reduction, so
    this is the one place the raw spectra are handled as a plain 2D array
    (no metadata is carried out of this function)."""
    spectra = d.real.reorder([indirect_dim, direct_dim]).data
    if spectra.shape[0] < 2:
        return 0.0
    n_points = spectra.shape[1]
    mean_square = (spectra**2).mean(axis=1)
    pair_ms = (
        mean_square[:, None]
        + mean_square[None, :]
        - 2 * (spectra @ spectra.T) / n_points
    )
    np.fill_diagonal(pair_ms, np.inf)
    return max(float(pair_ms.min()), 0.0) / 2


def _projected_steps(normalized, spectrum_rms, indirect_dim, direct_dim, E_noise):
    """Each step projected onto the local direction of spectral change; see
    :func:`cumulant_rms`.

    The block length :math:`L` is chosen separately for every step, which is
    a loop over steps with running sums along ``indirect_dim``; this is done
    on plain arrays, and only the vector of projected steps (one value per
    step, in the same order as the steps along ``indirect_dim``) is
    returned."""
    hat = normalized.reorder([indirect_dim, direct_dim]).data
    N_squared = 1 / spectrum_rms.data**2
    n = hat.shape[0]
    # running sums give the mean (and its noise energy) of any block of
    # consecutive spectra
    hat_sum = np.vstack([np.zeros(hat.shape[1]), np.cumsum(hat, axis=0)])
    N_squared_sum = np.concatenate([[0.0], np.cumsum(N_squared)])

    def block(a, b):
        return (
            (hat_sum[b] - hat_sum[a]) / (b - a),
            E_noise * (N_squared_sum[b] - N_squared_sum[a]) / (b - a) ** 2,
        )

    def direction(k, L):
        "difference of the blocks after and before step k, and its noise"
        before = (max(0, k - L), k)
        after = (k + 2, min(n, k + 2 + L))
        if before[1] > before[0] and after[1] > after[0]:
            (m_after, e_after), (m_before, e_before) = block(*after), block(
                *before
            )
        elif after[1] - after[0] >= 2:  # first step: split the after block
            mid = (after[0] + after[1]) // 2
            (m_after, e_after), (m_before, e_before) = block(
                mid, after[1]
            ), block(after[0], mid)
        elif before[1] - before[0] >= 2:  # last step: split the before block
            mid = (before[0] + before[1]) // 2
            (m_after, e_after), (m_before, e_before) = block(
                mid, before[1]
            ), block(before[0], mid)
        else:
            return None, None
        return m_after - m_before, e_after + e_before

    projected = np.empty(n - 1)
    for k in range(n - 1):
        step = hat[k + 1] - hat[k]
        t, t_noise, found = None, None, False
        for L in range(1, n + 1):
            this_t, this_noise = direction(k, L)
            if this_t is not None:
                t, t_noise = this_t, this_noise
                if (t**2).mean() > 4 * t_noise:
                    found = True
                    break
            if k - L <= 0 and k + 2 + L >= n:
                break
        if t is None:
            projected[k] = np.sqrt((step**2).mean())
            continue
        t_ms = (t**2).mean()
        length = np.sqrt(t_ms - t_noise) if found else np.sqrt(t_ms)
        projected[k] = (step * t).mean() / length
    return projected
