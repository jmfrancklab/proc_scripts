import numpy as np


def svd_denoise(d, indirect_dim, direct_dim="$B_0$", noise_fraction=0.05):
    r"""Denoise a series of spectra by truncating their singular value
    decomposition.

    For the :math:`m\times n` matrix of spectra (:math:`\beta=m/n`, with
    :math:`m` and :math:`n` exchanged when :math:`m>n`), only the singular
    values above the optimal hard threshold for white noise of standard
    deviation :math:`\sigma` are kept (Gavish & Donoho, IEEE Trans. Inf.
    Theory 60, 5040 (2014)),

    .. math::

      \lambda^*(\beta)\sqrt{n}\,\sigma,

    .. math::

      \lambda^*(\beta) = \sqrt{2(\beta+1)
      + \frac{8\beta}{\beta+1+\sqrt{\beta^2+14\beta+1}}}.

    :math:`\sigma` is first estimated from the outer ``noise_fraction`` of
    ``direct_dim`` at each end.
    Since these can still contain some signal, :math:`\sigma` is then
    refined from the residual (the data minus the denoised data), which
    holds the noise in the :math:`(m-r)(n-r)` dimensions not spanned by the
    :math:`r` kept components, reapplying the threshold until :math:`\sigma`
    stops changing.

    Parameters
    ==========
    d: nddata
        Real spectra along ``direct_dim``, arranged along ``indirect_dim``.
    noise_fraction: float, default 0.05
        Fraction of ``direct_dim`` at each end that contains mostly noise
        (and baseline), used for the starting estimate of :math:`\sigma`.

    Returns
    =======
    denoised: nddata
        The spectra, keeping only the :math:`r` components above threshold.
    retained_noise: float
        The noise left in each denoised spectrum, :math:`r\sigma^2/n`, as a
        mean square over ``direct_dim``.
    """
    m, n = d.shape[indirect_dim], d.shape[direct_dim]
    n_edge = max(int(round(noise_fraction * n)), 2)
    edge_variances = [
        ((edge - edge.C.mean(direct_dim)) ** 2).mean(direct_dim).mean(indirect_dim)
        for edge in (d[direct_dim, :n_edge], d[direct_dim, -n_edge:])
    ]
    sigma = np.sqrt(
        (edge_variances[0] + edge_variances[1]).item() / 2 * n_edge / (n_edge - 1)
    )
    beta = min(m, n) / max(m, n)
    threshold_per_sigma = np.sqrt(
        max(m, n)
        * (
            2 * (beta + 1)
            + 8 * beta / (beta + 1 + np.sqrt(beta**2 + 14 * beta + 1))
        )
    )
    U, Sigma, Vh = d.svd(indirect_dim, direct_dim)
    for _ in range(100):
        kept = Sigma > threshold_per_sigma * sigma
        r = int(kept.data.sum())
        if r == min(m, n):
            break
        new_sigma = np.sqrt(
            (Sigma**2 * (Sigma <= threshold_per_sigma * sigma)).sum("SV").item()
            / ((m - r) * (n - r))
        )
        converged = abs(new_sigma - sigma) < 1e-6 * sigma
        sigma = new_sigma
        if converged:
            break
    kept = Sigma > threshold_per_sigma * sigma
    return (U * (Sigma * kept)) @ Vh, kept.data.sum() * sigma**2 / n
