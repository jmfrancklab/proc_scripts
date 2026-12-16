from operator import index

import numpy as np
from numpy import pi
import matplotlib.pyplot as plt
from pyspecdata import nddata, pyspec_config

_figure_mode_setting = pyspec_config.get_setting(
    "figures", section="mode", environ="pyspecdata_figures"
)


def calculate_esr_2d_shift(
    d,
    indirect_dim,
    direct_dim="$B_0$",
    correlation_slice=None,
    zerofill_factor=200,
    ax=None,
    reference=None,
):
    """Calculate ESR shifts against the mean of the supplied spectra.

    ``reference`` is only for internal reuse of this calculation, including
    the recursive call with the computed mean. Leave it unset in direct calls.
    """
    if reference is None:
        return calculate_esr_2d_shift(
            d,
            indirect_dim,
            direct_dim=direct_dim,
            correlation_slice=correlation_slice,
            zerofill_factor=zerofill_factor,
            ax=ax,
            reference=d.C.mean(indirect_dim),
        )
    average_spectrum = reference.C.ift(direct_dim).run(np.conj)

    # Zero fill only the correlation calculation.  This refines the shift grid
    # without changing the number of points in the aligned ESR spectra.
    correlation_pad = d.data.shape[d.dimlabels.index(direct_dim)]
    correlation_pad *= zerofill_factor
    correlation = d.C
    correlation.ift(direct_dim)
    correlation *= average_spectrum
    correlation.ft_new_startpoint(direct_dim, "f")
    correlation.ft(direct_dim, shift=True, pad=correlation_pad)
    if ax is not None:
        correlation_for_plot = correlation.real.C.reorder(
            [indirect_dim, direct_dim]
        )[direct_dim, ::zerofill_factor]
        ax.imshow(
            correlation_for_plot.data,
            aspect="auto",
            origin="lower",
        )
        ax.set_title("correlation")
        ax.set_xlabel(direct_dim)
        ax.set_ylabel(indirect_dim)
    if correlation_slice is not None:
        correlation = correlation[direct_dim:correlation_slice]
    return correlation.real.argmax(direct_dim)


def align_esr_2d(
    d,
    indirect_dim,
    direct_dim="$B_0$",
    correlation_slice=None,
    zerofill_factor=60,
    n_chunks=None,
    chunk_extender_frac=0,
    spectra_per_chunk=120,
    fl=None,
):
    r"""Correlation-align a 2D ESR data set in place.

    This is intended for ESR data where every spectrum shares a common direct
    field axis and the spectra are arranged along one indirect dimension, such
    as temperature or time.  Unlike :func:`align_esr`, this does not build a
    shared interpolation axis and does not apply any vertical scale matching.
    First align spectra within consecutive chunks. Correlate the mean of
    each aligned chunk with the mean of the preceding aligned chunk and
    accumulate the relative shifts. Then align every spectrum against the
    mean of the entire shifted series. Subtracting the mean shift preserves
    the average field position.

    Parameters
    ==========
    d: nddata
        The 2D ESR data set to adjust in place.
    indirect_dim: str
        The dimension indexing the ESR spectra to be aligned.
    direct_dim: str, default ``"$B_0$"``
        The ESR field dimension.
    correlation_slice: tuple default None
        Optional range of direct-axis shifts for the correlations.
    zerofill_factor: int default 60
        Zero-filling factor used only while calculating the correlation
        function.  This gives a finer shift axis without changing the number
        of points in the final aligned spectrum.
    spectra_per_chunk: int default 120
        Number of consecutive spectra in each group before adding overlap.
        The last group may be shorter.
    n_chunks: int, optional
        Override ``spectra_per_chunk`` with a fixed number of groups.
    chunk_extender_frac: float default 0
        Optional overlap, specified as the fraction of a chunk width added
        at each end.
    fl: figlist_var default None
        If supplied, show diagnostic plots for the raw data, correlation
        chunks, and stitched ESR shift curve.

    Returns
    =======
    nddata
        The same object supplied as ``d``, baseline corrected, shifted in
        place, and converted to its real component.
    """
    def apply_shifts(spectra, shifts):
        spectra.ift(direct_dim)
        spectra.data *= np.exp(
            -2j * pi * spectra.fromaxis(direct_dim) * shifts
        ).reorder(spectra.dimlabels).data
        spectra.ft(direct_dim)
        return spectra.run(np.real)

    # {{{ set chunk boundaries and any overlap in acquisition order
    n_indirect = d.shape[indirect_dim]
    if n_chunks is None:
        chunk_size = index(spectra_per_chunk)
        if chunk_size < 1:
            raise ValueError("spectra_per_chunk must be positive")
        edges = np.r_[np.arange(0, n_indirect, chunk_size), n_indirect]
        overlap = chunk_extender_frac * chunk_size
    else:
        n_chunks = min(index(n_chunks), n_indirect)
        if n_chunks < 1:
            raise ValueError("n_chunks must be positive")
        edges = np.linspace(0, n_indirect, n_chunks + 1)
        overlap = chunk_extender_frac * n_indirect / n_chunks
    n_chunks = len(edges) - 1
    # }}}

    # {{{ plot the raw series and prepare baseline-corrected spectra
    # Remove a simple right-edge baseline from each spectrum before alignment,
    # matching the lightweight baseline correction used by align_esr.
    if fl:
        if _figure_mode_setting != "standard":
            fl.par_break()
        fl.next("Raw 2D ESR", legend=True)
        fl.image(d.real.C.reorder([indirect_dim, direct_dim]))
        if _figure_mode_setting != "standard":
            fl.par_break()

    baseline = d[direct_dim, -50:].C.mean(direct_dim)
    baseline_shape = []
    for this_dim in d.dimlabels:
        if this_dim in baseline.dimlabels:
            baseline_shape.append(d.data.shape[d.dimlabels.index(this_dim)])
        else:
            baseline_shape.append(1)
    d.data -= baseline.data.reshape(baseline_shape)
    d.set_ft_initial(direct_dim, "f")
    # }}}

    indirect_axis = d.getaxis(indirect_dim)

    # {{{ allocate a diagnostic correlation panel for each chunk

    if fl:
        n_rows = int(np.ceil(np.sqrt(n_chunks)))
        n_cols = int(np.ceil(float(n_chunks) / n_rows))
        fig, ax_array = plt.subplots(n_rows, n_cols)
        fl.next("2D ESR correlation chunks", fig=fig)
        ax_array = np.asarray(ax_array).ravel()
        if _figure_mode_setting != "standard":
            fl.par_break()
    else:
        ax_array = [None] * n_chunks
    # }}}

    # {{{ align within chunks and accumulate shifts across adjacent chunks
    chunk_shift_plots = []
    shift_sum = np.zeros(n_indirect)
    shift_count = np.zeros(n_indirect)
    previous_mean = None
    chunk_offset = 0
    for j in range(n_chunks):
        start_idx = max(0, int(np.floor(edges[j] - overlap)))
        stop_idx = min(n_indirect, int(np.ceil(edges[j + 1] + overlap)))

        this_chunk = d[indirect_dim, start_idx:stop_idx]
        this_shift = calculate_esr_2d_shift(
            this_chunk,
            indirect_dim,
            direct_dim=direct_dim,
            correlation_slice=correlation_slice,
            zerofill_factor=zerofill_factor,
            ax=ax_array[j]
        )
        if ax_array[j] is not None:
            ax_array[j].set_title(
                "%s %0.3g to %0.3g"
                % (
                    indirect_dim,
                    indirect_axis[start_idx],
                    indirect_axis[stop_idx - 1],
                )
            )

        # {{{ correlate the internally aligned means of neighboring chunks
        # Each pair gives a relative offset. Accumulate them to express the
        # local shifts in one field frame before averaging the whole series.
        this_mean = apply_shifts(this_chunk.C, this_shift).mean(indirect_dim)
        if previous_mean is not None:
            chunk_offset += calculate_esr_2d_shift(
                this_mean,
                indirect_dim,
                direct_dim=direct_dim,
                correlation_slice=correlation_slice,
                zerofill_factor=zerofill_factor,
                reference=previous_mean,
            ).item()
        previous_mean = this_mean
        this_shift.data += chunk_offset
        # }}}
        shift_sum[start_idx:stop_idx] += this_shift.data
        shift_count[start_idx:stop_idx] += 1
        chunk_shift_plots.append(this_shift.C)
    # }}}

    # {{{ finish the chunk plots and center the staged shifts
    if fl:
        for j in range(n_chunks, len(ax_array)):
            ax_array[j].axis("off")
        fig.tight_layout()

    full_shift_data = shift_sum / shift_count
    center_shift = np.mean(full_shift_data)
    full_shift_data -= center_shift
    for this_shift in chunk_shift_plots:
        this_shift.data -= center_shift

    shifts = nddata(full_shift_data, [n_indirect], [indirect_dim])
    shifts.setaxis(indirect_dim, indirect_axis)
    # }}}

    # {{{ align the original spectra to one full-series reference
    # Evaluate the correlations in batches to bound the zero-filled FFT
    # size. Every batch uses the same reference from the staged alignment.
    reference = apply_shifts(d.C, shifts).mean(indirect_dim)
    for j in range(0, n_indirect, 120):
        batch = slice(j, j + 120)
        shifts.data[batch] = calculate_esr_2d_shift(
            d[indirect_dim, batch],
            indirect_dim,
            direct_dim=direct_dim,
            correlation_slice=correlation_slice,
            zerofill_factor=zerofill_factor,
            reference=reference,
        ).data
    shifts.data -= shifts.data.mean()
    # }}}

    # {{{ record and plot shifts in the common field frame
    d.set_prop("ESR_alignment_shifts", shifts)
    d.set_prop("ESR_alignment_direct_dim", direct_dim)
    d.set_prop("ESR_alignment_indirect_dim", indirect_dim)
    d.set_prop("ESR_alignment_n_chunks", n_chunks)
    d.set_prop("ESR_alignment_zerofill_factor", zerofill_factor)
    if fl:
        fl.next("ESR shifts", legend=True)
        for j, this_shift in enumerate(chunk_shift_plots):
            plt.plot(
                this_shift.getaxis(indirect_dim),
                this_shift.data,
                alpha=0.5,
                label="chunk %d" % (j + 1),
            )
        plt.plot(
            shifts.getaxis(indirect_dim),
            shifts.data,
            alpha=0.2,
            color="k",
            label="global alignment",
        )
        plt.ylabel(direct_dim)
    # }}}

    return apply_shifts(d, shifts)
