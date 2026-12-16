"""Align a 2D ESR data set
=======================

This example aligns an ESR time series from the 250428 experiment. The
alignment correlates consecutive groups of spectra against local references,
aligns neighboring chunk averages, and then aligns every spectrum against
the mean of the entire series. The RMS cumulant compares the spectra before and after
alignment.
"""

from matplotlib.pyplot import rcParams
from pyspecdata import find_file, figlist_var
from pyspecProcScripts import align_esr_2d, cumulant_rms

rcParams["image.aspect"] = "auto"

# sphinx_gallery_thumbnail_number = 3

# Load a 2D ESR file with direct field axis $B_0$ and indirect axis Time.
d = find_file("Temperature_vs_Time_250428.h5", exp_type="rs_proc_data", expno="all_spectra").real
d.reorder("$B_0$", first=False)

with figlist_var() as fl:
    fl.next("raw 2D ESR")
    fl.image(d)

    fl.next("difference from average, raw")
    fl.image(d['Time':(0,400)] - d['Time':(0,400)].C.mean('Time'))

    fl.next("difference from average, raw, plot a few")
    fl.plot((d['Time':(0,400)] - d['Time':(0,400)].C.mean('Time'))['Time',::100])

    fl.next("cumulant RMS", legend=True)
    fl.plot(cumulant_rms(d, "Time"), label="before alignment")

    align_esr_2d(d, "Time", fl=fl)

    fl.next("aligned 2D ESR")
    fl.image(d.reorder("$B_0$", first=False))

    fl.next("cumulant RMS")
    fl.plot(cumulant_rms(d, "Time"), label="after alignment")

    fl.next("difference from average, after align")
    fl.image(d['Time':(0,400)] - d['Time':(0,400)].C.mean('Time'))
