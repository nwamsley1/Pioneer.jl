# ©2026 Washington University
#
# This file is part of Pioneer.jl and is licensed under the
# Washington University non-commercial research license.
# See the LICENSE file in the project root for full terms.

# De-summed ZT Scan DIA files (convertSciex, vendor/SciexWiff/Desum.jl) are searched by the standard DIA path, not
# the ZT meta-scan path. The converter wrote every (halved) de-summed slice as an ordinary DIA window at its measured
# transmission centre and FWHM, so neighbouring windows overlap heavily (a 5 Da method writes ~4.4 Da wide windows
# ~2 Da apart after halving). Three things differ from other DIA files, all keyed on `desum_dia_mode`:
#   - quad tuning samples every overlapping slice of a tuning precursor's cycle and fits ±1 Da beyond the written
#     edges (QuadTuningSearch/utils.jl: get_scan_to_prec_idx_slices, DESUM_QT_FIT_REACH);
#   - Main Search adds per-cycle Q1 profile features (desum_features.jl) and collapses the PSMs to one per
#     (precursor, cycle) (desum_psm_collapse.jl), per deconvolution round when the file is searched in rounds;
#   - a collapsed file's PSMs are grouped by precursor alone (one window) for the chromatogram features.

"Whether a file is de-summed ZT Scan data (written by convertSciex with de-summing), searched as overlapping DIA."
function desum_dia_mode(spectra::MassSpecData)
    meta = getAcquisitionMetadata(spectra)
    meta === nothing && return false
    return get(meta, "acquisition_type", "") == "zt_scan_dia_desummed"
end
