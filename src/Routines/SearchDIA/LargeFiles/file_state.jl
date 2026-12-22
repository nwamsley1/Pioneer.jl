# ©2026 Washington University
#
# This file is part of Pioneer.jl and is licensed under the
# Washington University non-commercial research license.
# See the LICENSE file in the project root for full terms.

# Per-file Main Search state. Loads before SearchTypes: SearchContext holds one per file.

"""
    MainFileState

Per-file Main Search state: the PSM memory budget (`optimization.machine_learning.max_psm_memory_mb`)
that sizes the on-disk PSM files, those files once a multi-chunk main search has written them
(`nothing` otherwise), whether `library_search` already ran the per-scan feature passes and the
precursor sort on an in-memory table built from rounds (`chunked_main_deconvolution`), and whether
that function also already added the de-summed Q1 features and collapsed the PSMs per round
(`desum_round_done`, de-summed ZT files).
"""
mutable struct MainFileState
    psm_memory_mb::Float64
    psm_partitions::Union{Nothing, Vector{String}}
    per_scan_done::Bool
    desum_round_done::Bool
end
MainFileState(psm_memory_mb::Float64, psm_partitions) = MainFileState(psm_memory_mb, psm_partitions, false, false)
