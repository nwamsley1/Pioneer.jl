# ©2026 Washington University
#
# This file is part of Pioneer.jl and is licensed under the
# Washington University non-commercial research license.
# See the LICENSE file in the project root for full terms.

# Per-file Main Search state (MainFileState, file_state.jl): the PSM memory budget, the on-disk PSM files of a
# multi-chunk main search, and which per-file passes library_search already ran.

"""
    init_file_state!(search_context, params, ms_file_idx)

Called by `execute_search` before each file of each stage: gives the file its PSM memory budget and partition slot
on first sight. MainSearch keeps the PSMs of any large file on disk (`chunked_main_deconvolution`).
"""
function init_file_state!(search_context::SearchContext, params::PioneerParameters, ms_file_idx::Int64)
    if !haskey(search_context.main_file_state, ms_file_idx)
        search_context.main_file_state[ms_file_idx] =
            MainFileState(Float64(params.optimization.machine_learning.max_psm_memory_mb), nothing)
    end
    return nothing
end

"""Merged, precursor-complete PSM files of a multi-chunk main search, or `nothing`."""
getPsmPartitions(s::SearchContext, idx::Integer) =
    (st = get(s.main_file_state, Int64(idx), nothing); st === nothing ? nothing : st.psm_partitions)

setPsmPartitions!(s::SearchContext, idx::Integer, paths::Union{Nothing, Vector{String}}) =
    (s.main_file_state[Int64(idx)].psm_partitions = paths)

"""Whether `library_search` built this file's table in memory from rounds, with the per-scan feature
passes and the precursor sort already applied."""
main_per_scan_done(s::SearchContext, idx::Integer) =
    (st = get(s.main_file_state, Int64(idx), nothing); st !== nothing && st.per_scan_done)

set_main_per_scan_done!(s::SearchContext, idx::Integer, done::Bool) =
    (s.main_file_state[Int64(idx)].per_scan_done = done)

"""Whether `chunked_main_deconvolution` already added the de-summed Q1 features and collapsed the PSMs
per round (ZT/desum_psm_collapse.jl), so MainSearch must not run them again."""
desum_round_done(s::SearchContext, idx::Integer) =
    (st = get(s.main_file_state, Int64(idx), nothing); st !== nothing && st.desum_round_done)

set_desum_round_done!(s::SearchContext, idx::Integer, done::Bool) =
    (s.main_file_state[Int64(idx)].desum_round_done = done)

"""The PSM memory budget in MB for a file (`max_psm_memory_mb`)."""
file_psm_memory_mb(s::SearchContext, idx::Integer) = s.main_file_state[Int64(idx)].psm_memory_mb
