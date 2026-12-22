# ©2026 Washington University
#
# This file is part of Pioneer.jl and is licensed under the
# Washington University non-commercial research license.
# See the LICENSE file in the project root for full terms.

# Main search of a file whose PSMs went to disk in rounds (chunked_main_search.jl): merged into
# precursor-complete files, and MainSearch scores them file by file.
#
# The result is the same as scoring the whole table in memory. The in-memory table is the rounds in
# scan order, stably sorted by precursor, i.e. ordered by (precursor_idx, scan_idx); the merged
# files hold exactly that order. Every step is per row or per precursor, apart from LightGBM's
# training sample, which is drawn by the same global row positions, and the iRT correction fit,
# which uses one refinement row per precursor.

"""Where a file's on-disk PSMs live during its main search."""
main_psm_dir(search_context::SearchContext, ms_file_idx::Integer) =
    joinpath(getDataOutDir(search_context), "temp_data", "main_psms", "file_$(ms_file_idx)")

"""
Working bytes per PSM while a merged file is scored: the featured row (~311 B for 97 columns)
plus its LightGBM feature matrix and the fold gather in prediction. Sizes the merged files from
`max_psm_memory_mb`.
"""
const PARTITION_BYTES_PER_ROW = 900

"""Rows per merged PSM file: the PSM memory budget over `PARTITION_BYTES_PER_ROW`."""
partition_rows(search_context::SearchContext, ms_file_idx::Integer) =
    max(250_000, floor(Int, file_psm_memory_mb(search_context, ms_file_idx) * 1e6 / PARTITION_BYTES_PER_ROW))

"""Below this many PSMs a multi-chunk file is scored in memory: it is small, and LightGBM's
small-data model competition needs the whole table."""
const PARTITION_MIN_ROWS = 400_000

@inline _pid_scan_key(pc, sc, r) = (UInt64(pc[r]) << 32) | UInt64(sc[r])

"""Throw unless `df` is sorted by (precursor_idx, scan_idx): the merge assumes it."""
function _assert_precursor_scan_sorted(df::DataFrame)
    pc = df[!, :precursor_idx]::Vector{UInt32}; sc = df[!, :scan_idx]::Vector{UInt32}
    @inbounds for r in 2:length(pc)
        _pid_scan_key(pc, sc, r - 1) <= _pid_scan_key(pc, sc, r) ||
            error("PSM round file is not sorted by (precursor_idx, scan_idx) at row $r")
    end
    return nothing
end

"""
    precursor_part_ranges(pcs, target_rows) -> Vector{Tuple{UInt32, UInt32}}

The precursor-id ranges [lo, hi] of the parts a merge of files with precursor columns `pcs` (each
sorted) is cut into: walking all rows in precursor order, a part is closed before the next
precursor once it holds `target_rows` rows, so it ends only where the precursor changes.
"""
function precursor_part_ranges(pcs::Vector{Vector{UInt32}}, target_rows::Int)
    allp = reduce(vcat, pcs; init = UInt32[])
    sort!(allp)
    ranges = Tuple{UInt32, UInt32}[]
    acc = 0; lo = UInt32(0); prev = UInt32(0); open = false
    i = 1; n = length(allp)
    @inbounds while i <= n
        pid = allp[i]; j = i
        while j < n && allp[j + 1] == pid
            j += 1
        end
        if open && acc >= target_rows          # close the part before this precursor
            push!(ranges, (lo, prev)); acc = 0; open = false
        end
        open || (lo = pid; open = true)
        acc += j - i + 1; prev = pid; i = j + 1
    end
    open && push!(ranges, (lo, prev))
    return ranges
end

# function barrier: one column of a part, gathered row by row in merge order (`bf` = file, `br` = row)
function _gather_rows!(dst::Vector, cols::Vector{C}, bf::Vector{Int32}, br::Vector{Int32}, n::Int) where {C}
    @inbounds for i in 1:n; dst[i] = cols[bf[i]][br[i]]; end
    return dst
end

"""
    _part_merge_order(pcs, scs, lo, hi) -> (bf, br)

Merge order of one part: the rows of precursors [lo, hi] from every file, by (precursor_idx,
scan_idx). Each file holds them as one contiguous slice (two binary searches on its sorted precursor
column); the slices are merged through a small (key, file) heap. `bf[i]`, `br[i]` are the file and
row of the part's i-th row.
"""
function _part_merge_order(pcs::Vector{Vector{UInt32}}, scs::Vector{Vector{UInt32}}, lo::UInt32, hi::UInt32)
    nf = length(pcs)
    a = [searchsortedfirst(pcs[f], lo) for f in 1:nf]
    b = [searchsortedlast(pcs[f], hi) for f in 1:nf]
    n = sum(f -> max(0, b[f] - a[f] + 1), 1:nf; init = 0)
    bf = Vector{Int32}(undef, n); br = Vector{Int32}(undef, n)
    heap = BinaryMinHeap{Tuple{UInt64, Int32}}()
    pos = copy(a)
    for f in 1:nf
        a[f] <= b[f] && push!(heap, (_pid_scan_key(pcs[f], scs[f], a[f]), Int32(f)))
    end
    i = 0
    @inbounds while !isempty(heap)
        _, f = pop!(heap)
        r = pos[f]; i += 1; bf[i] = f; br[i] = Int32(r); pos[f] = r + 1
        r + 1 <= b[f] && push!(heap, (_pid_scan_key(pcs[f], scs[f], r + 1), f))
    end
    return bf, br
end

"""
    merge_by_precursor(on_part, paths; target_rows) -> Int

Merge Arrow files, each sorted by (precursor_idx, scan_idx), and call `on_part(df)` with
consecutive parts of about `target_rows` rows. Each part is sorted the same way and holds every row
of each of its precursors: a part ends only where the precursor changes (`precursor_part_ranges`).
Returns the number of parts.

The parts' precursor ranges are fixed up front, so every part's row order is merged independently,
all parts in parallel (`_part_merge_order`); then each part's columns are gathered in parallel, one
column per task, and the parts are handed on in order. The parts and their rows are exactly those of
one streaming k-way merge over all rows.

Checks every part before handing it on: sorted, and starting after the previous part's last
precursor, so each precursor is in exactly one part; and that the parts hold every input row.
"""
function merge_by_precursor(on_part, paths::Vector{String}; target_rows::Int)
    tabs = [Arrow.Table(p) for p in paths]
    pcs = [Vector{UInt32}(t.precursor_idx) for t in tabs]; scs = [Vector{UInt32}(t.scan_idx) for t in tabs]
    lens = [length(p) for p in pcs]
    names_ = collect(Tables.columnnames(first(tabs)))
    colsets = [[Tables.getcolumn(t, nm) for t in tabs] for nm in names_]
    ranges = precursor_part_ranges(pcs, target_rows)
    orders = Vector{Tuple{Vector{Int32}, Vector{Int32}}}(undef, length(ranges))
    Threads.@threads for p in eachindex(ranges)
        orders[p] = _part_merge_order(pcs, scs, ranges[p]...)
    end
    n_parts = 0; n_out = 0; last_pid = UInt32(0)
    for p in eachindex(orders)
        bf, br = orders[p]
        n = length(bf)
        cols = Vector{AbstractVector}(undef, length(names_))
        Threads.@threads for j in eachindex(names_)
            cols[j] = _gather_rows!(Vector{eltype(first(colsets[j]))}(undef, n), colsets[j], bf, br, n)
        end
        df = DataFrame(cols, names_; copycols = false)
        _check_precursor_part(df, last_pid, n_parts + 1)
        last_pid = last(df[!, :precursor_idx]); n_parts += 1; n_out += n
        orders[p] = (Int32[], Int32[])            # free this part's order
        on_part(df)
    end
    n_out == sum(lens) || error("PSM merge produced $n_out rows, expected $(sum(lens))")
    return n_parts
end

"""Throw unless part `i` is sorted by (precursor_idx, scan_idx) and starts after `last_pid`, the
previous part's last precursor."""
function _check_precursor_part(df::DataFrame, last_pid::UInt32, i::Int)
    pc = df[!, :precursor_idx]::Vector{UInt32}; sc = df[!, :scan_idx]::Vector{UInt32}
    i > 1 && first(pc) <= last_pid &&
        error("PSM merge: precursor $(first(pc)) is split across parts $(i - 1) and $i")
    @inbounds for r in 2:length(pc)
        _pid_scan_key(pc, sc, r - 1) <= _pid_scan_key(pc, sc, r) ||
            error("PSM merge: part $i is not sorted at row $r")
    end
    return nothing
end

"""A merged or featured PSM file as an in-memory DataFrame with ordinary vector columns."""
_load_psm_file(path::String) = DataFrame(Arrow.Table(path); copycols = true)

"""
    mainsearch_best_partitioned!(parts, results, params, search_context, ms_file_idx, spectra,
                                    center_mzs, isolation_widths, bitvec_rank_table)

First half of MainSearch's per-file scoring (`_mainsearch_best_in_memory!`) over precursor-complete
PSM files, one file in memory at a time:

- pass A: prescore and chromatogram features; write the featured file
- LightGBM: the same 250k-per-fold training sample, gathered by global row position
- pass B: out-of-fold scores; the iRT refinement rows (one per precursor); fit the correction
- pass C: apply the correction, re-predict, best PSM per precursor

Returns the same stage as `_mainsearch_best_in_memory!`; its `trace_input` is pass D, which
gathers only the rows of the precursors the trace features see.
"""
function mainsearch_best_partitioned!(parts::Vector{String}, results::MainSearchResults,
                                         params::MainSearchParameters,
                                         search_context::SearchContext, ms_file_idx::Int64,
                                         spectra::MassSpecData, center_mzs, isolation_widths,
                                         bitvec_rank_table)
    dir = dirname(first(parts))                       # the chunk files, sorted by (precursor, scan)
    cleanup = () -> (_rm_psm_dir(dir); setPsmPartitions!(search_context, ms_file_idx, nothing))
    n_meta = sum(p -> length(Arrow.Table(p).precursor_idx), parts)
    if n_meta < PARTITION_MIN_ROWS
        # the in-memory table: chunks in cycle order, stably sorted by precursor (as process_file!)
        psms = n_meta == 0 ? DataFrame() : reduce(vcat, (_load_psm_file(p) for p in parts))
        nrow(psms) > 0 && permute_psms_by_precursor_idx!(psms, results.sortperm_workspace)
        results.psms[] = psms
        cleanup()
        return _mainsearch_best_in_memory!(results, params, search_context, ms_file_idx, spectra,
                                           center_mzs, isolation_widths, bitvec_rank_table)
    end
    buffers = results.lgbm_buffers

    # ---- merge + pass A: each precursor-complete part gets its prescore and chromatogram
    # features in memory and is written once, featured ----
    featured = String[]; n_rows = Int[]; t_prepare = 0.0; t_ms1 = 0.0
    # de-summed ZT: the parts hold rows already featured and collapsed per round (chunked_main_deconvolution), so
    # each precursor has one window
    psm_collapse = desum_psm_collapse_on(spectra)
    t_merge = @elapsed merge_by_precursor(parts; target_rows = partition_rows(search_context, ms_file_idx)) do df
        t_prepare += @elapsed prepare_psm_features!(df, params, search_context, ms_file_idx, spectra)
        t_ms1 += @elapsed add_chromatogram_features!(df, psm_collapse ? nothing : spectra; bitvec_rank_table = bitvec_rank_table)
        f = joinpath(dir, "part_$(lpad(length(featured) + 1, 4, '0')).featured.arrow")
        Arrow.write(f, df); push!(featured, f); push!(n_rows, nrow(df))
    end
    foreach(safeRm, parts)                            # Windows: chunks may still be memory-mapped
    n_total = sum(n_rows)
    @user_info "Main search (on disk): merged $(length(parts)) chunk files into $(length(featured)) " *
               "precursor-complete parts in $(round(t_merge; digits = 1))s " *
               "(features $(round(t_prepare + t_ms1; digits = 1))s)"

    # ---- LightGBM: as _train_psm_classifier_with_fallback, without the whole-table matrix ----
    t_lgbm_start = time()
    lazy = DataFrame(Arrow.Table(featured); copycols = false)       # memory-mapped, read-only
    available_features = filter(f -> hasproperty(lazy, f),
                                model_features(PRESCORE_FEATURES, has_ion_mobility(search_context)))
    if :num_enzymatic_termini in available_features
        et = lazy[!, :num_enzymatic_termini]; fv = isempty(et) ? nothing : first(et)
        (isempty(et) || all(v -> isequal(v, fv), et)) &&
            deleteat!(available_features, findfirst(==(:num_enzymatic_termini), available_features))
    end
    all_targets = Vector{Bool}(lazy[!, :target])
    cv_fold = Vector{UInt8}(lazy[!, :cv_fold])
    idx0 = findall(cv_fold .== 0); idx1 = findall(cv_fold .== 1)
    fold_pairs = [(idx1, idx0), (idx0, idx1)]                         # (fit rows, scored rows)
    _sample_pos(n_avail) = n_avail > MAIN_LGBM_MAX_TRAIN ? randperm(n_avail)[1:MAIN_LGBM_MAX_TRAIN] :
                                                           collect(1:n_avail)
    sub_positions = [_sample_pos(length(fit_idx)) for (fit_idx, _) in fold_pairs]
    min_fit = minimum(length(fit_idx) for (fit_idx, _) in fold_pairs)
    min_fit > 50_000 || error("Partitioned scoring needs > 50,000 PSMs per fold, got $min_fit")
    @debug_l1 "  LightGBM CV (partitioned, $(length(parts)) files): fold0=$(length(idx0)) fold1=$(length(idx1)) PSMs; " *
              "train=$(length.(sub_positions))  MAX_TRAIN=$MAIN_LGBM_MAX_TRAIN"
    fold_predictors = Vector{Any}(undef, 2)
    t_fit = 0.0; t_gather = 0.0
    for (fi, (fit_idx, _)) in enumerate(fold_pairs)
        sub_pos = fit_idx[sub_positions[fi]]
        y_lbl = _prepare_labels(all_targets[sub_pos])
        if isempty(y_lbl) || length(unique(y_lbl)) == 1
            v = isempty(y_lbl) || y_lbl[1] == 0 ? 0.0 : 1.0
            fold_predictors[fi] = (kind = :constant, value = v, model = nothing, beta = nothing)
            continue
        end
        cls = build_lightgbm_classifier(; MAINSEARCH_LGBM_HP...)
        b_train = buffers.train
        GC.@preserve b_train begin
            t_gather += @elapsed (X_tr = feature_matrix!(b_train, lazy[sub_pos, available_features], available_features))
            t_fit += @elapsed LightGBM.fit!(cls, X_tr, y_lbl; verbosity = -1)
        end
        fold_predictors[fi] = (kind = :lgbm, value = NaN, model = cls, beta = nothing)
    end
    predictor = (available_features = available_features, fold_predictors = fold_predictors)
    lazy = nothing

    # ---- pass B: out-of-fold scores and the iRT refinement rows ----
    scores_oof = Vector{Float32}(undef, n_total); refinement_parts = DataFrame[]; off = 0
    t_load_b = 0.0; t_pred_b = 0.0
    for (i, f) in enumerate(featured)
        t_load_b += @elapsed (df = _load_psm_file(f))
        t_pred_b += @elapsed (df[!, :lgbm_score] = Float32.(predict_psm_classifier_scores(df, predictor; buffers = buffers)))
        scores_oof[(off + 1):(off + n_rows[i])] = df[!, :lgbm_score]
        push!(refinement_parts, _select_irt_refinement_psms(df))
        off += n_rows[i]
    end
    refinement_psms = reduce(vcat, refinement_parts)
    t_train_cv = time() - t_lgbm_start
    @debug_l1 "  partitioned LightGBM: gather=$(round(t_gather, digits = 2))s fit=$(round(t_fit, digits = 2))s " *
              "passB load=$(round(t_load_b, digits = 2))s predict=$(round(t_pred_b, digits = 2))s"
    precursors = getPrecursors(getSpecLib(search_context))
    strategy = MainSearchIrtRefinement(precursors;
                                       q_value_threshold = PRESCORE_QVALUE_THRESHOLD,
                                       min_precursors = MAIN_IRT_REFINEMENT_MIN_PRECURSORS)
    models, training_target_precursors, _, _ = fit_mainsearch_irt_refinement(refinement_psms, strategy)
    refined = !isempty(models)
    t_lgbm_end = time()

    # ---- pass C: refined iRT, re-predicted scores, best PSM per precursor ----
    t_c = time()
    all_scores = Vector{Float32}(undef, n_total); best_parts = DataFrame[]; off = 0
    t_load_c = 0.0
    for (i, f) in enumerate(featured)
        t_load_c += @elapsed (df = _load_psm_file(f))
        rows = (off + 1):(off + n_rows[i])
        if refined
            apply_mainsearch_irt_refinement_model!(df, strategy, models)
            df[!, :lgbm_score] = Float32.(predict_psm_classifier_scores(df, predictor; buffers = buffers))
        else
            df[!, :lgbm_score] = scores_oof[rows]
        end
        all_scores[rows] = df[!, :lgbm_score]
        push!(best_parts, select_best_per_precursor(df; center_mzs = center_mzs,
                                                    isolation_widths = isolation_widths))
        off += n_rows[i]
    end
    best_psms = reduce(vcat, best_parts)
    best_psms[!, :lgbm_prob] = copy(best_psms[!, :lgbm_score])
    @debug_l1 "  iRT refinement (file_idx=$ms_file_idx, partitioned): " *
              (refined ? "$(length(training_target_precursors)) training precursors" :
                         "skipped ($(length(training_target_precursors)) high-confidence target precursors)") *
              "; pass C $(round(time() - t_c, digits = 2))s (load $(round(t_load_c, digits = 2))s)"

    trace_input = (best, mask, peps) ->
        _trace_rows_partitioned(featured, n_rows, best, mask, peps, refined, strategy, models, all_scores)
    return (
        best_psms = best_psms,
        all_scores = all_scores,
        all_targets = all_targets,
        trace_input = trace_input,
        cleanup = cleanup,
        n_total_psms = n_total,
        timings = (prepare = t_prepare, competition = 0.0, apex = 0.0, ms1 = t_ms1,
                   lgbm_start = t_lgbm_start, lgbm_end = t_lgbm_end,
                   lgbm = (train_cv = t_train_cv, best = t_lgbm_end - t_lgbm_start - t_train_cv)),
    )
end

"""
Pass D: the rows the trace features read, i.e. every PSM of the precursors in `best`, in their
post-refinement state, with the matching entries of the per-row pass mask and PEPs.
"""
function _trace_rows_partitioned(featured, n_rows, best::DataFrame, mask::AbstractVector{Bool}, peps,
                        refined, strategy, models, all_scores)
    t_d = time()
    keep = Set(best[!, :precursor_idx]::Vector{UInt32})
    tabs = DataFrame[]; sel = Int[]; off = 0
    for (i, f) in enumerate(featured)
        pid = Arrow.Table(f).precursor_idx
        rows = findall(in(keep), pid)
        if !isempty(rows)
            df = _load_psm_file(f)[rows, :]
            refined && apply_mainsearch_irt_refinement_model!(df, strategy, models)
            df[!, :lgbm_score] = all_scores[off .+ rows]
            push!(tabs, df); append!(sel, off .+ rows)
        end
        off += n_rows[i]
    end
    @debug_l1 "  partitioned pass D: $(length(sel)) rows of $(length(keep)) precursors, $(round(time() - t_d, digits = 2))s"
    return (isempty(tabs) ? DataFrame() : reduce(vcat, tabs)), mask[sel], peps[sel]
end

"""Remove the PSM round directory; on Windows a still-mapped Arrow file can block this, so a failure
only warns (the directory is under temp_data)."""
function _rm_psm_dir(dir::String)
    try
        rm(dir; recursive = true, force = true)
    catch e
        GC.gc(true)
        try rm(dir; recursive = true, force = true) catch
            @user_warn "Could not remove PSM round directory $dir: $(sprint(showerror, e))"
        end
    end
end
