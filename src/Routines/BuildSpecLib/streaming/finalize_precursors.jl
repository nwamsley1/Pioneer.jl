# ©2026 Washington University
#
# This file is part of Pioneer.jl and is licensed under the
# Washington University non-commercial research license.
# See the LICENSE file in the project root for full terms.

# precursors.arrow -> the library's precursors_table.arrow, one record batch at a time: the search-side column names,
# partner_precursor_idx (add_pair_indices!) and, with entrapments, entrapment_target_idx (add_entrapment_indices!).

const FINAL_PRECURSOR_NAMES = Dict(:accession_number => :accession_numbers, :precursor_charge => :prec_charge,
                                   :decoy => :is_decoy, :mods => :structural_mods)

"""
    finalize_precursor_table(in_path, out_path; entrapment_targets, extra_columns) -> (n_precursors, n_decoys)

Write `out_path` from the sorted precursor table at `in_path` with the contents of the in-memory step (rename,
`add_pair_indices!`, and `add_entrapment_indices!` when `entrapment_targets`), with `extra_columns` (name => values in
row order) added after the input's columns. The output is ONE record batch, as the
library readers expect (a multi-batch table reads back as chunked columns, which the precursor getters do not accept);
Arrow.write streams it from the memory-mapped input columns, so only the two index columns are built in memory. Rows
keep their order; the indices are row positions in it.
"""
function finalize_precursor_table(in_path::String, out_path::String; entrapment_targets::Bool,
                                  extra_columns = Pair{Symbol, AbstractVector}[])
    t = Arrow.Table(in_path)
    names = Symbol[]; cols = AbstractVector[]
    for (name, col) in zip(Tables.columnnames(t), Tables.columns(t))
        push!(names, get(FINAL_PRECURSOR_NAMES, name, name)); push!(cols, col)
    end
    for (name, col) in extra_columns   # e.g. ion mobility predicted alongside fragment prediction, in row order
        length(col) == length(t.pair_id) || error("column $name has $(length(col)) rows, table $(length(t.pair_id))")
        push!(names, name); push!(cols, col)
    end
    push!(names, :partner_precursor_idx)
    push!(cols, missing_if_zero(pair_partners(t.pair_id)))
    if entrapment_targets && hasproperty(t, :entrapment_pair_id)
        push!(names, :entrapment_target_idx)
        push!(cols, missing_if_zero(entrapment_target_rows(t.entrapment_pair_id, t.entrapment_group_id, t.decoy)))
    end
    Arrow.write(out_path, NamedTuple{Tuple(names)}(Tuple(cols)))
    return length(t.pair_id), count(t.decoy)
end

"Row indices with 0 = none, as the Union{Missing, T} column the in-memory step writes."
missing_if_zero(v::Vector{T}) where {T} = Union{Missing, T}[x == 0 ? missing : x for x in v]

"""
    pair_partners(pair_ids) -> Vector{Int64}

add_pair_indices!: the row of the other member of each row's pair_id group when the group has exactly two rows,
else 0.
"""
function pair_partners(pair_ids::AbstractVector)
    n = length(pair_ids)
    any(ismissing, pair_ids) && error("precursor table has rows without a pair_id")
    max_id = n == 0 ? 0 : Int(maximum(pair_ids))
    first_row = zeros(UInt32, max_id); second_row = zeros(UInt32, max_id); n_rows = zeros(UInt8, max_id)
    for (i, p) in enumerate(pair_ids)
        c = n_rows[p]
        c == 0 ? (first_row[p] = UInt32(i)) : c == 1 && (second_row[p] = UInt32(i))
        n_rows[p] = min(c + 0x01, 0x03)
    end
    partner = zeros(Int64, n)
    for (i, p) in enumerate(pair_ids)
        n_rows[p] == 2 && (partner[i] = first_row[p] == i ? second_row[p] : first_row[p])
    end
    return partner
end

"""
    entrapment_target_rows(entrapment_pair_ids, entrapment_group_ids, decoys) -> Vector{UInt32}

add_entrapment_indices!: for each non-decoy row with an entrapment_pair_id, the row of the (last) group-0 non-decoy
row with that id, else 0.
"""
function entrapment_target_rows(epair::AbstractVector, group::AbstractVector, decoy::AbstractVector)
    n = length(epair)
    max_id = 0
    for e in epair; ismissing(e) || (max_id = max(max_id, Int(e))); end
    target = zeros(UInt32, max_id)
    for (i, (e, g, d)) in enumerate(zip(epair, group, decoy))
        (!ismissing(e) && g == 0 && !d) && (target[e] = UInt32(i))
    end
    rows = zeros(UInt32, n)
    for (i, (e, d)) in enumerate(zip(epair, decoy))
        (!ismissing(e) && !d) && (rows[i] = target[e])
    end
    return rows
end

"""
    spawn_streamed_ion_mobility(precursors_path, im_model) -> Task

Predict the ion mobility of every row of the streamed precursors.arrow with `predict_ccs_koina` (what
`predict_ion_mobility` runs for the in-memory path), in a task, so it runs alongside fragment prediction. The task
returns `@timed` of `(ccs, inv_ion_mobility)`, both Vector{Float32} in row order. The active Koina client (task-local)
is carried into the task.
"""
function spawn_streamed_ion_mobility(precursors_path::String, im_model::String)
    client = current_koina_client()
    return Threads.@spawn with_koina_client(client) do
        @timed begin
            t = Arrow.Table(precursors_path)
            table = DataFrame(sequence = collect(t.sequence), mods = collect(t.mods),
                              precursor_charge = collect(t.precursor_charge))
            charges = collect(t.precursor_charge); mzs = collect(t.mz)
            t = nothing
            ccs = predict_ccs_koina(table, im_model)
            (ccs = ccs, inv_ion_mobility = ccs_to_inv_ion_mobility.(ccs, charges, mzs))
        end
    end
end
