# ©2026 Washington University
#
# This file is part of Pioneer.jl and is licensed under the
# Washington University non-commercial research license.
# See the LICENSE file in the project root for full terms.

# ── Fragment index bin types (shared by partitioned index and Arrow I/O) ──────

abstract type FragmentIndexBin{T<:AbstractFloat} end

getLow(fb::FragmentIndexBin{T}) where {T<:AbstractFloat} = fb.lb
getHigh(fb::FragmentIndexBin{T}) where {T<:AbstractFloat} = fb.ub
getSubBinRange(fb::FragmentIndexBin{T}) where {T<:AbstractFloat} = fb.first_bin:fb.last_bin

"""
    FragIndexBin{T}

A bin in the fragment index with m/z bounds and a range of sub-bins (fragment IDs).
Used as RT bins and fragment m/z bins in the partitioned index.
"""
struct FragIndexBin{T<:AbstractFloat} <: FragmentIndexBin{T}
    lb::T
    ub::T
    first_bin::UInt32
    last_bin::UInt32
end
ArrowTypes.arrowname(::Type{FragIndexBin{Float32}}) = :FragIndexBin
ArrowTypes.JuliaType(::Val{:FragIndexBin}) = FragIndexBin

"""
    IndexFragment{T}

A fragment in the non-partitioned index with global precursor ID.
Used during index building and by the Arrow serialization layer.
"""
struct IndexFragment{T<:AbstractFloat} <: LibraryFragmentIon{T}
    prec_id::UInt32
    prec_mz::T
    score::UInt8
    charge::UInt8
end
ArrowTypes.arrowname(::Type{IndexFragment{Float32}}) = :IndexFragment
ArrowTypes.JuliaType(::Val{:IndexFragment}) = IndexFragment

getScore(ind_frag::IndexFragment{T}) where {T<:AbstractFloat} = ind_frag.score

# ── Fragment bins ─────────────────────────────────────────────────────────────

"""
    PackedFragBin{T}

One fragment m/z bin's lower edge and the index of its first fragment. Bins are contiguous in the
partition's fragment vector, so a bin's last fragment is the next bin's `first_frag - 1`.
"""
struct PackedFragBin{T<:AbstractFloat}
    low::T
    first_frag::UInt32
end

"""
    PackedFragBins{T}

A partition's fragment m/z bins. `highs` is its own array (padded with 7 `Inf`) for the SIMD "find first
≥ threshold" scan. `bins[i]` holds what a matched bin needs next, its lower edge and fragment range, in
one 8-byte record; `bins[n + 1]` is a sentinel (`low = Inf`, `first_frag = n_fragments + 1`) that closes
the last bin's range. Against four parallel arrays this is one cache line per matched bin instead of
three, and 12 bytes per bin instead of 16: the fragment-index search ran ~10% faster on Astral and
diaPASEF files with identical candidates (measured 2026-12-01).
"""
struct PackedFragBins{T<:AbstractFloat}
    highs::Vector{T}
    bins::Vector{PackedFragBin{T}}
end
PackedFragBins{T}() where {T<:AbstractFloat} = PackedFragBins{T}(T[], [PackedFragBin{T}(T(Inf), UInt32(1))])

@inline Base.length(s::PackedFragBins) = length(s.bins) - 1
@inline Base.isempty(s::PackedFragBins) = length(s.bins) <= 1

# ── Local-ID fragment type for partitioned index ─────────────────────────────

const MAX_LOCAL_PRECS = 65535  # UInt16 max

# Two index variants that differ only in the width of the partition-local precursor ID:
#   UInt16: LocalFragment / PackedPartition / PackedFragmentIndex (partitions split at 65,535 precursors)
#   UInt32: LocalFragment32 / PackedPartition32 / PackedFragmentIndex32 (no practical split limit)
# The search is written against the abstract supertypes and the Counter's ID type, so each variant compiles to its
# own specialized code. Libraries built before the packed bin layout hold the legacy types at the end of this file.
abstract type AbstractLocalFragment end
abstract type AbstractLocalPartition{T<:AbstractFloat} end
abstract type AbstractLocalPartitionedFragmentIndex{T<:AbstractFloat} end

"""
    LocalFragment

Ultra-compact fragment using partition-local UInt16 precursor IDs.
4 bytes total (UInt16 local_id + UInt8 score + 1 byte padding).
vs IndexFragment{Float32}: 12 bytes.

Requires a per-partition `local_to_global::Vector{UInt32}` to map back
to global precursor IDs after scoring.
"""
struct LocalFragment <: AbstractLocalFragment
    local_id::UInt16
    score::UInt8
end

getPrecID(f::LocalFragment) = f.local_id
getScore(f::LocalFragment) = f.score

"""
    LocalFragment32

`LocalFragment` with a UInt32 partition-local precursor ID (8 bytes with padding), for partitions of more than
65,535 precursors.
"""
struct LocalFragment32 <: AbstractLocalFragment
    local_id::UInt32
    score::UInt8
end

getPrecID(f::LocalFragment32) = f.local_id
getScore(f::LocalFragment32) = f.score

"Partition-local precursor ID type of a fragment type."
local_id_type(::Type{LocalFragment}) = UInt16
local_id_type(::Type{LocalFragment32}) = UInt32
"Largest number of precursors a partition may hold with local IDs of type `I` (Counter slot 0 is unused)."
max_local_precs(::Type{UInt16}) = MAX_LOCAL_PRECS
max_local_precs(::Type{UInt32}) = Int(typemax(UInt32)) - 1
"Fragment type for local IDs of type `I`."
local_fragment_type(::Type{UInt16}) = LocalFragment
local_fragment_type(::Type{UInt32}) = LocalFragment32

"""
    PackedPartition{T}

A single partition's index using LocalFragment with partition-local UInt16 IDs.
Includes `local_to_global` mapping to recover global UInt32 precursor IDs.
"""
struct PackedPartition{T<:AbstractFloat} <: AbstractLocalPartition{T}
    fragment_bins::PackedFragBins{T}
    rt_bins::Vector{FragIndexBin{T}}
    fragments::Vector{LocalFragment}
    local_to_global::Vector{UInt32}  # local_id → global prec_id
    n_local_precs::UInt16
    skip_hints::Vector{UInt16}  # per-frag-bin: bins to +5 Da in getLow
end

"""
    PackedPartition32{T}

`PackedPartition` with `LocalFragment32` fragments and a UInt32 precursor count.
"""
struct PackedPartition32{T<:AbstractFloat} <: AbstractLocalPartition{T}
    fragment_bins::PackedFragBins{T}
    rt_bins::Vector{FragIndexBin{T}}
    fragments::Vector{LocalFragment32}
    local_to_global::Vector{UInt32}  # local_id → global prec_id
    n_local_precs::UInt32
    skip_hints::Vector{UInt16}  # per-frag-bin: bins to +5 Da in getLow
end

getFragBins(lp::AbstractLocalPartition) = lp.fragment_bins
getRTBins(lp::AbstractLocalPartition) = lp.rt_bins
getFragments(lp::AbstractLocalPartition) = lp.fragments
getSkipHints(lp::AbstractLocalPartition) = lp.skip_hints

"Partition type for local IDs of type `I`."
local_partition_type(::Type{UInt16}) = PackedPartition
local_partition_type(::Type{UInt32}) = PackedPartition32

"""
    PackedFragmentIndex{T}

Partitioned index using LocalFragment (UInt16 local IDs) for maximum cache
efficiency. Each partition has ≤ 65535 unique precursors.

The search loop uses a small LocalCounter{UInt16, UInt8} (~65K slots) that fits
in L1/L2 cache, then translates results back to global UInt32 IDs.
"""
struct PackedFragmentIndex{T<:AbstractFloat} <: AbstractLocalPartitionedFragmentIndex{T}
    partitions::Vector{PackedPartition{T}}
    partition_bounds::Vector{Tuple{T, T}}  # (prec_mz_min, prec_mz_max) per partition
    n_partitions::Int
end

"""
    PackedFragmentIndex32{T}

`PackedFragmentIndex` of `PackedPartition32`s (UInt32 local IDs): partitions are not split at 65,535
precursors, so they keep the nominal `partition_width`. The search counter grows to the largest partition.
"""
struct PackedFragmentIndex32{T<:AbstractFloat} <: AbstractLocalPartitionedFragmentIndex{T}
    partitions::Vector{PackedPartition32{T}}
    partition_bounds::Vector{Tuple{T, T}}  # (prec_mz_min, prec_mz_max) per partition
    n_partitions::Int
end

getPartitions(pfi::AbstractLocalPartitionedFragmentIndex) = pfi.partitions
getPartition(pfi::AbstractLocalPartitionedFragmentIndex, k::Int) = pfi.partitions[k]
getNPartitions(pfi::AbstractLocalPartitionedFragmentIndex) = pfi.n_partitions

"Partition-local precursor ID type of an index (UInt16 or UInt32); a compile-time constant for a concrete index type."
local_id_type(::PackedFragmentIndex) = UInt16
local_id_type(::PackedFragmentIndex32) = UInt32
"Index type for local IDs of type `I`."
local_index_type(::Type{UInt16}) = PackedFragmentIndex
local_index_type(::Type{UInt32}) = PackedFragmentIndex32

"""
Find the range of partitions whose prec_mz bounds overlap [query_min, query_max].
Partition bounds are sorted by prec_mz_min, so we use binary search.
"""
@inline function get_partition_range(pfi::AbstractLocalPartitionedFragmentIndex{T}, query_min::T, query_max::T) where {T}
    bounds = pfi.partition_bounds
    n = pfi.n_partitions

    # Find first partition whose prec_mz_max >= query_min
    lo, hi = 1, n
    first_k = n + 1
    @inbounds while lo <= hi
        mid = (lo + hi) >>> 1
        if bounds[mid][2] >= query_min
            first_k = mid
            hi = mid - 1
        else
            lo = mid + 1
        end
    end

    # Find last partition whose prec_mz_min <= query_max
    lo, hi = first_k, n
    last_k = first_k - 1
    @inbounds while lo <= hi
        mid = (lo + hi) >>> 1
        if bounds[mid][1] <= query_max
            last_k = mid
            lo = mid + 1
        else
            hi = mid - 1
        end
    end

    return first_k, last_k
end

# ── SIMD threshold constant ─────────────────────────────────────────────────

const HINT_LINEAR_THRESHOLD = UInt32(128)

# ── Legacy layout: read only ─────────────────────────────────────────────────
#
# Libraries built before the packed bin layout serialized the types below. Their names and fields must not
# change, or those libraries stop loading. Nothing searches them: `packed` converts an index right after it
# is read (loadSpectralLibrary, get_fragment_index!), so they are deliberately outside the abstract types
# the search is written against.

struct SoAFragBins{T<:AbstractFloat}
    lows::Vector{T}
    highs::Vector{T}
    first_bins::Vector{UInt32}
    last_bins::Vector{UInt32}
end

struct LocalPartition{T<:AbstractFloat}
    fragment_bins::SoAFragBins{T}
    rt_bins::Vector{FragIndexBin{T}}
    fragments::Vector{LocalFragment}
    local_to_global::Vector{UInt32}
    n_local_precs::UInt16
    skip_hints::Vector{UInt16}
end

struct LocalPartition32{T<:AbstractFloat}
    fragment_bins::SoAFragBins{T}
    rt_bins::Vector{FragIndexBin{T}}
    fragments::Vector{LocalFragment32}
    local_to_global::Vector{UInt32}
    n_local_precs::UInt32
    skip_hints::Vector{UInt16}
end

struct LocalPartitionedFragmentIndex{T<:AbstractFloat}
    partitions::Vector{LocalPartition{T}}
    partition_bounds::Vector{Tuple{T, T}}
    n_partitions::Int
end

struct LocalPartitionedFragmentIndex32{T<:AbstractFloat}
    partitions::Vector{LocalPartition32{T}}
    partition_bounds::Vector{Tuple{T, T}}
    n_partitions::Int
end

"""
    packed(bins::SoAFragBins, n_fragments) -> PackedFragBins
    packed(partition) -> PackedPartition / PackedPartition32
    packed(index) -> PackedFragmentIndex / PackedFragmentIndex32

The packed layout of a legacy index (an index already packed is returned as is). `highs` is shared, not
copied. The packed layout has no `last_bins`, so it requires what the builder has always produced: each
bin starting right after the previous one ends, from fragment 1 through `n_fragments`. An index that
breaks this is rejected, since it cannot be represented.
"""
function packed(fb::SoAFragBins{T}, n_fragments::Integer) where {T<:AbstractFloat}
    n = length(fb.lows)
    bins = Vector{PackedFragBin{T}}(undef, n + 1)
    next_first = 1
    contiguous = true
    @inbounds for i in 1:n
        contiguous = fb.first_bins[i] == next_first
        contiguous || break
        bins[i] = PackedFragBin{T}(fb.lows[i], fb.first_bins[i])
        next_first = Int(fb.last_bins[i]) + 1
    end
    (contiguous && next_first == n_fragments + 1) ||
        error("This library's fragment index has fragment bins that are not contiguous, which this version " *
              "of Pioneer cannot read. Rebuild the library.")
    bins[n + 1] = PackedFragBin{T}(T(Inf), UInt32(next_first))
    return PackedFragBins{T}(fb.highs, bins)
end
packed(p::LocalPartition{T}) where {T} = PackedPartition{T}(packed(p.fragment_bins, length(p.fragments)),
    p.rt_bins, p.fragments, p.local_to_global, p.n_local_precs, p.skip_hints)
packed(p::LocalPartition32{T}) where {T} = PackedPartition32{T}(packed(p.fragment_bins, length(p.fragments)),
    p.rt_bins, p.fragments, p.local_to_global, p.n_local_precs, p.skip_hints)
packed(pfi::LocalPartitionedFragmentIndex{T}) where {T} =
    PackedFragmentIndex{T}(map(packed, pfi.partitions), pfi.partition_bounds, pfi.n_partitions)
packed(pfi::LocalPartitionedFragmentIndex32{T}) where {T} =
    PackedFragmentIndex32{T}(map(packed, pfi.partitions), pfi.partition_bounds, pfi.n_partitions)
packed(pfi::AbstractLocalPartitionedFragmentIndex) = pfi
