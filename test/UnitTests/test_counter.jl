# ©2026 Washington University
#
# This file is part of Pioneer.jl and is licensed under the
# Washington University non-commercial research license.
# See the LICENSE file in the project root for full terms.

# Unit tests for Counter (and related bitmask filters: CountFilter, LUTFilter,
# PatternAccumulator).
#
# Counter is the array-backed sparse counter used in fragment index search
# (searchFragmentIndexPartitionMajorHinted) and in the fused-path scratch
# buffers (FragIndexScratch). or! accumulates bitmask scores; emit_candidates! reads them and
# clears the counter in one pass.
#
# These tests are extracted from the former test_arraydict_counter.jl —
# the ArrayDict portion was deleted alongside the classic search path
# (replaced by AbstractPrecursorMap). Counter remains alive and load-bearing.
#
# Run: julia --project=. test/UnitTests/test_counter.jl

if !@isdefined(Pioneer)
    using Test
    using Pioneer
end

# ═══════════════════════════════════════════════════════════════════════════════
# Counter
# ═══════════════════════════════════════════════════════════════════════════════
#
# Branch map (Counter.jl):
#   constructor           — size=1                                   [test 1]

@testset "Counter" begin

    # ── Test 1: Constructor ──────────────────────────────────────────────
    @testset "constructor" begin
        c = Pioneer.Counter(UInt32, UInt8, 10)
        @test c.size == 1   # 1-indexed: next insertion slot
        @test length(c.ids) == 10
        @test length(c.counts) == 10
        @test all(c.ids .== 0)
        @test all(c.counts .== 0)
    end

    # ── Test 1b: Constructor with UInt16 keys (partitioned index path) ───
    @testset "constructor UInt16 keys" begin
        c = Pioneer.Counter(UInt16, UInt8, 100)
        @test c.size == 1
        @test length(c.ids) == 100
        Pioneer.or!(c, UInt16(50), UInt8(3))
        @test c.counts[50] == UInt8(3)
        @test c.size == 2
    end

end

# Per-thread mass windows outlive individual scans, partitions and files.
@testset "FragIndexScratch mass-window capacity and reuse" begin
    scratch = Pioneer.FragIndexScratch(2)
    @test length(scratch.mz_low_bufs) == length(scratch.mz_high_bufs) == 2
    @test all(isempty, scratch.mz_low_bufs)
    @test all(isempty, scratch.mz_high_bufs)
    @test scratch.mz_low_bufs[1] !== scratch.mz_low_bufs[2]
    @test scratch.mz_high_bufs[1] !== scratch.mz_high_bufs[2]
    @test scratch.mz_low_bufs[1] !== scratch.mz_high_bufs[1]

    # Existing callers can omit the new optional keyword.
    @test Pioneer.prepare!(scratch; n_threads=2, est_per_thread=4,
        counter_size=8, int_buf_size=5) === scratch
    @test all(isempty, scratch.mz_low_bufs)
    @test all(isempty, scratch.mz_high_bufs)
    low_buffers = copy(scratch.mz_low_bufs)
    high_buffers = copy(scratch.mz_high_bufs)
    old_counters = copy(scratch.counters)

    Pioneer.prepare!(scratch; n_threads=2, est_per_thread=4,
        counter_size=8, int_buf_size=5, mz_buf_size=6)
    for tid in 1:2
        @test length(scratch.mz_low_bufs[tid]) >= 6
        @test length(scratch.mz_high_bufs[tid]) >= 6
        @test scratch.mz_low_bufs[tid] === low_buffers[tid]
        @test scratch.mz_high_bufs[tid] === high_buffers[tid]
        fill!(scratch.mz_low_bufs[tid], Float32(tid))
        fill!(scratch.mz_high_bufs[tid], Float32(tid + 10))
    end

    # A smaller scan reuses capacity and preserves independent thread contents.
    Pioneer.prepare!(scratch; n_threads=2, est_per_thread=2,
        counter_size=4, int_buf_size=2, mz_buf_size=3)
    for tid in 1:2
        @test scratch.mz_low_bufs[tid] == fill(Float32(tid), 6)
        @test scratch.mz_high_bufs[tid] == fill(Float32(tid + 10), 6)
        @test scratch.counters[tid] === old_counters[tid]
    end

    # Larger later scans grow each existing vector without losing its prefix.
    Pioneer.prepare!(scratch; n_threads=2, est_per_thread=9,
        counter_size=12, int_buf_size=10, mz_buf_size=13)
    for tid in 1:2
        @test scratch.mz_low_bufs[tid] === low_buffers[tid]
        @test scratch.mz_high_bufs[tid] === high_buffers[tid]
        @test length(scratch.mz_low_bufs[tid]) >= 13
        @test length(scratch.mz_high_bufs[tid]) >= 13
        @test scratch.mz_low_bufs[tid][1:6] == fill(Float32(tid), 6)
        @test scratch.mz_high_bufs[tid][1:6] == fill(Float32(tid + 10), 6)
        @test scratch.counters[tid] !== old_counters[tid]
        @test all(iszero, scratch.counters[tid].counts)
    end
end

# ═══════════════════════════════════════════════════════════════════════════════
# Counter — or! (bitmask fragment index scoring)
# ═══════════════════════════════════════════════════════════════════════════════
#
# or! OR's bitmasks so each bit tracks whether a specific fragment rank was matched.
#
# Branch map:
#   or! first encounter   — counts[id]==0, size incremented          [test 1]
#   or! repeat encounter  — counts[id]>0, size NOT incremented       [test 2]
#   or! accumulates via OR, not addition                             [test 3]
#   or! idempotent for same bit                                      [test 4]
#   or! multiple IDs don't interfere                                 [test 5]
#   or! + emit_candidates! round-trip (both emit strategies)         [test 6]
#   bitmask scoring: rank → bit position mapping                     [test 7]
#   bitmask scoring: count_ones threshold check                      [test 8]

@testset "Counter or! (bitmask)" begin

    # ── Test 1: or! first encounter — size increments ────────────────────
    @testset "or! first encounter" begin
        c = Pioneer.Counter(UInt16, UInt8, 100)
        Pioneer.or!(c, UInt16(5), UInt8(0x01))
        @test c.counts[5] == UInt8(0x01)
        @test c.size == 2  # incremented from 1→2
        @test c.ids[1] == UInt16(5)
    end

    # ── Test 2: or! repeat encounter — size does NOT increment ───────────
    @testset "or! repeat encounter" begin
        c = Pioneer.Counter(UInt16, UInt8, 100)
        Pioneer.or!(c, UInt16(5), UInt8(0x01))
        @test c.size == 2
        Pioneer.or!(c, UInt16(5), UInt8(0x02))
        @test c.size == 2  # NOT incremented (repeat)
        @test c.counts[5] == UInt8(0x03)  # 0x01 | 0x02
    end

    # ── Test 3: or! accumulates via OR, not addition ─────────────────────
    @testset "or! uses bitwise OR" begin
        c = Pioneer.Counter(UInt16, UInt8, 100)
        # OR'ing the same mask twice should be idempotent
        Pioneer.or!(c, UInt16(1), UInt8(0x04))
        Pioneer.or!(c, UInt16(1), UInt8(0x04))
        @test c.counts[1] == UInt8(0x04)  # NOT 0x08
    end

    # ── Test 4: or! builds up bitmask from individual rank bits ──────────
    @testset "or! builds bitmask from ranks" begin
        c = Pioneer.Counter(UInt16, UInt8, 100)
        # Simulate fragment matching: each fragment rank sets one bit
        # Rank 1 → bit 0 (0x01), rank 2 → bit 1 (0x02), etc.
        Pioneer.or!(c, UInt16(1), UInt8(0x01))  # rank 1
        Pioneer.or!(c, UInt16(1), UInt8(0x04))  # rank 3
        Pioneer.or!(c, UInt16(1), UInt8(0x10))  # rank 5
        @test c.counts[1] == UInt8(0x15)  # 0b00010101 = ranks 1,3,5
        @test count_ones(c.counts[1]) == 3
        @test c.size == 2  # still just 1 unique ID
    end

    # ── Test 5: multiple IDs don't interfere ─────────────────────────────
    @testset "or! multiple IDs independent" begin
        c = Pioneer.Counter(UInt16, UInt8, 100)
        Pioneer.or!(c, UInt16(1), UInt8(0x0F))  # ID 1: bits 0-3
        Pioneer.or!(c, UInt16(2), UInt8(0xF0))  # ID 2: bits 4-7
        Pioneer.or!(c, UInt16(3), UInt8(0xFF))  # ID 3: all bits
        @test c.counts[1] == UInt8(0x0F)
        @test c.counts[2] == UInt8(0xF0)
        @test c.counts[3] == UInt8(0xFF)
        @test c.size == 4  # 3 unique IDs + 1
    end

    # ── Test 6: or! + emit_candidates! round-trip ────────────────────────
    # emit_candidates! is what clears the counter between scans, for both emit strategies.
    @testset "or! emit round-trip" begin
        l2g = UInt32.(1:100)
        fill_counter!(c) = (Pioneer.or!(c, UInt16(10), UInt8(0xFF)); Pioneer.or!(c, UInt16(20), UInt8(0x55)))
        emit(strategy, c, si, pid) = Pioneer.emit_candidates!(strategy, c, l2g, 1, 0.0f0, 0.0f0, 0.0f0, 1.0f0,
                                                              fill(0.5f0, 100), 1, si, pid, 0)

        c = Pioneer.Counter(UInt16, UInt8, 100)
        fill_counter!(c)
        @test c.size == 3
        si = zeros(Int32, 4); pid = zeros(UInt32, 4)
        wp = emit(Pioneer.EmitToBuffer(Pioneer.CountFilter(UInt8(5)), nothing), c, si, pid)
        @test wp == 1 && pid[1] == UInt32(10)             # 0x55 has 4 bits and is filtered
        @test c.size == 1 && c.counts[10] == 0x00 && c.counts[20] == 0x00

        # Reuse after emit
        Pioneer.or!(c, UInt16(10), UInt8(0x01))
        @test c.counts[10] == 0x01
        @test c.size == 2

        c = Pioneer.Counter(UInt16, UInt8, 100)
        fill_counter!(c)
        acc = Pioneer.PatternAccumulator(1, falses(100))
        emit(Pioneer.EmitToAccumulator(acc, zeros(Float32, 100), 1.0f0), c, si, pid)
        @test acc.thread_tc[1][0xFF + 1] == 1 && acc.thread_tc[1][0x55 + 1] == 1
        @test c.size == 1 && c.counts[10] == 0x00 && c.counts[20] == 0x00
    end

    # ── Test 7: bitmask scoring — rank to bit position mapping ───────────
    @testset "rank to bitmask mapping" begin
        # Verify the UInt8(1) << UInt8(rank-1) mapping used in build_poin_lib.jl
        for rank in 1:8
            mask = UInt8(1) << UInt8(rank - 1)
            @test count_ones(mask) == 1
            @test mask == UInt8(2^(rank - 1))
            # Verify the correct bit is set
            @test (mask >> (rank - 1)) & UInt8(1) == UInt8(1)
            # Verify no other bits are set
            for other_rank in 1:8
                if other_rank != rank
                    @test (mask >> (other_rank - 1)) & UInt8(1) == UInt8(0)
                end
            end
        end
    end

    # ── Test 8: count_ones threshold check ───────────────────────────────
    @testset "count_ones threshold" begin
        # Simulate the threshold check from search.jl:
        # count_ones(score) < min_score && continue

        # 3of8 (min_score=3): need at least 3 bits set
        @test count_ones(UInt8(0b00000111)) == 3  # passes
        @test count_ones(UInt8(0b00000011)) == 2  # fails
        @test count_ones(UInt8(0b10100001)) == 3  # passes (non-contiguous)
        @test count_ones(UInt8(0b11111111)) == 8  # passes

        # 7of8 for parameter tuning (min_score=7)
        @test count_ones(UInt8(0b11111110)) == 7  # passes
        @test count_ones(UInt8(0b11111100)) == 6  # fails
        @test count_ones(UInt8(0b11111111)) == 8  # passes

        # Edge cases
        @test count_ones(UInt8(0)) == 0
        @test count_ones(UInt8(0xFF)) == 8
    end

    # ── Test 10: Full bitmask search simulation ──────────────────────────
    @testset "full bitmask search simulation" begin
        # Simulate one scan of fragment index search with bitmask scoring.
        # 3 precursors, each with some fragments matching.
        c = Pioneer.Counter(UInt16, UInt8, 100)

        # Precursor 1: fragments at ranks 1,2,3,5 matched → 0b00010111
        Pioneer.or!(c, UInt16(1), UInt8(1) << UInt8(0))  # rank 1
        Pioneer.or!(c, UInt16(1), UInt8(1) << UInt8(1))  # rank 2
        Pioneer.or!(c, UInt16(1), UInt8(1) << UInt8(2))  # rank 3
        Pioneer.or!(c, UInt16(1), UInt8(1) << UInt8(4))  # rank 5

        # Precursor 2: fragments at ranks 1,4 matched → 0b00001001
        Pioneer.or!(c, UInt16(2), UInt8(1) << UInt8(0))  # rank 1
        Pioneer.or!(c, UInt16(2), UInt8(1) << UInt8(3))  # rank 4

        # Precursor 3: all 8 ranks matched → 0xFF
        for rank in 1:8
            Pioneer.or!(c, UInt16(3), UInt8(1) << UInt8(rank - 1))
        end

        @test c.size == 4  # 3 unique + 1

        # Verify bitmask patterns
        @test c.counts[1] == UInt8(0b00010111)
        @test c.counts[2] == UInt8(0b00001001)
        @test c.counts[3] == UInt8(0xFF)

        # Verify count_ones matches expected fragment counts
        @test count_ones(c.counts[1]) == 4
        @test count_ones(c.counts[2]) == 2
        @test count_ones(c.counts[3]) == 8

        # Apply threshold: min_score=3 (at least 3 fragments matched)
        min_score = UInt8(3)
        passing = UInt16[]
        for i in 1:(c.size - 1)
            lid = c.ids[i]
            score = c.counts[lid]
            count_ones(score) >= min_score && push!(passing, lid)
        end
        @test Set(passing) == Set([UInt16(1), UInt16(3)])  # prec 2 fails (only 2 bits)
        @test UInt16(2) ∉ passing
    end

    # ── Test 15: passes_filter dispatch ──────────────────────────────────
    @testset "passes_filter dispatch" begin
        cf = Pioneer.CountFilter(UInt8(3))
        @test Pioneer.passes_filter(cf, UInt8(0x07)) == true   # 3 bits
        @test Pioneer.passes_filter(cf, UInt8(0x03)) == false  # 2 bits
        @test Pioneer.passes_filter(cf, UInt8(0xFF)) == true   # 8 bits

        table = fill(false, 256)
        table[0xFF + 1] = true  # only all-8 passes
        lf = Pioneer.LUTFilter(table)
        @test Pioneer.passes_filter(lf, UInt8(0xFF)) == true
        @test Pioneer.passes_filter(lf, UInt8(0x07)) == false
        @test Pioneer.passes_filter(lf, UInt8(0x00)) == false
    end

    # ── Test 16: regression — emit must clear ALL entries, not just the passing ones ──
    @testset "emit clears stale entries of filtered IDs" begin
        c = Pioneer.Counter(UInt16, UInt8, 20)

        # Scan 1: IDs 5, 3, 8 — only ID 3 passes (8 bits)
        Pioneer.or!(c, UInt16(5), UInt8(0x01))   # 1 bit
        Pioneer.or!(c, UInt16(3), UInt8(0xFF))   # 8 bits
        Pioneer.or!(c, UInt16(8), UInt8(0x03))   # 2 bits
        @test c.size == 4

        si = zeros(Int32, 4); pid = zeros(UInt32, 4)
        wp = Pioneer.emit_candidates!(Pioneer.EmitToBuffer(Pioneer.CountFilter(UInt8(3)), nothing), c, UInt32.(1:20), 1,
                                      0.0f0, 0.0f0, 0.0f0, 0.0f0, Float32[], 1, si, pid, 0)
        @test wp == 1 && pid[1] == UInt32(3)

        # Scan 2: only ID 7 gets scored
        Pioneer.or!(c, UInt16(7), UInt8(0x0F))  # 4 bits
        @test c.size == 2  # just ID 7

        # CRITICAL: stale counts from scan 1 must be zero
        @test c.counts[5] == 0x00
        @test c.counts[3] == 0x00
        @test c.counts[8] == 0x00
        @test c.counts[7] == UInt8(0x0F)  # current scan's entry
    end

    # ── Test 17: LUTFilter 256-bit bitset ───────────────────────────────
    @testset "LUTFilter bitset construction" begin
        # From Vector{Bool}
        v = Bool[count_ones(UInt8(i)) >= 3 for i in 0:255]
        lf = Pioneer.LUTFilter(v)
        @test lf.bits isa NTuple{4, UInt64}
        @test Pioneer.passes_filter(lf, UInt8(0x07)) == true   # 3 bits
        @test Pioneer.passes_filter(lf, UInt8(0x03)) == false  # 2 bits
        @test Pioneer.passes_filter(lf, UInt8(0xFF)) == true   # 8 bits
        @test Pioneer.passes_filter(lf, UInt8(0x00)) == false  # 0 bits

        # Exhaustive check: every pattern matches the original Bool vector
        for i in 0:255
            @test Pioneer.passes_filter(lf, UInt8(i)) == v[i + 1]
        end

        # Wrong length should error
        @test_throws ErrorException Pioneer.LUTFilter(Bool[true, false])
    end

    # ── Test 18: PatternAccumulator ─────────────────────────────────────
    @testset "PatternAccumulator" begin
        is_decoy = Bool[false, true, false, true, false]  # 5 precursors
        acc = Pioneer.PatternAccumulator(2, is_decoy; min_score=UInt8(2))
        @test length(acc.thread_tc) == 2
        @test length(acc.thread_dc) == 2
        @test acc.min_score == UInt8(2)

        # Accumulate: target prec 1 with score 0x07, decoy prec 2 with score 0x03
        Pioneer.accumulate!(acc, 1, UInt32(1), UInt8(0x07))
        Pioneer.accumulate!(acc, 1, UInt32(2), UInt8(0x03))
        Pioneer.accumulate!(acc, 2, UInt32(3), UInt8(0xFF))
        Pioneer.accumulate!(acc, 2, UInt32(4), UInt8(0x0F))

        # Thread 1: prec 1 (target, score 7+1=8) → tc[8], prec 2 (decoy, score 3+1=4) → dc[4]
        @test acc.thread_tc[1][Int(0x07) + 1] == 1
        @test acc.thread_dc[1][Int(0x03) + 1] == 1
        # Thread 2: prec 3 (target, score 0xFF+1=256) → tc[256], prec 4 (decoy, score 0x0F+1=16) → dc[16]
        @test acc.thread_tc[2][Int(0xFF) + 1] == 1
        @test acc.thread_dc[2][Int(0x0F) + 1] == 1

        # Merge
        tc, dc = Pioneer.merge_accumulator(acc)
        @test length(tc) == 256
        @test tc[Int(0x07) + 1] == 1
        @test tc[Int(0xFF) + 1] == 1
        @test dc[Int(0x03) + 1] == 1
        @test dc[Int(0x0F) + 1] == 1
        @test sum(tc) == 2  # 2 target hits
        @test sum(dc) == 2  # 2 decoy hits
    end
end
