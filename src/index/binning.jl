# The BAI bin of the 0-based, half-open region `beg:(stop - 1)`, see the SAM specification,
# section 5.3. The region must not be empty, i.e. `stop > beg`. Unmapped records with no
# position, which the specification bins as `reg2bin(-1, 0)`, have bin 4680.
# Positions beyond the range of BAI (2^29) give bins that don't fit in 16 bits,
# which are truncated, like htslib does.
function reg2bin(beg::T, stop::T)::UInt16 where {T <: Unsigned}
    stop -= one(T)
    # Truncating the terms before adding them gives the same result as truncating the sum
    return if beg >> 14 == stop >> 14
        (div((1 << 15) - 1, 7) % UInt16) + ((beg >> 14) % UInt16)
    elseif beg >> 17 == stop >> 17
        (div((1 << 12) - 1, 7) % UInt16) + ((beg >> 17) % UInt16)
    elseif beg >> 20 == stop >> 20
        (div((1 << 9) - 1, 7) % UInt16) + ((beg >> 20) % UInt16)
    elseif beg >> 23 == stop >> 23
        (div((1 << 6) - 1, 7) % UInt16) + ((beg >> 23) % UInt16)
    elseif beg >> 26 == stop >> 26
        (div((1 << 3) - 1, 7) % UInt16) + ((beg >> 26) % UInt16)
    else
        0x0000
    end
end

function reg2bins!(bins::Vector{UInt16}, span::UnitRange{Int32})
    (start, stop) = (first(span) - Int32(1), last(span) - Int32(1))
    # @assert start in Int32(1):Int32(2^29 - 1)
    # @assert stop in start:(Int32(2^29 - 1))

    # If start is zero, the read is unmapped, and so the range
    # must be 0:0 exactly
    # @assert !iszero(start) || iszero(stop)

    # TODO: Check the 0,0 case
    idxs = (1, 9, 73, 585, 4681)
    shifts = (26, 23, 20, 17, 14)

    ranges = map(1:5) do i
        idx = @inbounds(idxs[i]) % UInt16
        shift = @inbounds shifts[i] & 63
        (idx + (start >> shift) % UInt16):(idx + (stop >> shift) % UInt16)
    end

    resize!(bins, sum(length, ranges; init = 0) + 1)

    @inbounds bins[1] = 0

    i = 1
    for range in ranges, k in range
        i += 1
        @inbounds bins[i] = k % UInt16
    end

    return bins
end
