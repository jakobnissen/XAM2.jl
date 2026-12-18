# The ID of the reference named `name` in `refs`, or -1 if `name` is `nothing`,
# i.e. the record has no reference.
function sam_reference_id(refs::References, name::Union{Nothing, AbstractString})::Union{Int32, XAMErrorKind}
    name === nothing && return Int32(-1)
    return @something reference_id(refs, name) XAMErrors.unknown_reference
end

"""
    XAM2.try_copy!(dst::BAMRecord, src::SAMRecord)::Union{BAMRecord, XAMError}
    XAM2.try_copy!(dst::SAMRecord, src::BAMRecord)::Union{SAMRecord, XAMError}

Convert `src` to the format of `dst`, overwriting `dst`, and return `dst`.
`copy!(dst, src)` does the same, but throws the error.

If `src` can't be converted, `dst` is reset to an empty record, and an `XAMError`
is returned. This happens if:
* The CIGAR is malformed, or doesn't match the sequence length, see [`cigar`](@ref).
* The auxiliary data is malformed or contains invalid values.
* The result is too long, e.g. a BAM record longer than 4 GiB.
* When converting to BAM, the reference or next reference of `src` is not present
  in the references of `dst` (`XAMErrors.unknown_reference`).

When converting to BAM, CIGARs with more than 65535 operations are stored in the
`CG` auxiliary tag, replacing any existing `CG` tag. When converting from BAM, a `CG` tag
holding the CIGAR is removed. Like htslib, sequence characters that can't be represented
in BAM, such as `.`, are converted to `N`.
"""
function try_copy! end

function try_copy!(dst::BAMRecord, src::SAMRecord)::Union{BAMRecord, XAMError}
    result = try_copy_kind!(dst, src)
    result isa BAMRecord && return result
    # `dst` may be partially overwritten, breaking its invariants
    reset!(dst)
    return result isa XAMErrorKind ? XAMError(result) : result
end

function try_copy_kind!(dst::BAMRecord, src::SAMRecord)::Union{BAMRecord, XAMError, XAMErrorKind}
    # Check what can fail before modifying `dst`
    ref_id = sam_reference_id(dst.refs, reference_name(src))
    ref_id isa XAMErrorKind && return ref_id
    next_ref_id = if is_rnext_equal(src)
        ref_id
    else
        sam_reference_id(dst.refs, next_reference_name(src))
    end
    next_ref_id isa XAMErrorKind && return next_ref_id
    cig = cigar(src)
    cig isa XAMError && return cig
    # `isvalid` also checks that the auxiliary data is well-formed
    src_aux = aux_data_unchecked(src)
    # Copying invalid auxiliary data throws
    isvalid(src_aux) || return XAMErrors.invalid_aux_data

    seq = seq_view(src)
    l_seq = is_missing(seq) ? 0 : length(seq)
    ref_len = cig === nothing ? 0 : CIGARStrings.ref_length(cig)
    # CIGARs with more than 65535 operations are stored in the CG tag. The CIGAR field
    # holds the placeholder `kSmN`, where k is the sequence length, and m the reference
    # length of the alignment, like htslib does. Each must fit in 28 bits.
    cigar_in_aux = cig !== nothing && length(cig) > typemax(UInt16)
    if cigar_in_aux && max(l_seq, ref_len) > 0x0fff_ffff
        return XAMErrors.record_too_long
    end
    n_cigar_op = if cig === nothing
        0
    elseif cigar_in_aux
        2
    else
        length(cig)
    end

    # Fixed-length fields. Positions are 0 if missing in SAM, -1 in BAM.
    dst.refID = ref_id
    dst.next_refID = next_ref_id
    dst.pos = (src.pos - 0x01) % Int32
    dst.next_pos = (src.pnext - 0x01) % Int32
    dst.mapq = src.mapq
    dst.flags = src.flags
    dst.tlen = src.tlen
    dst.n_cigar_op = n_cigar_op % UInt16
    dst.l_seq = l_seq % UInt32

    # Variable-length fields, except auxiliary data
    l_read_name = (src.qname_len % Int) + 1
    n_seq_bytes = cld(l_seq, 2)
    data = resize!(dst.data, l_read_name + 4 * n_cigar_op + n_seq_bytes + l_seq)
    mem = MemoryView(data)

    # Read name. A missing name is `*` in both SAM and BAM.
    copyto!(mem, @inbounds ImmutableMemoryView(src.data)[1:(src.qname_len % Int)])
    mem[l_read_name] = 0x00
    dst.l_read_name = l_read_name % UInt8
    offset = l_read_name

    # CIGAR
    if cigar_in_aux
        inbounds_store_le!(mem, offset + 1, ((l_seq % UInt32) << 4) | 0x04) # S
        inbounds_store_le!(mem, offset + 5, ((ref_len % UInt32) << 4) | 0x03) # N
    elseif cig !== nothing
        CIGARStrings.encode!(mem[(offset + 1):(offset + 4 * n_cigar_op)], BAMCIGAR, cig)
    end
    offset += 4 * n_cigar_op

    # Sequence and quality
    if l_seq > 0
        bamseq!(mem[(offset + 1):(offset + n_seq_bytes)], seq)
        offset += n_seq_bytes
        qual = quality_scores(src)
        if qual === nothing
            # Missing quality is encoded as all 0xff in BAM
            fill!(mem[(offset + 1):(offset + l_seq)], 0xff)
        else
            # Invariant: QUAL has the same length as SEQ
            copyto!(mem, offset + 1, qual, 1, l_seq)
        end
    end

    # Auxiliary data
    dst_aux = XAMAuxData.BAM.Auxiliary(data, length(data) + 1)
    # A valid SAM integer may still be outside BAM's representable range.
    try
        copy!(dst_aux, src_aux)
    catch err
        err isa XAMAuxData.AuxException || rethrow()
        return XAMErrors.invalid_aux_data
    end
    if cigar_in_aux
        cig = something(cig)
        delete!(dst_aux, "CG")
        # CG:B:I array of the CIGAR's BAM encoding
        CIGARStrings.encode!(append_cg_header!(data, length(cig)), BAMCIGAR, cig)
    end

    # Maintain the invariant that the block size fits in a UInt32
    length(data) > typemax(UInt32) - BAM_FIXED_BYTES && return XAMErrors.record_too_long
    return dst
end

function Base.copy!(dst::BAMRecord, src::SAMRecord)
    result = try_copy!(dst, src)
    result isa XAMError && throw(result)
    return result
end

function append_number_field!(
        data::Vector{UInt8},
        n::Unsigned,
        max_digits::Int
    )::Int
    old_len = length(data)
    resize!(data, old_len + max_digits + 1)
    n = inbounds_write_base10!(@inbounds(MemoryView(data)[(old_len + 1):end]), n)
    resize!(data, old_len + n + 1)
    @inbounds data[end] = UInt8('\t')
    return old_len + n + 1
end

min_string(::Int64) = "-9223372036854775808"
min_string(::Int32) = "-2147483648"

function append_number_field!(
        data::Vector{UInt8},
        n::Union{Int32, Int64},
        max_digits::Int
    )::Int
    if n == typemin(n)
        s = min_string(typemin(n))
        append!(data, codeunits(s))
        push!(data, UInt8('\t'))
        return length(data)
    else
        if n < zero(n)
            push!(data, UInt8('-'))
        end
        return append_number_field!(data, unsigned(abs(n)), max_digits) + (n < zero(n))
    end
end

function append_optional_string_field!(data::Vector{UInt8}, field::Union{Nothing, AbstractString})::Int
    cu = if field === nothing
        push!(data, UInt8('*'))
        1
    else
        append!(data, codeunits(field))
        ncodeunits(field)
    end
    push!(data, UInt8('\t'))
    return cu + 1
end

function try_copy!(dst::SAMRecord, src::BAMRecord)::Union{SAMRecord, XAMError}
    result = try_copy_kind!(dst, src)
    result isa SAMRecord && return result
    # `dst` may be partially overwritten, breaking its invariants
    reset!(dst)
    return result isa XAMErrorKind ? XAMError(result) : result
end

function Base.copy!(dst::SAMRecord, src::BAMRecord)
    result = try_copy!(dst, src)
    result isa XAMError && throw(result)
    return result
end

# Check if `cig`, the CIGAR of `record`, was loaded from the CG tag (see `load_aux_cigar`),
# as opposed to the CIGAR field.
function is_cigar_from_aux(record::BAMRecord, cig::BAMCIGAR)::Bool
    mem = MemoryView(cig)
    return GC.@preserve mem record begin
        pointer(mem) != pointer(record.data, cigar_offset(record) + 1)
    end
end

function try_copy_kind!(dst::SAMRecord, src::BAMRecord)::Union{SAMRecord, XAMError, XAMErrorKind}
    # Check what can fail before modifying `dst`
    cig = cigar(src)
    cig isa XAMError && return cig
    # `isvalid` also checks that the auxiliary data is well-formed
    src_aux = aux_data_unchecked(src)
    # Copying invalid auxiliary data throws
    isvalid(src_aux) || return XAMErrors.invalid_aux_data

    data = dst.data
    empty!(data)

    # QNAME
    n = append_optional_string_field!(data, query_name(src))
    dst.qname_len = (n % UInt8) - 0x01

    # FLAG
    append_number_field!(data, src.flags.x, 5)
    dst.flags = src.flags

    # RNAME
    rname_start = (length(data) + 1) % UInt32
    rname_len_p1 = append_optional_string_field!(data, reference_name(src))
    # The length includes the tab
    dst.rname_span = (rname_start, (rname_start + rname_len_p1 - 2) % UInt32)

    # POS. Invariant: src.pos is in BAM_POSITIONS, so this fits in SAM's POS
    dst.pos = src.pos + UInt32(1)
    append_number_field!(data, dst.pos, 10)

    # MAPQ
    append_number_field!(data, src.mapq, 10)
    dst.mapq = src.mapq

    # CIGAR
    dst.cigar_offset = length(data) % UInt32
    if cig === nothing
        push!(data, UInt8('*'))
    else
        CIGARStrings.encode_append!(data, CIGAR, cig)
    end
    push!(data, UInt8('\t'))

    # RNEXT
    if src.refID ≥ 0 && src.refID == src.next_refID
        # If RNAME and RNEXT is the same, we write it as `=`
        idx = (length(data) + 1) % UInt32
        dst.rnext_span = (idx, idx)
        push!(data, UInt8('='))
        push!(data, UInt8('\t'))
    else
        rnext_start = (length(data) + 1) % UInt32
        rnext_name_len_p1 = append_optional_string_field!(data, next_reference_name(src))
        dst.rnext_span = (rnext_start, (rnext_start + rnext_name_len_p1 - 2) % UInt32)
    end

    # PNEXT. Invariant: src.next_pos is in BAM_POSITIONS, so this fits in SAM's PNEXT
    dst.pnext = src.next_pos + UInt32(1)
    append_number_field!(data, dst.pnext, 10)

    # TLEN
    dst.tlen = src.tlen
    append_number_field!(data, src.tlen, 10)

    # SEQ
    dst.seq_offset = length(data) % UInt32
    append_optional_string_field!(data, sequence(src))

    # QUAL
    dst.qual_offset = length(data) % UInt32
    qual = quality_string(src)
    if qual === nothing
        push!(data, UInt8('*'))
    else
        # `append!` would push each byte
        old_len = length(data)
        resize!(data, old_len + ncodeunits(qual))
        copyto!(data, old_len + 1, codeunits(qual), 1, ncodeunits(qual))
    end

    # Auxiliary fields
    dst.aux_offset = (length(data) + 1) % UInt32 # compensate for tab
    if !isempty(src_aux)
        push!(data, UInt8('\t'))
        dst_aux = XAMAuxData.SAM.Auxiliary(data, length(data) + 1)
        copy!(dst_aux, src_aux)
        # The CIGAR field holds the CIGAR, so it's not also stored in the CG tag
        if cig isa BAMCIGAR && is_cigar_from_aux(src, cig)
            delete!(dst_aux, "CG")
        end
        # If the CG tag was the only tag, remove the tab before it
        if isempty(dst_aux)
            pop!(data)
        end
    end

    # Invariant of `SAMRecord`
    length(data) ≤ MAX_SAM_LINE_LENGTH || return XAMErrors.line_too_long
    return dst
end
