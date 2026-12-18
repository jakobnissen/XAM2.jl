"""
    mutable struct BAMRecord

A single alignment record in a BAM file.

Every record refers to a [`References`](@ref), which is used to look up the
names and lengths of the references that the record's reference IDs point to.
Records read from a `BAMReader` share the reader's `References`.

`BAMRecord`s are semi-lazily parsed: When reading a record, its structure is validated,
e.g. that its reference IDs and positions are in bounds, and that its fields fit in
the record. The content of variable-length fields, like the CIGAR, is validated
when accessed. Accessors never throw on malformed data: Malformed content is returned
as an `XAMError`, e.g. by [`cigar`](@ref) for a malformed CIGAR.

Auxiliary data is returned as an `XAMAuxData.BAM.Auxiliary` by [`aux_data`](@ref),
which returns an error if it is malformed. [`aux_data_unchecked`](@ref) skips this check,
and the returned object may then throw when accessed.

    BAMRecord(refs::References)::BAMRecord
    BAMRecord(io::Union{BAMReader, BAMWriter})::BAMRecord

Create an unmapped, empty (but valid) record referring to `refs`, or to the
references of `io`.
"""
mutable struct BAMRecord
    # Structural invariants. Every `BAMRecord` satisfies these, so accessors may rely on them,
    # e.g. using `@inbounds`. Records from `try_read!` are checked by `check_fixed_fields`,
    # and for the null terminator of the read name. Records created any other way are valid
    # by construction. The fields of `BAMRecord` are internal, so users can't violate these.
    # 1. `length(data) <= typemax(UInt32) - 32`, so the block size fits in a `UInt32`
    #    (see `block_size`)
    # 2. The variable-length fields fit in `data`, i.e.
    #    `l_read_name + 4 * n_cigar_op + cld(l_seq, 2) + l_seq <= length(data)`,
    #    computed without overflow. The rest of `data` is auxiliary data.
    # 3. `l_read_name >= 1`, and `data[l_read_name] == 0x00`
    # 4. `refID` and `next_refID` are in `-1:(length(refs) - 1)`
    # 5. `pos` and `next_pos` are in `-1:(typemax(Int32) - 1)`. The upper bound is the
    #    largest 0-based position that SAM's 1-based POS and PNEXT can represent.
    # The content of the variable-length fields (CIGAR, quality, auxiliary data) is not
    # validated when reading, but when accessed. Accessors return malformed content
    # as an error value, and never throw.

    # This data contains, in order, with no unused bytes at the end:
    # 1. Read name including trailing null byte
    # 2. Cigar ops encoded in 32 bits each
    # 3. Seq encoded in 4 bits each
    # 4. Quality
    # 5. Auxiliary data
    const data::Vector{UInt8}
    # The reference IDs of the record index into these references
    const refs::References

    # Fixed-length fields (see BAM specs for the details), in the same layout as in BAM,
    # such that they can be copied with `memcpy`.
    # The block size field that precedes them in BAM is not stored, see `block_size`.
    # Zero-based index of reference in , -1 if missing
    refID::Int32
    # Zero-based position of leftmost base of alignment, or -1 if missing
    pos::Int32
    # Length of read name plus one (this value includes the trailing null byte)
    l_read_name::UInt8
    # 0xff indicates missing
    mapq::UInt8
    # Bin index, used when indexing BAM files. This is never read: It may be stale, e.g.
    # if the record was edited, so the writer computes the bin instead, see `compute_bin`.
    # The field is kept so the fixed-length fields have the same layout as in BAM.
    bin::UInt16
    # Number of CIGAR ops - but can be missing, see `is_missing_cigar_field`
    n_cigar_op::UInt16
    flags::SAMFlags
    l_seq::UInt32
    # Same as refid
    next_refID::Int32
    next_pos::Int32
    # 0 if missing, else TLEN as defined in the SAM spec
    tlen::Int32

    global function new_uninitialized_record(refs::References, data::Vector{UInt8})
        return new(data, refs)
    end
end

const BAM_RECORD_CONTENT = [
    0xff, 0xff, 0xff, 0xff, # unmapped refid
    0xff, 0xff, 0xff, 0xff, # unmapped pos
    0x02, # read name len
    0xff, # mapq unavailable
    0x48, 0x12, # bin 4680
    0x00, 0x00, # no CIGAR ops
    0x04, 0x00, # flag: unmapped,
    0x00, 0x00, 0x00, 0x00, # seq len
    0xff, 0xff, 0xff, 0xff, # unmapped next refid
    0xff, 0xff, 0xff, 0xff, # unmapped next pos
    0x00, 0x00, 0x00, 0x00, # unmapped tlen
] |> Tuple

# Number of bytes of fixed-length fields stored in `BAMRecord`. In BAM, they are
# preceded by the 4-byte block size.
const BAM_FIXED_BYTES = length(BAM_RECORD_CONTENT)

# The BAM block size: The number of bytes of the record after the block size field.
# Invariant: This fits in a `UInt32`.
block_size(record::BAMRecord) = (length(record.data) + BAM_FIXED_BYTES) % UInt32

# Short form: Mapped, read name, strand
function Base.show(io::IO, record::BAMRecord)
    mapped = is_mapped(record) ? "Mapped" : "Unmapped"
    segment = is_first(record) ? "First" : (is_last(record) ? "Last" : "Middle")
    qname = query_name(record)
    qn = if qname === nothing
        ""
    else
        ", " * repr(qname)
    end
    return print(io, "BAMRecord<", mapped, ", ", segment, qn, '>')
end

function Base.show(io::IO, ::MIME"text/plain", record::BAMRecord)
    rtruncate = Base.rtruncate

    buf = IOBuffer()
    print(buf, is_mapped(record) ? "Mapped " : "Unmapped ")
    summary(buf, record)
    width = max(displaysize()[2] - 8, 20)
    println(buf, ':')

    # Qname
    print(buf, "  Name: ")
    qname = query_name(record)
    if isnothing(qname)
        println(buf, "< missing >")
    else
        println(buf, rtruncate(repr(qname), width - 12))
    end

    # Flags
    flagstr = join([string(i) for i in flags(record)], ", ")
    println(buf, "  Flags: ", repr(Integer(flags(record))), ": ", Base.rtruncate(flagstr, width - 12))

    # Ref name
    print(buf, "  Ref: ")
    ref = reference(record)
    if ref === nothing
        println(buf, "< missing >")
    else
        println(buf, rtruncate(string(ref), width - 12))
    end

    # Mapping span
    print(buf, "  Ref pos: ")
    span = mapping_span(record)
    if span isa UnitRange{Int}
        println(buf, span)
    else
        left = left_position(record)
        if left !== nothing
            println(buf, left)
        else
            println(buf, "< missing >")
        end
    end

    # Seq
    print(buf, "  Seq: ")
    seq = sequence(record)
    if seq === nothing
        println(buf, "< missing >")
    else
        println(buf, rtruncate(string(seq), width - 12))
    end

    # CIGAR
    print(buf, "  CIGAR: ")
    cig = cigar(record)
    if cig === nothing
        println(buf, "< missing >")
    elseif cig isa XAMError
        println(buf, "< malformed CIGAR >")
    else
        str = String(MemoryView(CIGAR(cig)))
        println(buf, rtruncate(str, width - 12))
    end

    # Auxiliary data
    aux = aux_data(record)
    if aux isa XAMError
        println(buf, "  Auxiliary: < malformed >")
    elseif !isempty(aux)
        println(buf, "  Auxiliary:")
        auxbuf = IOBuffer()
        show(auxbuf, MIME"text/plain"(), aux)
        seekstart(auxbuf)
        readline(auxbuf)
        for line in eachline(auxbuf)
            println(buf, "    ", line)
        end
    end
    v = take!(buf)
    pop!(v) # trailing newline
    return write(io, v)
end

const FIXED_BAM_OFFSET = fieldoffset(BAMRecord, 3)

@assert sizeof(BAMRecord) == FIXED_BAM_OFFSET + BAM_FIXED_BYTES

"""
    reset!(record::BAMRecord)::BAMRecord

Reset `record` to its default state, deleting all information from it, and return it.
After this function, the record is equal to an empty record created with
`BAMRecord(record.refs)`. The record keeps its allocated memory, so it can be reused
without allocating.

See also: [`set_record!`](@ref)
"""
function reset!(record::BAMRecord)
    resize!(record.data, 2)
    @inbounds record.data[1] = UInt8('*')
    @inbounds record.data[2] = 0x00
    return reset_fixed_fields!(record)
end

@inline function reset_fixed_fields!(record::BAMRecord)
    # Content is stored as a tuple, not as a pointer to a const global `Memory`,
    # because that pointer may be constant folded, which is invalid in a binary
    # compiled with juliac.
    GC.@preserve record begin
        dst = Ptr{typeof(BAM_RECORD_CONTENT)}(pointer_from_objref(record) + FIXED_BAM_OFFSET)
        unsafe_store!(dst, BAM_RECORD_CONTENT)
    end
    return record
end

function Base.copy(record::BAMRecord)
    cp = new_uninitialized_record(record.refs, copy(record.data))
    return copy_fixed_fields!(cp, record)
end

# The fixed-length fields, except `bin`, which is not part of the record's content
function fixed_fields(x::BAMRecord)
    return (
        x.refID, x.pos, x.l_read_name, x.mapq, x.n_cigar_op,
        x.flags, x.l_seq, x.next_refID, x.next_pos, x.tlen,
    )
end

# The references are compared by content, since a record's reference IDs refer to them.
function Base.:(==)(a::BAMRecord, b::BAMRecord)
    fixed_fields(a) == fixed_fields(b) || return false
    a.data == b.data || return false
    return a.refs === b.refs || a.refs == b.refs
end

# The references are not hashed, since hashing them is slow, and it's rarely useful
# to distinguish between records that only differ by their references.
function Base.hash(x::BAMRecord, h::UInt)
    return hash(x.data, hash(fixed_fields(x), h ⊻ (0x7b3d0e5f9a64c812 % UInt)))
end

function copy_fixed_fields!(dst::BAMRecord, src::BAMRecord)
    GC.@preserve dst src begin
        dst_ptr = Ptr{UInt8}(pointer_from_objref(dst)) + FIXED_BAM_OFFSET
        src_ptr = Ptr{UInt8}(pointer_from_objref(src)) + FIXED_BAM_OFFSET
        @ccall memcpy(
            dst_ptr::Ptr{Cchar},
            src_ptr::Ptr{Cchar},
            (BAM_FIXED_BYTES % UInt)::Csize_t,
        )::Cvoid
    end
    return dst
end

BAMRecord(refs::References) = new_bam_record(refs, UInt8[])

function new_bam_record(refs::References, v::Vector{UInt8})
    resize!(v, 2)
    @inbounds v[1] = UInt8('*')
    @inbounds v[2] = 0x00
    record = new_uninitialized_record(refs, v)
    return reset_fixed_fields!(record)
end

function query_name(record::BAMRecord)::Union{AbstractString, Nothing}
    view = ImmutableMemoryView(record.data)
    # Invariant: l_read_name >= 1, and the read name fits in the data
    view = @inbounds view[1:(record.l_read_name - 1)]
    return if length(view) == 1 && @inbounds view[1] == UInt8('*')
        nothing
    else
        StringView(view)
    end
end

# Invariant: refID and next_refID are in -1:(length(refs) - 1)
function reference_name(record::BAMRecord)::Union{Nothing, AbstractString}
    record.refID < 0 && return nothing
    return @inbounds record.refs.names[record.refID + 1]
end

function next_reference_name(record::BAMRecord)::Union{Nothing, AbstractString}
    record.next_refID < 0 && return nothing
    return @inbounds record.refs.names[record.next_refID + 1]
end

"""
    references(record::BAMRecord)::References

Get the reference sequences that the references of `record` refer to.
Records read from a `BAMReader` share the reader's references.

See also: [`reference_index`](@ref), [`next_reference_index`](@ref)
"""
references(record::BAMRecord) = record.refs

"""
    reference_index(record::BAMRecord)::Union{Nothing, Int}

Return the 1-based index of the reference of `record` in [`references(record)`](@ref references),
or `nothing` if the record has no reference.

This is the reference ID (refID) of the BAM format plus one.

# Examples
```julia
index = reference_index(record)
if index !== nothing
    @assert references(record)[index].name == reference_name(record)
end
```

See also: [`reference`](@ref XAM2.reference), [`reference_name`](@ref), [`next_reference_index`](@ref)
"""
function reference_index(record::BAMRecord)::Union{Nothing, Int}
    record.refID < 0 && return nothing
    return (record.refID % Int) + 1
end

"""
    next_reference_index(record::BAMRecord)::Union{Nothing, Int}

Return the 1-based index of the reference of the next segment in the template (RNEXT)
in [`references(record)`](@ref references), or `nothing` if it has no reference.

This is the next reference ID (next_refID) of the BAM format plus one.

See also: [`reference_index`](@ref), [`next_reference_name`](@ref)
"""
function next_reference_index(record::BAMRecord)::Union{Nothing, Int}
    record.next_refID < 0 && return nothing
    return (record.next_refID % Int) + 1
end

"""
    XAM2.reference(record::BAMRecord)::Union{Nothing, Reference}

Return the reference of `record`, with its name and length, or `nothing` if
the record has no reference.

See also: [`reference_index`](@ref), [`XAM2.Reference`](@ref)
"""
function reference(record::BAMRecord)::Union{Nothing, Reference}
    record.refID < 0 && return nothing
    return @inbounds record.refs[record.refID + 1]
end

function reference_length(record::BAMRecord)::Union{Int, Nothing}
    record.refID < 0 && return nothing
    return @inbounds(record.refs.lengths[record.refID + 1]) % Int
end

# Invariant: The variable-length fields fit in the data.
# Offsets are computed as Int, so they can't overflow.
cigar_offset(record::BAMRecord) = record.l_read_name % Int
seq_offset(record::BAMRecord) = cigar_offset(record) + 4 * (record.n_cigar_op % Int)
qual_offset(record::BAMRecord) = seq_offset(record) + cld(record.l_seq % Int, 2)
aux_offset(record::BAMRecord) = qual_offset(record) + record.l_seq % Int

function aux_data_unchecked(record::BAMRecord)
    start = aux_offset(record) + 1
    return XAMAuxData.BAM.Auxiliary(@inbounds ImmutableMemoryView(record.data)[start:end])
end

function mutable_aux_data_unchecked(record::BAMRecord)
    return XAMAuxData.BAM.Auxiliary(record.data, aux_offset(record) + 1)
end

const CIGAR_LUT = let
    u = UInt64(0)
    for (i, byte) in enumerate(b"MIDNSHP=X")
        u |= (byte % UInt64) << (7 * i - 7)
    end
    u
end

# Invariant: pos and next_pos are in BAM_POSITIONS
function left_position(record::BAMRecord)::Union{Int, Nothing}
    return record.pos < 0 ? nothing : (record.pos % Int) + 1
end

function next_position(record::BAMRecord)::Union{Int, Nothing}
    return record.next_pos < 0 ? nothing : (record.next_pos % Int) + 1
end

function mapping_quality(record::BAMRecord)::Union{Int, Nothing}
    return record.mapq == 0xff ? nothing : record.mapq % Int
end

function template_length(record::BAMRecord)::Union{Int, Nothing}
    return iszero(record.tlen) ? nothing : record.tlen % Int
end

function cigar(record::BAMRecord)::Union{Nothing, BAMCIGAR, XAMError}
    encoding = @something get_cigar_encoding(record) return nothing
    cig = CIGARStrings.try_parse(BAMCIGAR, encoding)
    cig isa CIGARError && return XAMError(cig)
    return check_query_length(cig, record.l_seq % Int)
end

# CIGARs with more than 65535 operations are stored in the CG auxiliary tag,
# with a placeholder CIGAR `kSmN`, where k is the sequence length, and m the
# reference length of the alignment.
@inline function is_placeholder_cigar(record::BAMRecord, cigar_encoding::ImmutableMemoryView{UInt8})
    length(cigar_encoding) == 8 || return false
    record.refID < 0 && return false
    u1 = inbounds_load_le(UInt32, cigar_encoding, 1)
    u2 = inbounds_load_le(UInt32, cigar_encoding, 5)
    # Like htslib, don't check m, which is the reference length of the alignment,
    # and so is only known after loading the CIGAR.
    return ((u1 & 0x0f) == 0x04) & ((u2 & 0x0f) == 0x03) & ((u1 >> 4) == record.l_seq)
end

function get_cigar_encoding(x::BAMRecord)::Union{Nothing, ImmutableMemoryView{UInt8}}
    iszero(x.n_cigar_op) && return nothing
    span = (cigar_offset(x) + 1):seq_offset(x)
    vw = @inbounds ImmutableMemoryView(x.data)[span]
    return is_placeholder_cigar(x, vw) ? load_aux_cigar(x, vw) : vw
end

# Get the CIGAR in the CG tag, or return the placeholder CIGAR if the tag is
# not present, like htslib. Outlined, because it's expected to be rare.
@noinline function load_aux_cigar(
        x::BAMRecord,
        placeholder::ImmutableMemoryView{UInt8},
    )::ImmutableMemoryView{UInt8}
    aux = aux_data(x)
    aux isa XAMError && return placeholder
    v = get(aux, "CG", nothing)
    return v isa AbstractVector{UInt32} ? parent(v) : placeholder
end
