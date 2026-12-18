"""
    BAMSeqString <: AbstractString

Lazy, immutable view of the 4-bit encoded sequence of a [`BAMRecord`](@ref), returned by
[`sequence(::BAMRecord)`](@ref sequence). Bases are decoded to ASCII on access.

Its code units are `UInt8`, and it contains only the ASCII characters
`"=ACMGRSVTWYHKDBN"`, so its characters, code units and indices correspond one to one.

Passing a `BAMSeqString` to [`set_sequence!`](@ref) copies its encoded bases without
re-encoding them.

!!! warning
    A `BAMSeqString` aliases its record. Mutating the record will invalidate it.
"""
struct BAMSeqString <: AbstractString
    # Invariant: `length(data) == cld(len, 2)`
    data::ImmutableMemoryView{UInt8}
    # Each byte stores two characters, so we need this field
    # to distinguish an odd from an even length
    len::Int
end

Base.ncodeunits(x::BAMSeqString) = x.len

const SEQ_LUT = Tuple(b"=ACMGRSVTWYHKDBN")

# Like htslib, letters that are not IUPAC codes, and `.`, are encoded as `N`.
# Other bytes are invalid.
const ENCODE_LUT = let
    result = fill(0xff, 128)
    for char in ['A':'Z'; 'a':'z'; '.']
        result[Int(char) + 1] = 0x0f
    end
    for (i, char) in enumerate("=ACMGRSVTWYHKDBN")
        encoding = i - 1
        for c in [char, lowercase(char)]
            result[Int(c) + 1] = encoding
        end
    end
    Tuple(result)
end

# Like `ENCODE_LUT`, but only the 16 BAM codes (and their lowercase) are valid.
# Used by setters, where other letters are more likely a bug than an intended `N`.
const STRICT_ENCODE_LUT = let
    result = fill(0xff, 128)
    for (i, char) in enumerate("=ACMGRSVTWYHKDBN")
        encoding = i - 1
        for c in [char, lowercase(char)]
            result[Int(c) + 1] = encoding
        end
    end
    Tuple(result)
end

Base.codeunit(::BAMSeqString) = UInt8

function Base.codeunit(x::BAMSeqString, i::Integer)
    i = Int(i)::Int
    @boundscheck checkbounds(1:x.len, i)
    byte = @inbounds x.data[(i + 1) >> 1]
    byte >>= ((4 * isodd(i)) & 7)
    return SEQ_LUT[(byte & 0x0f) + 1]
end

function Base.thisind(x::BAMSeqString, i::Int)
    iszero(i) && return 0
    i == x.len + 1 && return i
    @boundscheck checkbounds(1:x.len, i)
    return i
end

Base.thisind(x::BAMSeqString, i::Integer) = thisind(x, Int(i)::Int)

function Base.nextind(x::BAMSeqString, i::Int, n::Int = 1)
    @boundscheck checkbounds(0:x.len, i)
    return i + n
end

Base.nextind(x::BAMSeqString, i::Integer, n::Integer = 1) = nextind(x, Int(i)::Int, Int(n)::Int)

function Base.iterate(x::BAMSeqString, i::Int = 1)
    (i - 1) % UInt ≥ (x.len % UInt) && return nothing
    cu = @inbounds codeunit(x, i)
    return (reinterpret(Char, UInt32(cu) << 24), i + 1)
end

function Base.prevind(x::BAMSeqString, i::Int, n::Int = 1)
    @boundscheck checkbounds(1:(x.len + 1), i)
    return i - n
end

Base.prevind(x::BAMSeqString, i::Integer, n::Integer = 1) = prevind(x, Int(i)::Int, Int(n)::Int)

function Base.isvalid(x::BAMSeqString, i::Integer)
    i = Int(i)::Int
    return in(i, 1:x.len)
end

function bamseq!(dst::MutableMemoryView{UInt8}, src::ImmutableMemoryView{UInt8})
    target_len = (length(src) + 1) >>> 1
    if length(dst) < target_len
        throw(DimensionMismatch("dst size must be cld(length(src), 2)"))
    end
    for i in 1:target_len
        @inbounds dst[i] = 0x00
    end
    for (i, byte) in enumerate(src)
        shift = isodd(i) ? 4 : 0
        byte > 127 && @goto bad_encoding
        encoding = @inbounds ENCODE_LUT[byte + 1]
        encoding == 0xff && @goto bad_encoding
        @inbounds dst[(i + 1) >>> 1] |= encoding << (shift & 7)
    end
    return BAMSeqString(ImmutableMemoryView(dst[1:target_len]), length(src))
    @label bad_encoding
    throw(ArgumentError("BAM sequence can only contain letters, `=` and `.`"))
end

# The 1-based position of the first `=` in the sequence, or `nothing` if there is none
function first_eq_seq_pos(record::BAMRecord)::Union{Nothing, Int}
    l_seq = record.l_seq % Int
    span = (seq_offset(record) + 1):qual_offset(record)
    mem = @inbounds ImmutableMemoryView(record.data)[span]
    # Each byte holds two bases, the first in the high nibble. `=` is encoded as 0.
    # If the length is odd, the low nibble of the last byte is padding.
    n_whole_bytes = l_seq >> 1
    # Fast path: Skip chunks of bytes with no `=`
    i = 1
    chunk_size = 128
    @inbounds while i <= n_whole_bytes - chunk_size + 1
        any = false
        for j in i:(i + chunk_size - 1)
            any |= iszero(mem[j] & 0x0f) | iszero(mem[j] & 0xf0)
        end
        any && break
        i += chunk_size
    end
    @inbounds while i <= n_whole_bytes
        byte = mem[i]
        iszero(byte & 0xf0) && return 2 * i - 1
        iszero(byte & 0x0f) && return 2 * i
        i += 1
    end
    if isodd(l_seq) && iszero(@inbounds(mem[end]) & 0xf0)
        return l_seq
    end
    return nothing
end

"""
    sequence(rec::BAMRecord)::Union{Nothing, BAMSeqString}

Get the query sequence of `rec` as a [`BAMSeqString`](@ref), or
`nothing` if the sequence is not available.

The string is constructed in constant time, and is a view into the record's data, so it
is not separately allocated. It is never empty.

With BioSequences loaded, use `XAM2.try_sequence(BioSequence, rec)` for a mutable
view as a `BioSequence`, or `try_sequence(LongDNA{4}, rec)` for a copy.

!!! warning
    The returned sequence aliases the record. Mutating the record will
    invalidate the sequence
"""
function sequence(record::BAMRecord)::Union{BAMSeqString, Nothing}
    iszero(record.l_seq) && return nothing
    span = (seq_offset(record) + 1):qual_offset(record)
    return BAMSeqString(@inbounds(ImmutableMemoryView(record.data)[span]), record.l_seq % Int)
end

"""
    quality_scores(record::BAMRecord)::Union{Nothing, ImmutableMemoryView{UInt8}}

Return the PHRED quality scores of `record`, or `nothing` if the quality is
missing (stored as all `0xff`, or the sequence is missing). The returned scores are
never empty.

The scores have no offset, so e.g. a PHRED score of 31 is `UInt8(31)`, as opposed to
`UInt8(31 + 33)` in SAM. They are stored like this in BAM, so this is a view of the
record's data.

To modify the scores, use [`set_quality_scores!`](@ref), or
[`XAM2.unsafe_quality_bytes`](@ref).

See also: [`quality_string`](@ref)

!!! warning
    The returned view aliases the record. Mutating the record will
    invalidate the view.
"""
function quality_scores(record::BAMRecord)::Union{Nothing, ImmutableMemoryView{UInt8}}
    qual = unsafe_quality_bytes(record)
    # Missing quality is encoded as all-0xFF
    # A missing sequence has no quality bytes, and its quality is also missing
    (isempty(qual) || @inbounds(first(qual)) == 0xff) && return nothing
    return ImmutableMemoryView(qual)
end

"""
    quality_string(record::BAMRecord)::Union{Nothing, StringView{QualityView}}

Return the quality of `record` as a PHRED+33-encoded string, as in the QUAL field of
SAM, or `nothing` if the quality is missing (see [`quality_scores`](@ref)).
The returned string is never empty.

The string is backed by a lazy [`XAM2.QualityView`](@ref), which adds 33 to the
PHRED scores of the record on access. Use `String` to materialize it.

!!! warning
    The returned string aliases the record. Mutating the record will
    invalidate the string.
"""
function quality_string(record::BAMRecord)::Union{Nothing, StringView{QualityView}}
    qual = quality_scores(record)
    return qual === nothing ? nothing : StringView(bam_to_sam_quality(qual))
end

# Sequence and quality setters.
# The sequence input is normalized to `nothing`, a `BAMSeqString` whose packed bytes are
# copied, or a `UTF8String`, whose bytes are encoded. Their code units are a
# `MemoryView` for `StringView`s and their substrings, so they are checked for aliasing.
# Strings are passed instead of their code units, since passing a `CodeUnits` to a
# function that is not inlined allocates (see `unsafe_set_query_name!`).
# The quality input is normalized to `nothing`, an `ImmutableMemoryView` if possible
# (so it can be checked for aliasing, and copied without bounds checks), or else left as is.
normalize_seq(::Nothing) = nothing
normalize_seq(seq::BAMSeqString) = seq
normalize_seq(seq::AbstractString) = to_utf8_string(seq)

normalize_qual(::Nothing) = nothing
normalize_qual(qual::Union{DataView, Vector{UInt8}, Memory{UInt8}}) = ImmutableMemoryView(qual)
normalize_qual(qual::AbstractVector{UInt8}) = qual

seq_length(::Nothing) = 0
seq_length(seq::BAMSeqString) = ncodeunits(seq)
seq_length(seq::UTF8String) = ncodeunits(seq)

# Check the sequence and quality input, and return the sequence length.
function check_seq_qual(seq, qual::Union{Nothing, AbstractVector{UInt8}})::Int
    if seq === nothing
        qual === nothing || throw_argument_error("A record without a sequence can't have quality scores")
        return 0
    end
    n = seq_length(seq)
    iszero(n) && throw_argument_error("Cannot set an empty sequence. To set a missing sequence, pass `nothing`")
    if seq isa UTF8String
        for byte in codeunits(seq)
            # Branchless: The mask keeps the index in bounds, and the comparison
            # rejects the bytes it changes
            ok = (byte < 0x80) & (@inbounds(STRICT_ENCODE_LUT[(byte & 0x7f) + 1]) != 0xff)
            ok || throw_invalid_value("Sequence can only contain the characters `=ACMGRSVTWYHKDBN` and their lowercase", Char(byte))
        end
    end
    qual === nothing || check_qual(qual, n)
    return n
end

# Check that `qual` are `n` quality scores which SAM can represent, i.e. in `0:93`,
# the printable characters `!` to `~`.
function check_qual(qual::AbstractVector{UInt8}, n::Int)
    length(qual) == n || throw_qual_length_mismatch(length(qual), n)
    bad = false
    for q in qual
        bad |= q > 0x5d
    end
    bad && throw_bad_qual(qual)
    return nothing
end

@noinline function throw_bad_qual(qual::AbstractVector{UInt8})
    for q in qual
        q > 0x5d && throw_invalid_value("Quality scores must be in 0:93", Int(q))
    end
    return unreachable()
end

@noinline function throw_qual_length_mismatch(qual_len::Int, n::Int)
    throw(ArgumentError(lazy"Length of quality scores, $qual_len, differs from sequence length $n"))
end

# Return the inputs, copying those that alias `data`.
function unaliased_seq_qual(data::Vector{UInt8}, seq, qual)
    seq = if seq isa BAMSeqString
        data_indices(data, seq.data) === nothing ? seq : BAMSeqString(copy_outlined(seq.data), seq.len)
    elseif seq isa UTF8String && data_indices(data, codeunits(seq)) !== nothing
        StringView(copy_outlined(ImmutableMemoryView(codeunits(seq))))
    else
        seq
    end
    qual = qual isa ImmutableMemoryView{UInt8} ? unaliased(data, qual) : qual
    return (seq, qual)
end

# Number of bytes of the encoded sequence and quality of length `n`
seq_qual_bytes(n::Int) = cld(n, 2) + n

# Write the sequence of length `n` and its quality after the 0-based `offset`.
# The input must have been checked, and must not alias `data`.
function write_seq_qual!(data::Vector{UInt8}, offset::Int, seq, qual, n::Int)::Nothing
    seq === nothing && return nothing
    mem = MemoryView(data)
    n_seq_bytes = cld(n, 2)
    seq_mem = @inbounds mem[(offset + 1):(offset + n_seq_bytes)]
    if seq isa BAMSeqString
        # Invariant of `BAMSeqString`: Its data has `n_seq_bytes` bytes
        @inbounds copyto!(seq_mem, seq.data)
    else
        # Like `bamseq!`, but the input has already been checked
        fill!(seq_mem, 0x00)
        bytes = codeunits(seq)
        for i in 1:n
            byte = @inbounds bytes[i]
            encoding = @inbounds STRICT_ENCODE_LUT[byte + 1]
            @inbounds seq_mem[(i + 1) >>> 1] |= encoding << ((4 * isodd(i)) & 7)
        end
    end
    qual_mem = @inbounds mem[(offset + n_seq_bytes + 1):(offset + n_seq_bytes + n)]
    if qual === nothing
        # Missing quality is encoded as all 0xff
        fill!(qual_mem, 0xff)
    else
        # The length of `qual` was checked to be `n`
        @inbounds copyto!(qual_mem, qual)
    end
    return nothing
end

"""
    set_sequence!(
        record::BAMRecord,
        seq::Union{Nothing, AbstractString},
        qual::Union{Nothing, AbstractVector{UInt8}},
    )::BAMRecord

Set the sequence (SEQ) of `record` to `seq`, and its quality scores (QUAL) to `qual`,
and return `record`. `seq` may be `nothing` for a missing sequence, and `qual` may be
`nothing` for missing quality scores.

`seq` may contain the characters `=ACMGRSVTWYHKDBN`, i.e. `=` and the IUPAC nucleotide
codes, which are the characters BAM can store. Lowercase letters are accepted, and
stored as uppercase.
`qual` holds PHRED scores without offset, like the return value of
[`quality_scores`](@ref).

If `record` has a CIGAR, the length of the sequence can't be changed, since it must
match the CIGAR. To change both, use [`set_cigar_and_sequence!`](@ref).

Throw an `ArgumentError`, leaving the record unchanged, if:
* `seq` is empty, or contains other characters than `=ACMGRSVTWYHKDBN` and their
  lowercase. To set a missing sequence, pass `nothing`.
* `qual` is not `nothing`, and `seq` is `nothing`, or `qual` has a different length
  than `seq`, or `qual` contains a score above 93, which SAM can't represent.
* `record` has a CIGAR, and the length of `seq` differs from the current sequence length
  (including setting a sequence on a record with a missing sequence, or vice versa).
* The record would be too long to be represented in BAM (about 2 GB).

This moves the rest of the record's data, if the length changes.

See also: [`sequence`](@ref), [`quality_scores`](@ref), [`set_cigar_and_sequence!`](@ref)
"""
function set_sequence!(
        record::BAMRecord,
        seq::Union{Nothing, AbstractString},
        qual::Union{Nothing, AbstractVector{UInt8}},
    )
    s = normalize_seq(seq)
    q = normalize_qual(qual)
    n = check_seq_qual(s, q)
    l_seq = record.l_seq % Int
    if !iszero(record.n_cigar_op) && n != l_seq
        throw_argument_error("Cannot change the sequence length of a record with a CIGAR. Use `set_cigar_and_sequence!`")
    end
    # New names, since reassigned captured variables are boxed
    (seq_in, qual_in) = unaliased_seq_qual(record.data, s, q)
    offset = seq_offset(record)
    replace_region!(record, offset, seq_qual_bytes(l_seq), seq_qual_bytes(n), nothing) do data, _
        write_seq_qual!(data, offset, seq_in, qual_in, n)
    end
    record.l_seq = n % UInt32
    return record
end

"""
    set_cigar_and_sequence!(
        record::BAMRecord,
        cigar::Union{Nothing, BAMCIGAR},
        seq::Union{Nothing, AbstractString},
        qual::Union{Nothing, AbstractVector{UInt8}},
    )::BAMRecord

Set the CIGAR, sequence and quality scores of `record` together, and return `record`.
This is needed to change the length of the sequence of a record with a CIGAR, e.g.
when trimming a read. The arguments are as in [`set_cigar!`](@ref) and
[`set_sequence!`](@ref), and if both `cigar` and `seq` are given, the query length of
`cigar` must equal the length of `seq`.

Throws like [`set_cigar!`](@ref) and [`set_sequence!`](@ref), except that the sequence
length may change. This removes any `CG` auxiliary field, like `set_cigar!`.

This moves the rest of the record's data once, which is O(n) in the size of the record.

See also: [`set_cigar!`](@ref), [`set_sequence!`](@ref)
"""
function set_cigar_and_sequence!(
        record::BAMRecord,
        cig::Union{Nothing, BAMCIGAR},
        seq::Union{Nothing, AbstractString},
        qual::Union{Nothing, AbstractVector{UInt8}},
    )
    s = normalize_seq(seq)
    q = normalize_qual(qual)
    n = check_seq_qual(s, q)
    (seq_in, qual_in) = unaliased_seq_qual(record.data, s, q)
    return replace_cigar_and_seq_qual!(record, cig, n) do data, offset
        write_seq_qual!(data, offset, seq_in, qual_in, n)
    end
end

# Replace the CIGAR, sequence and quality of `record` with `cig`, and `n` bases written
# by `write_seq_qual!(data, offset)` after the 0-based `offset`, moving the rest of the
# data once. `cig` is checked against `n` before anything is modified.
# `write_seq_qual!` is called before the CIGAR is written, when the old CIGAR, sequence
# and quality are still intact at their old offsets (see `replace_region!`), so it may
# read them, as long as it writes nothing before the old sequence. It must not throw.
function replace_cigar_and_seq_qual!(
        write_seq_qual!::F,
        record::BAMRecord,
        cig::Union{Nothing, BAMCIGAR},
        n::Int,
    )::BAMRecord where {F}
    data = record.data
    old_len = 4 * (record.n_cigar_op % Int) + seq_qual_bytes(record.l_seq % Int)
    # Variables captured by the closure below are assigned only once, since
    # reassigned captured variables are boxed
    is_long = cig !== nothing && length(cig) > typemax(UInt16)
    if cig !== nothing
        iszero(length(cig)) && throw_argument_error("Cannot set an empty CIGAR. To set a missing CIGAR, pass `nothing`")
        check_cigar_query_length(cig, n)
        if is_long
            check_long_cigar(record, cig, n)
            check_long_cigar_fits(record, cig, length(data) - old_len + 8 + seq_qual_bytes(n))
        end
    end
    # Copied if aliased, since `write_seq_qual!` may overwrite the old CIGAR
    cig_bytes = cig === nothing ? nothing : unaliased(data, MemoryView(cig))
    ref_len = is_long ? CIGARStrings.ref_length(something(cig)) : 0
    cig_len = cig_bytes === nothing ? 0 : is_long ? 8 : length(cig_bytes)
    offset = cigar_offset(record)
    replace_region!(record, offset, old_len, cig_len + seq_qual_bytes(n), nothing) do data, _
        write_seq_qual!(data, offset + cig_len)
        if is_long
            store_cigar_placeholder!(data, offset, n, ref_len)
        elseif cig_bytes !== nothing
            GC.@preserve data cig_bytes unsafe_copyto!(pointer(data, offset + 1), pointer(cig_bytes), cig_len % UInt)
        end
    end
    record.n_cigar_op = (cig_len >>> 2) % UInt16
    record.l_seq = n % UInt32
    if is_long
        replace_cg_tag!(record, something(cig_bytes))
    else
        delete_cg_tag!(record)
    end
    return record
end

"""
    slice_sequence!(record::BAMRecord, idx::AbstractUnitRange{<:Integer})::BAMRecord
    slice_sequence!(record::BAMRecord, idx::AbstractUnitRange{<:Integer}, cigar::Union{Nothing, BAMCIGAR})::BAMRecord

Keep only the bases at the 1-based indices `idx` of the sequence of `record`, and their
quality scores, and return `record`. This is equivalent to
`set_sequence!(record, sequence(record)[idx], quality_scores(record)[idx])`, but works
in place, without allocating. Missing quality scores stay missing.

With a CIGAR argument, the CIGAR is set like with [`set_cigar_and_sequence!`](@ref),
which is needed to change the sequence length of a record with a CIGAR. E.g. to hard clip
a read with CIGAR `2S8M`, use `slice_sequence!(record, 3:10, BAMCIGAR(CIGAR("2H8M")))`.
A missing CIGAR (`nothing`) is valid for any record, also mapped ones. This
function doesn't change the position, so if the alignment start moves, use
[`set_placement!`](@ref).

Throw an `ArgumentError`, leaving the record unchanged, if:
* `idx` is empty, or not in `1:n` for a sequence of length `n`. A record with a missing
  sequence has no bases to keep. To set a missing sequence, use [`set_sequence!`](@ref)
  or [`set_cigar_and_sequence!`](@ref).
* No CIGAR is given, `record` has a CIGAR, and `idx` is not the whole sequence.
* A CIGAR is given, and [`set_cigar!`](@ref) would throw with a sequence of length
  `length(idx)`.

Like `set_cigar_and_sequence!`, the three-argument form removes any `CG` auxiliary field.

This moves the rest of the record's data, which is O(n) in the size of the record.

See also: [`set_sequence!`](@ref), [`set_cigar_and_sequence!`](@ref)
"""
function slice_sequence!(record::BAMRecord, idx::AbstractUnitRange{<:Integer})
    (start, n) = check_slice(record, idx)
    if !iszero(record.n_cigar_op) && n != record.l_seq
        throw_argument_error("Cannot change the sequence length of a record with a CIGAR. Pass the new CIGAR to `slice_sequence!`")
    end
    l_seq = record.l_seq % Int
    offset = seq_offset(record)
    qual_missing = is_qual_missing(record)
    replace_region!(record, offset, seq_qual_bytes(l_seq), seq_qual_bytes(n), nothing) do data, _
        unsafe_slice_seq_qual!(data, offset, l_seq, start, n, qual_missing)
    end
    record.l_seq = n % UInt32
    return record
end

function slice_sequence!(record::BAMRecord, idx::AbstractUnitRange{<:Integer}, cig::Union{Nothing, BAMCIGAR})
    (start, n) = check_slice(record, idx)
    l_seq = record.l_seq % Int
    old_offset = seq_offset(record)
    qual_missing = is_qual_missing(record)
    return replace_cigar_and_seq_qual!(record, cig, n) do data, offset
        unsafe_slice_seq_qual!(data, old_offset, l_seq, start, n, qual_missing)
        # Move the sliced bases and quality from the old to the new sequence offset
        unsafe_move_bytes!(data, offset + 1, old_offset + 1, seq_qual_bytes(n))
    end
end

# Check that `idx` is a nonempty range of indices of the sequence of `record`, and
# return its start and length.
function check_slice(record::BAMRecord, idx::AbstractUnitRange{<:Integer})::Tuple{Int, Int}
    start = Int(first(idx))::Int
    stop = Int(last(idx))::Int
    stop < start && throw_argument_error("Cannot slice to an empty sequence")
    if (start < 1) | (stop > record.l_seq)
        throw(ArgumentError(lazy"Range $idx is out of bounds for sequence of length $(record.l_seq)"))
    end
    return (start, stop - start + 1)
end

is_qual_missing(record::BAMRecord) = quality_scores(record) === nothing

# Keep the `n` bases starting at the 1-based index `start` of the sequence of length
# `l_seq` and their quality, moving them to the start of the sequence after the 0-based
# `offset`. Their quality follows them, and is set to all `0xff` if `qual_missing`.
# Writes nothing outside the old sequence and quality, which must be intact, and
# `start:(start + n - 1)` must be in `1:l_seq`.
@inline function unsafe_slice_seq_qual!(
        data::Vector{UInt8},
        offset::Int,
        l_seq::Int,
        start::Int,
        n::Int,
        qual_missing::Bool,
    )::Nothing
    n_bytes = cld(n, 2)
    # Base `i` is in byte `(i + 1) >> 1`, in the high nibble if `i` is odd.
    # New byte `j` is read from old bytes at index `j` or higher, so the bytes can be
    # moved in order, without overwriting bytes that are yet to be read.
    if isodd(start)
        # The bases are byte-aligned, so the bytes are moved as they are
        unsafe_move_bytes!(data, offset + 1, offset + (start + 1) >> 1, n_bytes)
    else
        # New byte `j` is the low nibble of old byte `k`, and the high nibble of byte
        # `k + 1`, if the latter is in the sequence.
        k0 = offset + start >> 1
        n_full = n >> 1
        for j in 1:n_full
            k = k0 + j - 1
            @inbounds data[offset + j] = (data[k] << 4) | (data[k + 1] >> 4)
        end
        if isodd(n)
            @inbounds data[offset + n_bytes] = data[k0 + n_full] << 4
        end
    end
    # Zero the padding nibble, which may hold a base of the old sequence
    if isodd(n)
        @inbounds data[offset + n_bytes] &= 0xf0
    end
    qual_dst = offset + n_bytes + 1
    if qual_missing
        @inbounds fill!(view(data, qual_dst:(qual_dst + n - 1)), 0xff)
    else
        unsafe_move_bytes!(data, qual_dst, offset + cld(l_seq, 2) + start, n)
    end
    return nothing
end

# In-place operations on the sequence and quality scores, which change no lengths

"""
    unsafe_sequence_bytes(record::BAMRecord)::MutableMemoryView{UInt8}

Return a mutable view of the encoded sequence of `record`, which is empty if the
sequence is missing. This is a low-level operation for modifying bases in place.
For a mutable biological sequence, use `try_sequence(BioSequence, record)`, which needs
BioSequences to be loaded.

The view has `cld(n, 2)` bytes, for a sequence of length `n`. Each byte holds two bases
as 4-bit codes, the first in the high nibble. The code of a base is its 0-based index in
`"=ACMGRSVTWYHKDBN"`. If `n` is odd, the low nibble of the last byte is padding, which
must be zero.

This is unsafe in that the view is unchecked: It's the caller's responsibility to keep
the padding nibble zero. Any change to the record that moves its sequence, e.g. setting
its name or CIGAR, invalidates the view, after which writing to it corrupts the record.

# Examples
```julia
# Set the 3rd base, which is in the high nibble of the 2nd byte, to `T`
bytes = XAM2.unsafe_sequence_bytes(record)
bytes[2] = (bytes[2] & 0x0f) | (0x08 << 4)
```

See also: [`sequence`](@ref), [`XAM2.unsafe_quality_bytes`](@ref)
"""
function unsafe_sequence_bytes(record::BAMRecord)::MutableMemoryView{UInt8}
    # If the sequence is missing, this span is empty
    span = (seq_offset(record) + 1):qual_offset(record)
    return @inbounds MemoryView(record.data)[span]
end

"""
    unsafe_quality_bytes(record::BAMRecord)::MutableMemoryView{UInt8}

Return a mutable view of the encoded quality of `record`. This is a low-level operation
for modifying quality scores in place. For a checked alternative, use
[`set_quality_scores!`](@ref).

The view has one byte per base, holding the PHRED score without offset, so it is empty
if the sequence is missing. Unlike [`quality_scores`](@ref), this returns the bytes even
if the quality is missing, in which case they are all `0xff`.

This is unsafe in that the view is unchecked: Writing a score above 93 makes the record
impossible to write as SAM, and writing `0xff` to the first byte makes the quality
read as missing. Any change to the record that moves its quality, e.g. setting its name,
CIGAR or sequence, invalidates the view, after which writing to it corrupts the record.

# Examples
```julia
# Bin quality scores in place
bytes = XAM2.unsafe_quality_bytes(record)
if !isempty(bytes) && first(bytes) != 0xff
    map!(q -> q < 20 ? 0x0a : 0x1e, bytes, bytes)
end
```

See also: [`XAM2.unsafe_sequence_bytes`](@ref)
"""
function unsafe_quality_bytes(record::BAMRecord)::MutableMemoryView{UInt8}
    # If the sequence is missing, this span is empty
    span = (qual_offset(record) + 1):aux_offset(record)
    return @inbounds MemoryView(record.data)[span]
end

"""
    set_quality_scores!(record::BAMRecord, qual::Union{Nothing, AbstractVector{UInt8}})::BAMRecord

Set the quality scores of `record` to `qual`, or mark them as missing if `qual` is
`nothing`. Like [`quality_scores`](@ref), `qual` holds PHRED scores without offset.
This works whether or not the quality is currently missing, and does not move any data
of the record, since the length of the quality is the length of the sequence.
To change the length, use [`set_sequence!`](@ref).

Throw an `ArgumentError`, leaving the record unchanged, if:
* `record` has no sequence
* `qual` has a different length than the sequence, or contains a score above 93,
  which SAM can't represent.

`qual` may alias the record's quality, e.g. be its own [`quality_scores`](@ref).

# Examples
```julia
# Bin quality scores, reusing a buffer across records
buffer = UInt8[]
for record in records
    scores = quality_scores(record)
    scores === nothing && continue
    resize!(buffer, length(scores))
    map!(q -> q < 20 ? 0x0a : 0x1e, buffer, scores)
    set_quality_scores!(record, buffer)
end
```

See also: [`XAM2.unsafe_quality_bytes`](@ref)
"""
function set_quality_scores!(record::BAMRecord, qual::Union{Nothing, AbstractVector{UInt8}})
    bytes = unsafe_quality_bytes(record)
    isempty(bytes) && throw_argument_error("A record without a sequence can't have quality scores")
    if qual === nothing
        fill!(bytes, 0xff)
    else
        check_qual(qual, length(bytes))
        copyto!(bytes, qual)
    end
    return record
end
