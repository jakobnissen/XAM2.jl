module XAM2

using BufferIO: BufferIO,
    AbstractBufReader,
    AbstractBufWriter,
    BufReader,
    BufWriter,
    ExpandReader,
    IOError,
    IOErrorKinds,
    VecWriter,
    get_nonempty_buffer,
    get_unflushed,
    consume,
    fill_buffer,
    get_buffer,
    grow_buffer

using MemoryViews:
    MemoryViews,
    ImmutableMemoryView,
    MemoryView,
    MutableMemoryView,
    split_last,
    split_each

using Inscription: LittleEndian, decode, encode!, store

using StringViews: StringView
using BGZFLib: BGZFLib, BGZFReader, SyncBGZFReader, BGZFWriter, BGZFError, is_data_error, virtual_position, VirtualOffset
using CIGARStrings: CIGARStrings, AbstractCIGAR, BAMCIGAR, CIGAR, CIGARError
using XAMAuxData: XAMAuxData, AuxTag, try_auxtag, is_well_formed

using Automa: Automa, @re_str, onenter!, onexit!, onall!, rep, rep1, opt

export BAMRecord,
    BAMSeqString,
    BAMReader,
    BAMWriter,
    SAMRecord,
    SAMReader,
    SAMWriter,
    SAMHeader,
    SAMFlag,
    SAMFlags,
    Flag,
    XAMRecord,
    push,
    StringVec,
    References,
    references,
    get_header,
    query_name,
    flags,
    reference_name,
    reference_length,
    next_reference_name,
    reference_index,
    next_reference_index,
    left_position,
    next_position,
    mapping_quality,
    template_length,
    sequence,
    quality_string,
    quality_scores,
    aux_data,
    aux_data_unchecked,
    mutable_aux_data,
    try_get_aux,
    is_mapped,
    is_first,
    is_last,
    mapping_span,
    mapping_blocks,
    set_query_name!,
    set_flags!,
    set_mapping_quality!,
    set_placement!,
    set_next_placement!,
    set_cigar!,
    set_sequence!,
    set_quality_scores!,
    set_cigar_and_sequence!,
    slice_sequence!,
    set_template_length!,
    set_record!,
    XAMError,
    XAMErrorKind,
    XAMErrors

public try_parse!,
    reset!,
    try_read!,
    cigar,
    seek_first_record,
    try_init,
    try_copy!,
    QualityView,
    unsafe_quality_bytes,
    unsafe_sequence_bytes,
    try_write,
    Reference,
    reference,
    try_parse_header,
    MappingBlocks,
    try_validate,
    HasEq,
    AbstractHeaderLine,
    HeaderHD,
    HeaderSQ,
    HeaderRG,
    HeaderPG,
    SortOrders,
    SortOrder,
    Topologies,
    Topology,
    add_program,
    add_read_group,
    set_sort_order,
    with_references

include("errors.jl")

"""
    HasEq()

Zero-sized struct indicating that a BAM sequence contains `=`, and therefore cannot
be returned as a `LongSequence`.
"""
struct HasEq end

const CTX = Automa.CodeGenContext(; generator = :goto, clean = true)

# The latest version of the SAM specification, used e.g. for new @HD lines
const LATEST_SAM_VERSION = "1.6"


function tryparse_base10(::Type{T}, mem::ImmutableMemoryView{UInt8}) where {T <: Union{UInt8, UInt16, UInt32, UInt64}}
    isempty(mem) && return nothing
    n = UInt64(0)
    has_overflowed = false
    bad_byte = false
    for i in mem
        bad_byte |= i ∉ 0x30:0x39
        (n, f) = Base.Checked.mul_with_overflow(n, UInt64(0x0a))
        has_overflowed |= f
        (n, f) = Base.Checked.add_with_overflow(n, (i - 0x30) % UInt64)
        has_overflowed |= f
    end
    ((n > typemax(T)) | has_overflowed | bad_byte) && return nothing
    return n % T
end

function tryparse_base10(::Type{T}, mem::ImmutableMemoryView{UInt8}) where {T <: Union{Int8, Int16, Int32}}
    isempty(mem) && return nothing
    start = @inbounds mem[1]
    (is_positive, maxval, mem) = if start == UInt8('-')
        length(mem) < 2 && return nothing
        (false, abs(Int64(typemin(T))) % UInt64, @inbounds(mem[2:end]))
    else
        (true, typemax(T) % UInt64, mem)
    end
    n = @inline tryparse_base10(UInt64, mem)
    isnothing(n) && return nothing
    n > maxval && return nothing
    n = n % T
    return is_positive ? n : -n
end

# Load a little-endian `T` from `mem`, starting at index `i`.
# The caller must ensure `mem` has at least `sizeof(T)` bytes from index `i`.
@inline function inbounds_load_le(::Type{T}, mem::ImmutableMemoryView{UInt8}, i::Int) where {T <: Integer}
    return @inbounds decode(mem, i, T, LittleEndian())
end

# Store `x` as little-endian bytes into `mem`, starting at index `i`.
# The caller must ensure `mem` has at least `sizeof(x)` bytes from index `i`.
@inline function inbounds_store_le!(mem::MutableMemoryView{UInt8}, i::Int, x::Integer)::Nothing
    @inbounds encode!(mem, i, x, LittleEndian())
    return nothing
end

function inbounds_write_base10!(mem::MutableMemoryView{UInt8}, n::Unsigned)::Int
    T = typeof(n)
    if iszero(n)
        @inbounds mem[1] = 0x30
        return 1
    end
    n_digits = 0
    @inbounds while !iszero(n)
        n_digits += 1
        (n, rem) = divrem(n, T(10))
        mem[n_digits] = (rem % UInt8) + 0x30
    end
    rv = n_digits
    @inbounds for i in 1:(n_digits >> 1)
        (mem[i], mem[rv]) = (mem[rv], mem[i])
        rv -= 1
    end
    return n_digits
end

# Return `cig`, or an error if its query length differs from the sequence length.
# A sequence length of zero means the sequence is missing, so any CIGAR is allowed.
function check_query_length(cig::T, seq_len::Int)::Union{T, XAMError} where {T <: AbstractCIGAR}
    # The query length is stored in the CIGAR, so this is cheap
    if !iszero(seq_len) && CIGARStrings.query_length(cig) != seq_len
        return XAMError(XAMErrors.cigar_query_length_mismatch)
    end
    return cig
end

"""
    seek_first_record(reader::BAMReader) -> reader

Seek a BGZF-backed `reader` back to the first record.
"""
function seek_first_record end

# Whether the reader has been closed by `close` or `take_inner`
function is_closed(reader)::Bool
    err = reader.error
    return err !== nothing && err.kind == XAMErrors.closed_stream
end

# Errors are sticky until the reader is seeked, except if it's closed
function clear_error!(reader)
    err = reader.error
    if err !== nothing && err.kind != XAMErrors.closed_stream
        reader.error = nothing
    end
    return nothing
end

# TODO: Errors in hot functions are thrown by `@noinline` helpers like `throw_invalid_value`,
# since constructing an error inline makes the function set up a GC frame and bloats it.
# https://github.com/JuliaLang/julia/pull/64732 makes the compiler outline such error paths.
# If it lands, and the minimum supported Julia version includes it, the helpers can be
# inlined again. However, the PR only outlines from functions that are then small enough
# to inline, so check the generated code of each function before removing its helper,
# e.g. `replace_region!` and `set_query_name!` may be too large.

include("flags.jl")
include("stringvec.jl")
include("header.jl")
include("references.jl")
include("header_edit.jl")
include("qualityscores.jl")
include("index/binning.jl")
include("sam/record.jl")
include("sam/reader.jl")
include("bam/record.jl")
include("bam/mutation.jl")
include("bam/sequence.jl")
include("bam/reader.jl")
include("conversion.jl")
include("sam/writer.jl")
include("bam/writer.jl")

"""
Alias for Union{SAMRecord, BAMRecord}
"""
const XAMRecord = Union{SAMRecord, BAMRecord}

"""
    aux_data(record::XAMRecord)

Return a read-only `XAMAuxData.SAM.Auxiliary` or `XAMAuxData.BAM.Auxiliary` view.
Scanning all fields for malformed structure or duplicate tags takes linear time.
On failure return `XAMError(XAMErrors.invalid_aux_data)`. Invalid values are
returned as `XAMAuxData.Error` when loaded. Use `isvalid` to check all values.

The view aliases the record and is invalidated by mutation or reuse.
See also [`mutable_aux_data`](@ref), [`try_get_aux`](@ref), [`aux_data_unchecked`](@ref).
"""
function aux_data(record::XAMRecord)
    aux = aux_data_unchecked(record)
    return is_well_formed(aux) ? aux : XAMError(XAMErrors.invalid_aux_data)
end

"""
    aux_data_unchecked(record::XAMRecord)

Return the read-only view from [`aux_data`](@ref) without checking its structure.
Accessing malformed data may throw or return incorrect values.
"""
function aux_data_unchecked end

"""
    mutable_aux_data(record::XAMRecord)

Like [`aux_data`](@ref), returning a mutable auxiliary on success. Edits through
this view modify the record. Obtain a fresh view after other record mutations.
Editing tags may invalidate previously loaded values. In BAM, leave the `CG`
tag holding a long CIGAR to [`set_cigar!`](@ref).
"""
function mutable_aux_data(record::XAMRecord)
    aux = mutable_aux_data_unchecked(record)
    return is_well_formed(aux) ? aux : XAMError(XAMErrors.invalid_aux_data)
end

"""
    try_get_aux(record::XAMRecord, key)

Return the first value for `key`, `nothing` if absent, or an `XAMAuxData.Error`
if the value is invalid or malformed data prevents the lookup. Like
`XAMAuxData.try_get`, stop at the first match without checking for duplicates
or malformed trailing fields. A returned view aliases the record.
"""
try_get_aux(record::XAMRecord, key) = XAMAuxData.try_get(aux_data_unchecked(record), key)

"""
Alias for Union{SAMReader, BAMReader}
"""
const XAMReader = Union{SAMReader, BAMReader}

"""
    query_name(record::XAMRecord)::Union{Nothing, AbstractString}

Return the query name (QNAME) of `record`, or `nothing` if the data
is not available.

The name is returned as a UTF-8 encoded `AbstractString`.

!!! warning
    The returned string aliases the record. Mutating the record will
    invalidate the string.
"""
function query_name end

"""
    reference_name(record::XAMRecord)::Union{Nothing, AbstractString}

Return the reference name (RNAME) of `record`, or `nothing` if the data
is not available.

The name is returned as a UTF-8 encoded `AbstractString`.

For `SAMRecord`, this function does _not_ validate that the reference
name is present in the SAM header.

!!! warning
    For `SAMRecord`, this aliases the record, whereas for `BAMRecord`,
    the data aliases the `References` of the record.
    Mutating the underlying record will invalidate the string if returned
    from a `SAMRecord`
"""
function reference_name end

"""
    next_reference_name(record::XAMRecord)::Union{Nothing, AbstractString}

Return the reference name of the next segment in the template (RNEXT) of `record`,
or `nothing` if the data is not available.

The name is returned as a UTF-8 encoded `AbstractString`.

!!! warning
    For `SAMRecord`, this aliases the record, whereas for `BAMRecord`,
    the data aliases the `References` of the record.
    Mutating the underlying record will invalidate the string if returned
    from a `SAMRecord`
"""
function next_reference_name end

"""
    reference_length(record::BAMRecord)::Union{Nothing, Int}

Return the length of the reference that `record` is mapped to, or `nothing`
if the record is not mapped.
"""
function reference_length end

"""
    left_position(record::XAMRecord)::Union{Nothing, Int}

Return the 1-based leftmost (i.e. 5' of the reference) mapped position
of `record`, or `nothing` if the data is not available.
"""
function left_position end

"""
    next_position(record::XAMRecord)::Union{Nothing, Int}

Return the 1-based leftmost position of the next segment in the template (PNEXT)
of `record`, or `nothing` if the data is not available.

See also: [`next_reference_name`](@ref), [`left_position`](@ref)
"""
function next_position end

"""
    mapping_quality(record::XAMRecord)::Union{Nothing, Int}

Return the mapping quality (MAPQ) of `record`, in `0:254`, or `nothing` if it is
not available (stored as 255).
"""
function mapping_quality end

"""
    template_length(record::XAMRecord)::Union{Nothing, Int}

Return the observed template length (TLEN) of `record`, or `nothing` if it is
not available (stored as 0). It is positive for the leftmost segment of the template,
and negative for the rightmost.
"""
function template_length end

"""
    cigar(record::SAMRecord)::Union{Nothing, CIGAR, XAMError}
    cigar(record::BAMRecord)::Union{Nothing, BAMCIGAR, XAMError}

Get the `cigar` of `record` as a `CIGARStrings.CIGAR` or
`CIGARStrings.BAMCIGAR`, or return `nothing` if the data is not available,
or an `XAMError` of kind `XAMErrors.invalid_cigar` if the cigar is malformed,
with the `CIGARStrings.CIGARError` stored in its `wrapped_error` property.
If the record has a sequence, and the query length of the cigar differs from
the length of the sequence, return an `XAMError` of kind
`XAMErrors.cigar_query_length_mismatch`.

The CIGAR is not cached: Each call validates the underlying data,
which is O(n) in the number of CIGAR operations. To use the CIGAR more than once,
hold on to the returned value.

!!! warning
    The returned `AbstractCIGAR` object aliases the record.
    Mutating the record will invalidate the cigar.
"""
function cigar end

"""
    flags(record::XAMRecord)::SAMFlags

Get the flags of `record`.
"""
flags(x::XAMRecord) = x.flags

"""
    is_mapped(record::XAMRecord)::Bool

Check if the flags of `record` contain `SAMFlag.UNMAP`.
"""
is_mapped(x::XAMRecord) = !in(UNMAP, flags(x))

"""
    is_first(record::XAMRecord)::Bool

Check if the flags of `record` contain `SAMFlag.READ1`.
"""
is_first(x::XAMRecord) = in(READ1, flags(x))

"""
    is_last(record::XAMRecord)::Bool

Check if the flags of `record` contain `SAMFlag.READ2`.
"""
is_last(x::XAMRecord) = in(READ2, flags(x))

"""
    get_header(::SAMReader)::SAMHeader
    get_header(::BAMReader)::Union{SAMHeader, XAMError}

Get the header of the reader.

For a `BAMReader`, the reference sequences are read from the binary part of the
header (see [`references`](@ref)), so the text header is not needed to read records.
If the text header is malformed, or its `@SQ` lines do not match the binary references,
this returns an `XAMError`, and the records can still be read.
This can not happen if the reader was constructed with `strict_header = true`.
"""
function get_header end

"""
    mapping_span(record::XAMRecord)::Union{Nothing, UnitRange{Int}, XAMError}
    mapping_span(record::XAMRecord, cigar::Union{CIGAR, BAMCIGAR})::Union{Nothing, UnitRange{Int}}

Return the 1-based positions in the reference that `record` is mapped to,
or `nothing` if the position or CIGAR is not available, or the error
returned by [`cigar`](@ref) if the CIGAR is invalid.

E.g. a record with CIGAR `10M100S` mapping to reference position 5
would map to `5:14`.

The one-argument method loads the CIGAR with [`cigar`](@ref), which is O(n) in the
number of CIGAR operations. If the CIGAR of `record` has already been loaded,
pass it as the second argument to avoid loading it again.
The two-argument method is equivalent to:

```julia
function mapping_span(record, cigar)
    left = left_position(record)
    left === nothing && return nothing
    return left:(left + CIGARStrings.ref_length(cigar) - 1)
end
```
"""
function mapping_span(record::XAMRecord)::Union{Nothing, UnitRange{Int}, XAMError}
    left_position(record) === nothing && return nothing
    cig = cigar(record)
    cig === nothing && return nothing
    cig isa XAMError && return cig
    return mapping_span(record, cig)
end

function mapping_span(record::XAMRecord, cigar::Union{CIGAR, BAMCIGAR})::Union{Nothing, UnitRange{Int}}
    left = @something left_position(record) return nothing
    return left:(left + CIGARStrings.ref_length(cigar) - 1)
end

"""
    MappingBlocks{C <: Union{CIGAR, BAMCIGAR}}

Lazy iterator of `UnitRange{Int}` returned by [`mapping_blocks`](@ref).
This type may be referred to in stable code, but its API is defined by
`mapping_blocks`.
"""
struct MappingBlocks{C <: Union{CIGAR, BAMCIGAR}}
    blocks::CIGARStrings.AlignedBlocks{C}
    # Zero-based leftmost position
    offset::Int
end

Base.IteratorSize(::Type{<:MappingBlocks}) = Base.SizeUnknown()
Base.eltype(::Type{<:MappingBlocks}) = UnitRange{Int}

function Base.iterate(x::MappingBlocks, state...)
    (block, new_state) = @something iterate(x.blocks, state...) return nothing
    # Blocks are never empty, so this skips the branch in the `UnitRange` constructor
    range = reinterpret(UnitRange{Int}, (first(block) + x.offset, last(block) + x.offset))
    return (range, new_state)
end

"""
    mapping_blocks(record::XAMRecord)::Union{Nothing, MappingBlocks, XAMError}
    mapping_blocks(record::XAMRecord, cigar::Union{CIGAR, BAMCIGAR}, along::CIGARStrings.Coordinate=CIGARStrings.aln)::Union{Nothing, MappingBlocks}

Return a lazy, non-allocating iterator of `UnitRange{Int}` with the blocks of 1-based
reference positions that `record` is mapped to, or `nothing` if the position or
CIGAR is not available, or the error returned by [`cigar`](@ref) if the CIGAR is invalid.

The blocks are those of `CIGARStrings.aligned_blocks(CIGARStrings.ref, along, cigar)`,
offset by the [`left_position`](@ref) of `record`. In short:
* With `along = CIGARStrings.aln`, the default, blocks are split by `N` operations
  (usually introns), but not by deletions. This is the same as BED12 blocks from
  `bedtools bamtobed -split`, and is useful for computing read depth.
* With `along = CIGARStrings.query`, blocks are split by both `N` and deletions.

Unlike pysam's `get_blocks`, blocks are never split by insertions.
The blocks lie within [`mapping_span`](@ref), and are sorted, non-empty and non-adjacent.

E.g. a record with CIGAR `2M1D2M5N3M`, mapping to reference position 10,
has the blocks `[10:14, 20:22]` along `aln`, and `[10:11, 13:14, 20:22]` along `query`.

As for [`mapping_span`](@ref), pass an already loaded CIGAR as the second argument to
avoid loading it again.
"""
function mapping_blocks(record::XAMRecord)::Union{Nothing, MappingBlocks, XAMError}
    left_position(record) === nothing && return nothing
    cig = cigar(record)
    cig === nothing && return nothing
    cig isa XAMError && return cig
    return mapping_blocks(record, cig)
end

function mapping_blocks(
        record::XAMRecord,
        cigar::C,
        along::CIGARStrings.Coordinate = CIGARStrings.aln,
    )::Union{Nothing, MappingBlocks{C}} where {C <: Union{CIGAR, BAMCIGAR}}
    left = @something left_position(record) return nothing
    return MappingBlocks{C}(CIGARStrings.aligned_blocks(CIGARStrings.ref, along, cigar), left - 1)
end

"""
    try_sequence(::Type{LongDNA{4}}, rec::BAMRecord)::Union{Nothing, HasEq, LongDNA{4}}

Get the sequence of `rec` as a `LongDNA{4}` biosequence.

This function returns `nothing` if the sequence is missing (i.e. if `sequence(rec)`
would return `nothing`)

This function returns `XAM2.HasEq()` if the sequence contains a `=`. In this case,
use the method `sequence(::LongDNA{4}, ::BAMRecord, ::BioSequence{<:DNAAlphabet})`.

!!! note
    This function requires `BioSequences` to be loaded
"""
function try_sequence end

end # module XAM2
