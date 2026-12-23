"""
    mutable struct BAMReader{T <: AbstractBufReader}

Lazy reader of BAM files.

A `BAMReader` iterates over `BAMRecord`s.
The header can be obtained with [`get_header`](@ref), and the reference
sequences with [`references`](@ref).

    BAMReader(
        io::IO;
        copy::Bool = true,
        n_workers::Int = Threads.nthreads(),
        strict_header::Bool = false,
    )::BAMReader

    BAMReader(reader::AbstractBufReader; copy::Bool = true, strict_header::Bool = false)

An `IO` supplies BGZF-compressed data and is wrapped in a `BGZFLib.BGZFReader`.
An `AbstractBufReader` supplies BAM bytes directly. Pass a `BGZFLib.SyncBGZFReader`
for synchronous decompression or a `BufferIO.BufReader` for uncompressed BAM.
For a buffered source of compressed bytes, wrap it in a BGZF reader first.
Both constructors read and validate the header.

The reader takes ownership of its input. Do not mutate the input while the
reader owns it. Closing the reader closes its input.
To obtain the inner reader, use `BufferIO.take_inner(::BAMReader)`.

If the binary header is malformed, an `XAMError` is thrown.
See [`XAM2.try_init`](@ref) for a version that returns the error instead.
If construction fails, `io` (or `reader`) is not closed, and remains owned by the caller.
Its position is then unspecified.
By default, a malformed text header, or one whose `@SQ` lines disagree with the
binary references, does not prevent reading records, see [`get_header`](@ref).
If `strict_header` is `true`, such a header is instead an error when constructing
the reader, so `get_header` is guaranteed to return a `SAMHeader`.
See also [`XAM2.try_validate`](@ref).

Both BGZF readers support `seek(reader, offset::VirtualOffset)`, for example to
the `offset` of an `XAMError`. Seeking to an offset outside
the file, or to a block offset outside its block, throws a `BGZFLib.BGZFError`.

`XAM2.try_init` and `XAM2.try_read!` return malformed BGZF compression as an
`XAMError` of kind `XAMErrors.bgzf_error`. Errors from
the underlying IO are thrown.

If `copy` is `false`, every record returned by iterating the reader or from
`XAM2.try_read!` will be the same record, overwritten in-place. This improves
efficiency, but new records will invalidate every previous one.
To prevent aliasing, `copy` can be called manually on records.

The number of decompressing worker tasks is set by `n_workers`, which must be at least 1.
"""
mutable struct BAMReader{T <: AbstractBufReader}
    const reader::T
    const refs::References
    # The text header, or the error from parsing it. It's not needed to read records,
    # since the canonical information needed can be found in the References
    const header::Union{SAMHeader, XAMError}
    # Cache the first record position for BGZF readers.
    const offset_first_record::Union{Nothing, VirtualOffset}
    const copy::Bool
    const record::BAMRecord
    error::Union{Nothing, XAMError}
end

const BGZFSource = Union{BGZFReader, SyncBGZFReader}

bam_offset(reader::BGZFSource) = virtual_position(reader)
bam_offset(::AbstractBufReader) = nothing

function try_init(
        ::Type{BAMReader},
        reader::T;
        copy::Bool = true,
        strict_header::Bool = false,
    )::Union{BAMReader{T}, XAMError} where {T <: AbstractBufReader}
    # The reader only takes ownership of `reader` on success, so it's not closed on failure
    buffer = UInt8[]
    parsed = parse_bam_header!(reader, buffer)
    parsed isa XAMError && return parsed
    (; header, refs) = parsed
    strict_header && header isa XAMError && return header
    vo_at_first_record = bam_offset(reader)
    record = new_bam_record(refs, buffer)
    return BAMReader{T}(reader, refs, header, vo_at_first_record, copy, record, nothing)
end

function try_init(
        ::Type{BAMReader},
        io::IO;
        copy::Bool = true,
        n_workers::Int = Threads.nthreads(),
        strict_header::Bool = false,
    )::Union{BAMReader, XAMError}
    # If the constructor throws, it has not spawned any workers, so there is nothing to clean up
    bgzf = BGZFReader(io; n_workers)
    # We own `bgzf`, but the caller owns `io`, so on failure, stop the workers of `bgzf`
    # without closing `io`.
    result = try
        try_init(BAMReader, bgzf; copy, strict_header)
    catch
        BufferIO.take_inner(bgzf)
        rethrow()
    end
    result isa XAMError && BufferIO.take_inner(bgzf)
    return result
end

get_header(reader::BAMReader) = reader.header
references(reader::BAMReader) = reader.refs

Base.IteratorSize(::Type{<:BAMReader}) = Base.SizeUnknown()
Base.eltype(::Type{<:BAMReader}) = BAMRecord

function Base.iterate(reader::BAMReader, _::Nothing = nothing)
    result = try_read!(reader)
    result === nothing && return nothing
    isa(result, XAMError) && throw(result)
    return (result, nothing)
end

function seek_first_record(reader::BAMReader{<:BGZFSource})
    return seek(reader, reader.offset_first_record::VirtualOffset)
end

function Base.seek(reader::BAMReader{<:BGZFSource}, offset::VirtualOffset)
    # After `take_inner`, the `BGZFReader` is still open, but is no longer owned by `reader`
    is_closed(reader) && throw(IOError(IOErrorKinds.ClosedIO))
    # Seeking fills the buffer, which may fail on malformed BGZF data. Then, the error
    # is returned on the next read, as if reading from `offset` failed.
    result = catch_data_error(() -> seek(reader.reader, offset))
    reset!(reader.record)
    clear_error!(reader)
    if result isa BGZFError
        reader.error = XAMError(result; offset)
    end
    return reader
end

# Fill `nbytes` of the header into `buffer`, or return the error.
function fill_header_bytes!(reader::AbstractBufReader, buffer::Vector{UInt8}, nbytes::Int)::Union{ImmutableMemoryView{UInt8}, XAMError}
    result = fill_bytes_to_data!(reader, buffer, nbytes)
    result === nothing && return XAMError(XAMErrors.header_truncated)
    result isa BGZFError && return XAMError(result)
    return result
end

function parse_bam_header!(
        reader::AbstractBufReader,
        buffer::Vector{UInt8}
    )::Union{XAMError, @NamedTuple{header::Union{SAMHeader, XAMError}, refs::References}}

    memview = fill_header_bytes!(reader, buffer, 8)
    memview isa XAMError && return memview

    magic = inbounds_load_le(UInt32, memview, 1)
    magic == 0x014d4142 || return XAMError(XAMErrors.header_bad_magic_bytes)

    l_text = inbounds_load_le(UInt32, memview, 5)
    l_text > typemax(Int32) % UInt32 && return XAMError(XAMErrors.header_top_bit_set)

    memview = fill_header_bytes!(reader, buffer, l_text % Int + 4)
    memview isa XAMError && return memview

    # The text may be padded with null bytes, which are not part of the header.
    # Copy the header because we need to store the data in the reader.
    text_len = something(findlast(!iszero, @inbounds(memview[1:(end - 4)])), 0)
    header_view = copy(@inbounds(memview[1:text_len]))

    # Errors in the text header are stored, not returned, since it's not needed to read
    # records.
    header = try_parse_header(header_view)
    stringvec = StringVec()
    reflens = Int32[]

    n_ref = inbounds_load_le(UInt32, memview, l_text % Int + 1)
    n_ref > typemax(Int32) % UInt32 && return XAMError(XAMErrors.header_top_bit_set)

    for _ in 1:(n_ref % Int)
        memview = fill_header_bytes!(reader, buffer, 4)
        memview isa XAMError && return memview

        # Name length includes the trailing null byte
        l_name = inbounds_load_le(UInt32, memview, 1)
        in(l_name, 2:(typemax(Int32) % UInt32)) || return XAMError(XAMErrors.invalid_reference)
        l_name = l_name % Int

        memview = fill_header_bytes!(reader, buffer, l_name + 4)
        memview isa XAMError && return memview

        @inbounds(memview[l_name]) == 0x00 || return XAMError(XAMErrors.invalid_reference)
        # The offsets of `StringVec` are `UInt32`
        if length(stringvec.data) + l_name - 1 > typemax(UInt32)
            return XAMError(XAMErrors.invalid_reference)
        end
        push_codeunits!(stringvec, @inbounds memview[1:(l_name - 1)])

        l_ref = inbounds_load_le(Int32, memview, l_name + 1)
        push!(reflens, l_ref)
    end

    refs = try_build_references(stringvec, reflens)
    refs isa XAMErrorKind && return XAMError(refs)
    # The binary references are used for records, and the text header must not disagree
    if header isa SAMHeader
        header = @something try_validate(header, refs) header
    end
    return @NamedTuple{header::Union{SAMHeader, XAMError}, refs::References}((header, refs))
end

function fill_bytes_to_data!(reader::BAMReader, nbytes::Int)::Union{ImmutableMemoryView{UInt8}, Nothing, BGZFError}
    return fill_bytes_to_data!(reader.reader, reader.record.data, nbytes)
end

# Return the first `nbytes` of `data`, after copying them from `reader`.
# Return `nothing` if `reader` is EOF before that, or a `BGZFError` if the BGZF data
# is malformed.
function fill_bytes_to_data!(reader::AbstractBufReader, data::Vector{UInt8}, nbytes::Int)::Union{ImmutableMemoryView{UInt8}, Nothing, BGZFError}
    length(data) < nbytes && resize!(data, nbytes)
    remaining = MemoryView(data)[1:nbytes]
    while !isempty(remaining)
        buffer = try_get_nonempty_buffer(reader)
        buffer isa BGZFError && return buffer
        buffer === nothing && return nothing
        mn = min(length(buffer), length(remaining))
        @assert mn > 0
        @assert mn <= length(buffer)
        slice = @inbounds buffer[1:mn]
        copyto!(remaining, slice)
        consume(reader, mn)
        remaining = @inbounds remaining[(mn + 1):end]
    end
    return @inbounds ImmutableMemoryView(data)[1:nbytes]
end

# Like `BufferIO.get_nonempty_buffer`, but return a `BGZFError` on malformed BGZF data.
# The buffer is only filled when empty, which is about once per BGZF block, so the cost
# of `try` in `try_fill_buffer` is negligible.
function try_get_nonempty_buffer(reader::AbstractBufReader)::Union{Nothing, ImmutableMemoryView{UInt8}, BGZFError}
    buffer = get_buffer(reader)::ImmutableMemoryView{UInt8}
    isempty(buffer) || return buffer
    result = try_fill_buffer(reader)
    result isa BGZFError && return result
    buffer = get_buffer(reader)::ImmutableMemoryView{UInt8}
    return isempty(buffer) ? nothing : buffer
end

# Fill the buffer, returning malformed BGZF data as a value. See `catch_data_error`.
try_fill_buffer(reader::AbstractBufReader) = catch_data_error(() -> fill_buffer(reader))

# Call `f()`, returning a `BGZFError` from malformed BGZF data as a value, and
# propagating other exceptions, e.g. from the underlying IO.
# After a `BGZFError`, the `BGZFReader` is in an error state until it is seeked.
# TODO: Remove this when BufferIO supports errors as values.
@noinline function catch_data_error(f)
    return try
        f()
    catch e
        (e isa BGZFError && is_data_error(e)) || rethrow()
        e
    end
end

Base.isopen(x::BAMReader) = !is_closed(x) && isopen(x.reader)

function BAMReader(reader::AbstractBufReader; copy::Bool = true, strict_header::Bool = false)
    result = try_init(BAMReader, reader; copy, strict_header)
    result isa XAMError && throw(result)
    return result
end

function BAMReader(
        io::IO;
        copy::Bool = true,
        n_workers::Int = Threads.nthreads(),
        strict_header::Bool = false,
    )
    result = try_init(BAMReader, io; copy, n_workers, strict_header)
    result isa XAMError && throw(result)
    return result
end


function BAMReader(f::Function, args::Vararg{Any, N}; kwargs...) where {N}
    reader = BAMReader(args...; kwargs...)
    return try
        f(reader)
    finally
        close(reader)
    end
end

function Base.show(io::IO, reader::BAMReader)
    print(io, '<')
    summary(io, reader)
    return print(io, '>')
end

function Base.show(io::IO, ::MIME"text/plain", reader::BAMReader)
    summary(io, reader)
    print(io, isopen(reader) ? " (open)" : " (closed)")
    print(io, "\n  Copy records: ", reader.copy)
    return print(io, "\n  References: ", length(reader.refs))
end

# Closing twice is a no-op, so that closing after `take_inner` does not close the
# taken reader, e.g. in the `do`-block form of `BAMReader`.
function Base.close(reader::BAMReader)
    is_closed(reader) && return nothing
    reader.error = XAMError(XAMErrors.closed_stream)
    return close(reader.reader)
end

"""
    virtual_position(reader::BAMReader)::VirtualOffset

For either BGZF reader, get the virtual offset of the next record or of the
end of the file at EOF. Seeking to this offset resumes reading from that record.
After `reader` has returned an error, the position is unspecified.

If the next record starts at the beginning of a BGZF block, the offset may instead be the
end of the previous block, which is equivalent when seeking, and vice versa.

Throw an `IOError` of kind `ClosedIO` if `reader` is closed.
"""
function BGZFLib.virtual_position(reader::BAMReader{<:BGZFSource})
    # After `take_inner`, the `BGZFReader` is still open, but is no longer owned by `reader`
    is_closed(reader) && throw(IOError(IOErrorKinds.ClosedIO))
    return virtual_position(reader.reader)
end

"""
    BufferIO.take_inner(reader::BAMReader{T})::T

Close `reader` and return its inner buffered reader without closing it.
It supplies decompressed BAM data and is positioned after the last
record read by `reader`, or at the first record if no records were read.
After `reader` returned an error, its position is unspecified.

Calling this on an already closed `reader` throws a `BufferIO.IOError` of kind `ClosedIO`.
"""
function BufferIO.take_inner(reader::BAMReader)
    is_closed(reader) && throw(IOError(IOErrorKinds.ClosedIO))
    reader.error = XAMError(XAMErrors.closed_stream)
    return reader.reader
end

function unsafe_load_fixed_fields(record::BAMRecord, buffer::ImmutableMemoryView{UInt8})
    GC.@preserve record buffer begin
        dst = Ptr{UInt8}(pointer_from_objref(record)) + FIXED_BAM_OFFSET
        @ccall memcpy(
            dst::Ptr{Cchar},
            pointer(buffer)::Ptr{Cchar},
            (BAM_FIXED_BYTES % UInt)::Csize_t,
        )::Cvoid
    end
    return nothing
end

"""
    XAM2.try_read!(reader::BAMReader)::Union{BAMRecord, Nothing, XAMError}

Attempt to read the next record of `reader`, similar to iterating the reader.
If the reader is EOF, return `nothing`.
If the next record is malformed, return an `XAMError`. For BGZF readers, its
`offset` is the virtual offset of the record start. Otherwise it is `nothing`.
Once this function returns an `XAMError`, subsequent calls to this function
will return the same error until the reader is closed or seeked.

The structure of the record is validated, e.g. that its fields fit in the record,
and that its reference IDs and positions are in bounds. The content of variable-length
fields, e.g. the CIGAR, is validated when it is accessed.

This function does not throw if the reader's data is malformed.
"""
function try_read!(x::BAMReader)::Union{BAMRecord, Nothing, XAMError}
    isnothing(x.error) || return x.error

    # Check if EOF and return that error if so
    buffer = try_get_nonempty_buffer(x.reader)
    # The malformed block is where the next record starts, so seeking there reproduces
    # the error.
    buffer isa BGZFError && return fail_read!(x, XAMError(buffer; offset = block_start(buffer)))
    isnothing(buffer) && return nothing
    # Since the buffer is non-empty, this is in the block containing the record's start
    offset = bam_offset(x.reader)

    record = x.record

    # Read the block size, and the fixed-length fields into the record
    memview = fill_bytes_to_data!(x, 4 + BAM_FIXED_BYTES)
    memview isa ImmutableMemoryView || return fail_read!(x, fill_error(memview, offset))
    stored_block_size = inbounds_load_le(UInt32, memview, 1)
    unsafe_load_fixed_fields(record, @inbounds memview[5:end])
    # Clear undefined flag bits, which `SAMFlags` must not have
    record.flags = SAMFlags(Integer(record.flags))
    err = check_fixed_fields(record, stored_block_size)
    err === nothing || return fail_read!(x, XAMError(err; offset))

    data_len = (stored_block_size - UInt32(BAM_FIXED_BYTES)) % Int
    if x.copy
        # Allocate after checking the fixed fields, so obviously malformed records are
        # rejected without allocating. A malformed block size may still pass the check
        # and allocate up to 4 GiB, but the pages are only touched as data is read.
        new = new_uninitialized_record(x.refs, Vector{UInt8}(undef, data_len))
        copy_fixed_fields!(new, record)
        reset!(record)
        record = new
    end

    # Read all the variable length fields. For the reader's record, this overwrites the
    # fixed field bytes, which we have already moved into the integer fields of the struct
    memview = fill_bytes_to_data!(x.reader, record.data, data_len)
    memview isa ImmutableMemoryView || return fail_read!(x, fill_error(memview, offset))
    resize!(record.data, data_len)
    @inbounds(record.data[record.l_read_name]) == 0x00 ||
        return fail_read!(x, XAMError(XAMErrors.invalid_read_name; offset))
    return record
end

# Set the reader's sticky error, and reset its record, since a failed read
# may leave the record in a state that violates its invariants.
@noinline function fail_read!(x::BAMReader, err::XAMError)::XAMError
    reset!(x.record)
    x.error = err
    return err
end

# The error when a record could not be read in full, where `offset` is the start of
# the record.
function fill_error(result::Union{Nothing, BGZFError}, offset::Union{Nothing, VirtualOffset})::XAMError
    return if result === nothing
        XAMError(XAMErrors.truncated_file; offset)
    else
        XAMError(result; offset)
    end
end

# The virtual offset of the start of the block of a BGZF error, if known
function block_start(e::BGZFError)::Union{Nothing, VirtualOffset}
    file_offset = e.file_offset
    return file_offset === nothing ? nothing : VirtualOffset(file_offset, 0)
end

# Check the structural invariants of `record` that only depend on its fixed fields,
# see the comment in the definition of `BAMRecord`.
# Valid 0-based positions in BAM, where -1 means missing
const BAM_POSITIONS = Int32(-1):(typemax(Int32) - Int32(1))

function check_fixed_fields(record::BAMRecord, stored_block_size::UInt32)::Union{Nothing, XAMErrorKind}
    # The block size includes the fixed fields after the block size field.
    stored_block_size < BAM_FIXED_BYTES && return XAMErrors.invalid_block_length
    data_len = (stored_block_size - UInt32(BAM_FIXED_BYTES)) % Int
    iszero(record.l_read_name) && return XAMErrors.invalid_read_name
    n_refs = length(record.refs)
    is_valid_reference_id(record.refID, n_refs) || return XAMErrors.invalid_reference_id
    is_valid_reference_id(record.next_refID, n_refs) || return XAMErrors.invalid_reference_id
    in(record.pos, BAM_POSITIONS) || return XAMErrors.invalid_position
    in(record.next_pos, BAM_POSITIONS) || return XAMErrors.invalid_next_position
    # Computed as Int, so it can't overflow
    l_seq = record.l_seq % Int
    min_len = record.l_read_name % Int + 4 * (record.n_cigar_op % Int) + cld(l_seq, 2) + l_seq
    min_len > data_len && return XAMErrors.invalid_block_length
    return nothing
end
