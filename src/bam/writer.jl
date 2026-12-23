"""
    mutable struct BAMWriter{T <: AbstractBufWriter}

Writer of BAM files.

    BAMWriter(
        io::Union{IO, AbstractBufWriter},
        header::SAMHeader,
        refs::References = References(header);
        n_workers::Int = min(4, Threads.nthreads()),
        compress_level::Int = 6,
    )::BAMWriter

    BAMWriter(bgzf::BGZFWriter, header::SAMHeader, refs::References = References(header))

Construct a `BAMWriter` writing to `io`, by wrapping `io` in a `BGZFLib.BGZFWriter`.
The header and references are written immediately.
Closing the resulting writer will close `io`.
To obtain the `BGZFWriter` without closing it, use `BufferIO.take_inner(::BAMWriter)`.

The text of `header` is written verbatim. If `header` contains `@SQ` lines, they must
match `refs`, else an `ArgumentError` is thrown. If `refs` is not passed, it is
created from the `@SQ` lines of `header`.

When writing a record, its reference IDs are translated from the record's references
to the writer's references by reference name. Translation is skipped if the record
and the writer share the same `References` object, e.g. when constructing the writer
with `BAMWriter(io, get_header(reader), references(reader))`, or if the two
`References` have identical content.
A record cannot be written if its reference is not present in the writer's
references, or if the reference has a different length in the writer.
See [`XAM2.try_write`](@ref).

# Examples
```julia
BAMReader(open("in.bam")) do reader
    # The text header of a BAM file may be malformed, see `get_header`
    header = get_header(reader)
    header isa XAMError && throw(header)
    BAMWriter(open("out.bam", "w"), header, references(reader)) do writer
        for record in reader
            is_mapped(record) && write(writer, record)
        end
    end
end
```
"""
mutable struct BAMWriter{T <: AbstractBufWriter}
    const writer::BGZFWriter{T}
    const refs::References
    # Scratch space for converting SAM records using the destination references.
    const record::BAMRecord
    # A Record stores a Reference, but what do we do if the Reference of the record
    # does not match the one in this writer?
    # Solution: Translate the reference, then cache the translated reference in this
    # field. This amortizes translation of writes of many reads from a different Reference.
    # A map of `nothing` means the source has the same content as `refs`.
    # The `last_*` fields is a single-element cache in front of `maps`.
    last_src::Union{Nothing, References}
    last_map::Union{Nothing, Vector{Int32}}
    const maps::IdDict{References, Union{Nothing, Vector{Int32}}}
    # Set by `close` and `take_inner`. After `take_inner`, `writer` is still open,
    # but no longer owned by this writer.
    closed::Bool
end

references(writer::BAMWriter) = writer.refs

BAMRecord(io::Union{BAMReader, BAMWriter}) = BAMRecord(references(io))

function BAMWriter(
        io::Union{AbstractBufWriter, IO},
        header::SAMHeader,
        refs::References = References(header);
        n_workers::Int = min(4, Threads.nthreads()),
        compress_level::Int = 6,
    )
    # Check before creating the BGZF writer, so we don't leak it if this throws
    check_writer_header(header, refs)
    bgzf = BGZFWriter(io; n_workers, compress_level)
    return BAMWriter(bgzf, header, refs)
end

function BAMWriter(
        writer::BGZFWriter{T},
        header::SAMHeader,
        refs::References = References(header),
    ) where {T}
    check_writer_header(header, refs)
    header_text = MemoryView(header)

    # Write magic bytes BAM\1
    store(writer, 0x014d4142, LittleEndian())
    store(writer, length(header_text) % UInt32, LittleEndian())
    write(writer, header_text)
    store(writer, length(refs) % UInt32, LittleEndian())

    # Write reference sequences
    for ref in refs
        cu = codeunits(ref.name)
        store(writer, (length(cu) + 1) % UInt32, LittleEndian())
        write(writer, cu)
        write(writer, 0x00)
        store(writer, ref.length % UInt32, LittleEndian())
    end

    maps = IdDict{References, Union{Nothing, Vector{Int32}}}()
    return BAMWriter{T}(writer, refs, BAMRecord(refs), nothing, nothing, maps, false)
end


function check_writer_header(header::SAMHeader, refs::References)::Nothing
    if length(MemoryView(header)) > typemax(Int32)
        throw(ArgumentError("Header must be 2147483647 bytes or shorter"))
    end
    check_header_references(header, refs)
    return nothing
end

function BAMWriter(f::Function, args::Vararg{Any, N}; kwargs...) where {N}
    writer = BAMWriter(args...; kwargs...)
    return try
        f(writer)
    finally
        close(writer)
    end
end

function Base.show(io::IO, writer::BAMWriter)
    print(io, '<')
    summary(io, writer)
    return print(io, '>')
end

function Base.show(io::IO, ::MIME"text/plain", writer::BAMWriter)
    summary(io, writer)
    print(io, isopen(writer) ? " (open)" : " (closed)")
    return print(io, "\n  References: ", length(writer.refs))
end

# Closing twice is a no-op, so that closing after `take_inner` does not close the
# taken writer, e.g. in the `do`-block form of `BAMWriter`.
function Base.close(writer::BAMWriter)
    writer.closed && return nothing
    writer.closed = true
    return close(writer.writer)
end

function Base.flush(writer::BAMWriter)
    writer.closed && throw(IOError(IOErrorKinds.ClosedIO))
    return flush(writer.writer)
end

Base.isopen(writer::BAMWriter) = !writer.closed && isopen(writer.writer)

"""
    BufferIO.take_inner(writer::BAMWriter{T})::BGZFWriter{T}

Close `writer` and take its `BGZFLib.BGZFWriter`, without closing or flushing it.
This is the `BGZFWriter` `writer` was constructed from, or the one it created when
constructed from an `io`.
Records are written directly to the `BGZFWriter`, so it contains everything written
to `writer`. Closing the `BGZFWriter` completes the BAM file by writing the BGZF EOF block,
unless it was created with `append_empty = false`. It can also be passed to
`BufferIO.take_inner` to get the underlying writer without closing it.

Calling this on an already closed `writer` throws a `BufferIO.IOError` of kind `ClosedIO`.
After this, writing to `writer` throws the same error, and `close(writer)` does nothing.

# Examples
```julia
buffer = IOBuffer()
writer = BAMWriter(buffer, header)
write(writer, record)
bgzf = BufferIO.take_inner(writer)
# Write the remaining data and the EOF block, without closing `buffer`
flush(BufferIO.take_inner(bgzf))
bam_bytes = take!(buffer)
```
"""
function BufferIO.take_inner(writer::BAMWriter)
    writer.closed && throw(IOError(IOErrorKinds.ClosedIO))
    writer.closed = true
    return writer.writer
end

"""
    XAM2.try_write(writer::BAMWriter, record::Union{SAMRecord, BAMRecord})::Union{Int, XAMError}

Write `record` to `writer`, and return the number of bytes written.
If the record can't be written, write nothing, and return an `XAMError`. This happens if:
* The reference or next reference of `record` is not present in `writer`,
  or has a different length in `writer`.
* The CIGAR of `record` is malformed, or doesn't match the sequence length,
  see [`cigar`](@ref).
Errors from the underlying IO are thrown.

The bin field, which is used for indexing, is computed from the position, CIGAR and
flags of `record` when writing, so it is correct even if the record has been edited.
BAM auxiliary data is written without validation. SAM records are converted with
[`XAM2.try_copy!`](@ref) using the writer's references. Conversion errors are
returned without writing any part of the record.

See also: [`BAMWriter`](@ref)
"""
function try_write(writer::BAMWriter, record::BAMRecord)::Union{Int, XAMError}
    result = try_write_kind(writer, record)
    result isa XAMErrorKind && return XAMError(result)
    return result
end

function try_write(writer::BAMWriter, record::SAMRecord)::Union{Int, XAMError}
    bam = try_copy!(writer.record, record)
    bam isa XAMError && return bam
    return try_write(writer, bam)
end

# The BAI bin of a record with 0-based position `pos` (-1 if missing), whose CIGAR spans
# `ref_len` reference positions (0 if it has no CIGAR). Following the SAM specification,
# section 5.3, and htslib, unmapped records, and records whose CIGAR consumes no reference
# positions, are binned as spanning one position, and records with no position get
# `reg2bin(-1, 0)`, which is 4680.
function compute_bin(pos::Int32, ref_len::Int, flags::SAMFlags)::UInt16
    pos < 0 && return UInt16(4680)
    len = SAMFlag.UNMAP in flags ? 1 : max(ref_len, 1)
    # As `UInt64`, since the end may not fit in 32 bits
    beg = pos % UInt64
    return reg2bin(beg, beg + len % UInt64)
end

function try_write_kind(writer::BAMWriter, record::BAMRecord)::Union{Int, XAMError, XAMErrorKind}
    # The stored `bin` is not trusted, since the record may have been edited.
    # Computing it needs the CIGAR, which is validated in the same pass.
    cig = cigar(record)
    cig isa XAMError && return cig
    ref_len = cig === nothing ? 0 : CIGARStrings.ref_length(cig)
    bin = compute_bin(record.pos, ref_len, record.flags)
    src = record.refs
    map = src === writer.refs ? nothing : reference_map!(writer, src)
    (ref_id, next_ref_id) = if map === nothing
        n_refs = length(writer.refs)
        is_valid_reference_id(record.refID, n_refs) || return XAMErrors.invalid_reference_id
        is_valid_reference_id(record.next_refID, n_refs) || return XAMErrors.invalid_reference_id
        (record.refID, record.next_refID)
    else
        ref_id = translate_reference_id(map, record.refID)
        ref_id isa XAMErrorKind && return ref_id
        next_ref_id = translate_reference_id(map, record.next_refID)
        next_ref_id isa XAMErrorKind && return next_ref_id
        (ref_id, next_ref_id)
    end
    return write_record(writer, record, ref_id, next_ref_id, bin)
end

function Base.write(writer::BAMWriter, record::Union{SAMRecord, BAMRecord})
    result = try_write(writer, record)
    result isa XAMError && throw(result)
    return result
end

is_valid_reference_id(id::Int32, n_refs::Int) = (id ≥ -1) & (id < n_refs)

function reference_map!(writer::BAMWriter, src::References)::Union{Nothing, Vector{Int32}}
    src === writer.last_src && return writer.last_map
    map = get!(() -> build_reference_map(src, writer.refs), writer.maps, src)
    writer.last_src = src
    writer.last_map = map
    return map
end

# Write the record, but with the given reference IDs and bin instead of the record's own.
function write_record(
        writer::BAMWriter,
        record::BAMRecord,
        ref_id::Int32,
        next_ref_id::Int32,
        bin::UInt16,
    )::Int
    writer.closed && throw(IOError(IOErrorKinds.ClosedIO))
    bgzf = writer.writer
    buffer = get_buffer(bgzf)
    n_header_bytes = 4 + BAM_FIXED_BYTES
    if length(buffer) < n_header_bytes
        grow_buffer(bgzf)
        buffer = get_buffer(bgzf)
        # This is unreachable, because calling `grow_buffer` on a BGZFWriter
        # will always make sure the next buffer is a full BGZF block,
        # which is 64 KiB.
        length(buffer) < n_header_bytes && error("unreachable")
    end
    inbounds_store_le!(buffer, 1, block_size(record))
    GC.@preserve record buffer begin
        src = Ptr{UInt8}(pointer_from_objref(record)) + FIXED_BAM_OFFSET
        @ccall memcpy(
            (pointer(buffer) + 4)::Ptr{Cchar},
            src::Ptr{Cchar},
            (BAM_FIXED_BYTES % UInt)::Csize_t,
        )::Cvoid
    end
    # Byte offsets of refID, bin and next_refID, after the block size
    inbounds_store_le!(buffer, 5, ref_id)
    inbounds_store_le!(buffer, 15, bin)
    inbounds_store_le!(buffer, 25, next_ref_id)
    @inbounds consume(bgzf, n_header_bytes)
    # Write variable bytes
    return n_header_bytes + write(bgzf, record.data)
end
