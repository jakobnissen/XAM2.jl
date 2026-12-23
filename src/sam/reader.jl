"""
    SAMReader(io::IO; copy::Bool=true)::SAMReader{BufReader{typeof(io)}}
    SAMReader(io::AbstractBufReader; copy::Bool=true)::SAMReader{typeof(io)}

Construct a `SAMReader` from `io`, reading and validating the header.

`SAMReader`s are iterators of `SAMRecord`.
If `copy` is `false`, every record returned by iterating the reader or from
`XAM2.try_read!` will be the same record, overwritten in-place. This improves
efficiency, but new records will invalidate every previous one.
To prevent aliasing with `copy=false`, `copy` can be called manually on records.

The reader takes control of `io`. Mutating `io` after the reader is constructed
is not permitted. Closing the resulting reader will close `io`.
To obtain the passed in reader, use `BufferIO.take_inner(::SAMReader)`.

If the header is malformed, an `XAMError` is thrown.
See [`XAM2.try_init`](@ref) for a version that returns the error instead.
If construction fails, `io` is not closed, and remains owned by the caller.
Its position is then unspecified.


"""
mutable struct SAMReader{T <: AbstractBufReader}
    # Wrapping the reader lets us buffer whole lines, even if the inner reader can't.
    # If the inner reader can expand its buffer, the `ExpandReader` forwards it.
    # TODO: If computed field types land in Julia, make this field `T` when
    # `is_expandable(T)`, else `ExpandReader{T}`, i.e. the type of `expandable(source)`,
    # and remove `source`.
    const reader::ExpandReader{T}
    # The reader this reader was constructed from, returned by `take_inner` if it is
    # expandable. Then `reader` only forwards its buffer, so the two are in the same state.
    const source::T
    const record::SAMRecord
    const header::SAMHeader
    # Number of lines in the header, used to compute line numbers of records
    const n_header_lines::Int
    const copy::Bool
    # Number of records read since the first record, including a failed one
    n_records::Int
    error::Union{Nothing, XAMError}
end

"""
    XAM2.try_init(::Type{SAMReader}, io::Union{IO, AbstractBufReader}; copy::Bool = true)::Union{SAMReader, XAMError}
    XAM2.try_init(::Type{BAMReader}, io::Union{IO, AbstractBufReader}; copy::Bool = true, n_workers::Int = Threads.nthreads(), strict_header::Bool = false)::Union{BAMReader, XAMError}
    XAM2.try_init(::Type{BAMReader}, bgzf::BGZFReader; copy::Bool = true, strict_header::Bool = false)::Union{BAMReader, XAMError}

Construct a reader like its constructor does, but return an `XAMError` instead of
throwing if the header is malformed.

This function does not throw if the header is malformed. Errors from the underlying IO
are thrown, including errors from `BGZFLib` if the BGZF compression of a BAM file
is malformed.

If construction fails, either by returning an error or throwing, `io` (or `bgzf`)
is not closed, and remains owned by the caller. Its position is then unspecified.

# Examples
```julia
reader = XAM2.try_init(SAMReader, open("file.sam"))
if reader isa XAMError
    println("Malformed header: ", sprint(showerror, reader))
else
    # use reader
end
```
"""
function try_init end

# An `ExpandReader` passed in is wrapped in another one, so that `T` is the type of
# `source`, which `take_inner` returns.
function try_init(::Type{SAMReader}, source::T; copy::Bool = true)::Union{SAMReader{T}, XAMError} where {T <: AbstractBufReader}
    # The reader only takes ownership of `source` on success, so it's not closed on failure
    reader = ExpandReader(source)
    header = read_initial_sam_header!(reader)
    header isa XAMError && return header
    n_header_lines = count(==(UInt8('\n')), MemoryView(header))
    return SAMReader{T}(reader, source, SAMRecord(), header, n_header_lines, copy, 0, nothing)
end

function try_init(::Type{SAMReader}, io::IO; copy::Bool = true)::Union{SAMReader, XAMError}
    return try_init(SAMReader, BufReader(io); copy)
end

function SAMReader(io::Union{IO, AbstractBufReader}; copy::Bool = true)
    reader = try_init(SAMReader, io; copy)
    reader isa XAMError && throw(reader)
    return reader
end

function SAMReader(f::Function, args::Vararg{Any, N}; kwargs...) where {N}
    reader = SAMReader(args...; kwargs...)
    return try
        f(reader)
    finally
        close(reader)
    end
end

# Closing twice is a no-op, so that closing after `take_inner` does not close the
# taken reader, e.g. in the `do`-block form of `SAMReader`.
function Base.close(reader::SAMReader)
    is_closed(reader) && return nothing
    reader.error = XAMError(XAMErrors.closed_stream)
    return close(reader.reader)
end

Base.isopen(reader::SAMReader) = !is_closed(reader) && isopen(reader.reader)

"""
    BufferIO.take_inner(reader::SAMReader{T})::Union{T, ExpandReader{T}}

Close `reader` and take the inner reader of type `T`, without closing the inner reader.
That is:
* If `reader` was created from an `I::IO`, return the `T::BufReader{I}`
* If `reader` was created from an `A::AbstractBufReader`, return the type of `BufferIO.expandable(A)`,
  i.e. `A` is `BufferIO.is_expandable(A)`, else `ExpandReader{A}.`

The returned reader is positioned after the last record read by `reader`, or after
the header if no records were read.

Calling this on an already closed `reader` throws a `BufferIO.IOError` of kind `ClosedIO`.
"""
function BufferIO.take_inner(reader::SAMReader{T}) where {T}
    is_closed(reader) && throw(IOError(IOErrorKinds.ClosedIO))
    reader.error = XAMError(XAMErrors.closed_stream)
    return BufferIO.is_expandable(T) ? reader.source : reader.reader
end

get_header(reader::SAMReader) = reader.header

function Base.show(io::IO, reader::SAMReader)
    print(io, '<')
    summary(io, reader)
    return print(io, '>')
end

function Base.show(io::IO, ::MIME"text/plain", reader::SAMReader)
    summary(io, reader)
    print(io, isopen(reader) ? " (open)" : " (closed)")
    print(io, "\n  Copy records: ", reader.copy)
    return print(io, "\n  Header lines: ", reader.n_header_lines)
end

function read_initial_sam_header!(reader::ExpandReader)::Union{SAMHeader, XAMError}
    # We need to store a copy of the underlying data, and can't just store
    # a view into the reader, because we mutate the reader
    # TODO: Is it too inefficient to do two passes over the header, one to
    # find the end of the buffer, and one to parse?
    # Can we do this in one pass?
    buffer = VecWriter(undef, 4096)
    n_lines = 0
    while true
        line_view = get_next_line_view(reader)
        line_view === nothing && break
        line_view isa XAMErrorKind && return XAMError(line_view; line = n_lines + 1)
        if isempty(line_view) || @inbounds(line_view[1]) != UInt8('@')
            break
        end
        write(buffer, line_view)
        @inbounds consume(reader, length(line_view))
        n_lines += 1
    end
    return try_parse_header(ImmutableMemoryView(get_unflushed(buffer)))
end

Base.IteratorSize(::Type{<:SAMReader}) = Base.SizeUnknown()
Base.eltype(::Type{<:SAMReader}) = SAMRecord

function Base.iterate(reader::SAMReader, _::Nothing = nothing)
    result = try_read!(reader)
    result === nothing && return nothing
    isa(result, XAMError) && throw(result)
    return (result, nothing)
end

"""
    XAM2.try_read!(reader::SAMReader)::Union{SAMRecord, Nothing, XAMError}

Attempt to read the next record of `reader`, similar to iterating the reader.
If the reader is EOF, return `nothing`.
If the next record is malformed, return an `XAMError`, with the record number,
line and column of the error.
Once this function returns an `XAMError`, subsequent calls to this function
will return the same error, or a `closed_stream` error once the reader is closed.

The record is parsed with [`XAM2.try_parse!`](@ref), see its documentation for
what is validated.

This function does not throw if the reader's data is malformed.
"""
function try_read!(reader::SAMReader)::Union{SAMRecord, Nothing, XAMError}
    isnothing(reader.error) || return reader.error
    # Get a view of the current line, stripped from newline
    line_view = get_next_line_view(reader.reader)
    line_view === nothing && return nothing
    reader.n_records += 1
    line_view isa XAMErrorKind && return fail_read!(reader, XAMError(line_view))
    line = _chomp(line_view)
    # `try_parse!` copies the line into the record's data, which is already the right
    # size for a new record. On failure, the new record is discarded.
    record = reader.copy ? new_uninitialized_sam_record(Vector{UInt8}(undef, length(line))) : reader.record
    result = try_parse!(record, line)
    @inbounds consume(reader.reader, length(line_view))
    # On failure, `try_parse!` has already reset the record
    result isa XAMError && return fail_read!(reader, result)
    return result
end

@noinline function fail_read!(reader::SAMReader, err::XAMError)::XAMError
    record = reader.n_records
    err = XAMError(err.kind; record, line = reader.n_header_lines + record, err.column)
    reader.error = err
    return err
end

# Return a view of the next line in the buffer, including the trailing newline, if any.
# Return `nothing` if `reader` is EOF, or `XAMErrors.line_too_long` if the line, excluding
# its newline, is longer than `max_length` bytes. This bounds the memory used to buffer
# the line, e.g. if the input has no newlines.
function get_next_line_view(
        reader::ExpandReader,
        max_length::Int = MAX_SAM_LINE_LENGTH,
    )::Union{ImmutableMemoryView{UInt8}, Nothing, XAMErrorKind}
    scan_from = 1
    buffer = get_buffer(reader)::ImmutableMemoryView{UInt8}
    while true
        pos = findnext(==(0x0a), buffer, scan_from)
        if pos !== nothing
            return @inbounds(buffer[1:pos])
        end
        # The line is at least `length(buffer) - 1` bytes, since the last byte may be
        # the carriage return of a CRLF.
        length(buffer) - 1 > max_length && return XAMErrors.line_too_long
        scan_from = length(buffer) + 1
        # An `ExpandReader` can always expand its buffer, so this never returns `nothing`
        fill_buffer(reader)::Int
        new_buffer = get_buffer(reader)::ImmutableMemoryView{UInt8}
        if length(new_buffer) ≤ length(buffer)
            return isempty(new_buffer) ? nothing : new_buffer
        end
        buffer = new_buffer
    end
    return # unreachable
end

function _chomp(x::ImmutableMemoryView{UInt8})::ImmutableMemoryView{UInt8}
    len = if isempty(x)
        0
    else
        has_lf = @inbounds(x[end]) == 0x0a
        two_bytes = length(x) > 1
        has_cr = has_lf & two_bytes & (@inbounds(x[length(x) - two_bytes]) == 0x0d)
        length(x) - (has_lf + has_cr)
    end
    @inbounds return x[1:len]
end
