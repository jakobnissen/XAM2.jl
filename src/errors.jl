"""
    module XAMErrors

This module is used as a namespace for the [`XAMErrorKind`](@ref) enum.
"""
module XAMErrors

    """
        XAMErrorKind

    Enum that contains information about a [`XAMError`](@ref).
    New variants may be added in future, minor releases.
    The integer value of these kinds are not stable over minor releases.

    julia> kind = XAMErrors.invalid_cigar;

    julia> throw(XAMError(kind))
    ERROR:
    [...]
    """
    @enum XAMErrorKind::UInt8 begin
        # IO
        truncated_file
        closed_stream
        bgzf_error # malformed BGZF compression, see the `bgzf_error` property of `XAMError`
        # BAM header
        header_truncated
        header_bad_magic_bytes
        header_top_bit_set
        header_reference_mismatch # @SQ lines in BAM header differ from binary references
        # SAM header text, also in BAM
        header_invalid_line # line is not `@`, a two-letter record type, and a tab
        header_unknown_record_type
        header_invalid_field # field is not `TAG:VALUE` with a valid tag and non-empty value
        header_duplicate_tag # tag occurs twice in the same line
        header_hd_not_first
        header_missing_vn
        header_invalid_vn
        header_invalid_sort_order
        header_missing_sn
        header_invalid_sn
        header_duplicate_sn
        header_missing_ln
        header_invalid_ln
        header_invalid_topology
        header_missing_id # in @RG or @PG line
        # References
        invalid_reference # reference with invalid name or length
        duplicate_reference # two references with the same name
        invalid_reference_id # record has a reference ID outside the references
        unknown_reference # record's reference is not present in the destination
        reference_length_mismatch # same reference name, but different lengths
        # Record structure
        invalid_block_length
        record_too_long # BAM record's block size, or a CIGAR placeholder length, does not fit
        missing_fields # SAM line has fewer than 11 fields
        line_too_long # SAM line of 4 GiB or more
        qual_no_seq # SAM record has a quality, but no sequence
        qual_seq_mismatch # SAM record's quality and sequence have different lengths
        # Record fields
        invalid_read_name # BAM: length is zero, or not null terminated. SAM: invalid QNAME
        invalid_flags # SAM FLAG
        invalid_reference_name # SAM RNAME
        invalid_position # position is not in -1:2147483646 (BAM), or invalid POS (SAM)
        invalid_mapq # SAM MAPQ
        invalid_cigar
        invalid_next_reference_name # SAM RNEXT
        invalid_next_position # next position is not in -1:2147483646 (BAM), or invalid PNEXT (SAM)
        invalid_template_length # SAM TLEN
        invalid_sequence # SAM SEQ
        invalid_quality # SAM QUAL
        invalid_aux_data # SAM auxiliary fields
        # Record content, validated lazily
        cigar_query_length_mismatch # CIGAR's query length differs from sequence length
    end
end # module XAMErrors

using .XAMErrors: XAMErrorKind

"""
    XAMError <: Exception

An error from reading, parsing or writing invalid SAM or BAM data.
Functions such as `XAM2.try_read!` return an `XAMError`, and their throwing
counterparts, such as iteration, throw it.

An `XAMError` has the following public properties:
* `kind::XAMErrorKind`: What went wrong. Use this to check the kind of error
  programmatically, see [`XAMErrors`](@ref).
* `record::Union{Nothing, Int}`: The 1-based number of the record in the file
  where the error occurred, counted from the first record.
* `line::Union{Nothing, Int}`: The 1-based line number, for errors in SAM text,
  i.e. SAM files, and the text headers of SAM and BAM files.
* `column::Union{Nothing, Int}`: The 1-based byte column in the line.
* `offset::Union{Nothing, VirtualOffset}`: For BGZF-compressed BAM records, the virtual offset
  of the start of the record. Seeking a `BAMReader` to this offset and reading
  reproduces the error.
* `wrapped_error::Union{Nothing, BGZFLib.BGZFError, CIGARStrings.CIGARError}`:
  The error from another package which caused this error, if any:
  - For errors of kind `XAMErrors.bgzf_error`, the `BGZFError` from decompressing
    the malformed BGZF data.
  - For errors of kind `XAMErrors.invalid_cigar` returned by [`cigar`](@ref),
    the `CIGARError` from parsing the CIGAR. Its `index` is relative to the start
    of the CIGAR.

The location properties are `nothing` if not applicable or not known.
SAM records have `record`, `line` and `column`; text headers of SAM and BAM files have
`line` and `column`; and BGZF-compressed BAM records have `offset`.

    XAMError(
        kind::XAMErrorKind;
        record=nothing, line=nothing, column=nothing, offset=nothing, wrapped_error=nothing,
    )
"""
struct XAMError <: Exception
    kind::XAMErrorKind
    record::Union{Nothing, Int}
    line::Union{Nothing, Int}
    column::Union{Nothing, Int}
    offset::Union{Nothing, VirtualOffset}
    wrapped_error::Union{Nothing, BGZFError, CIGARError}
end

function XAMError(
        kind::XAMErrorKind;
        record::Union{Nothing, Int} = nothing,
        line::Union{Nothing, Int} = nothing,
        column::Union{Nothing, Int} = nothing,
        offset::Union{Nothing, VirtualOffset} = nothing,
        wrapped_error::Union{Nothing, BGZFError, CIGARError} = nothing,
    )
    return XAMError(kind, record, line, column, offset, wrapped_error)
end

XAMError(e::BGZFError; offset::Union{Nothing, VirtualOffset} = nothing) = XAMError(XAMErrors.bgzf_error; offset, wrapped_error = e)
XAMError(e::CIGARError) = XAMError(XAMErrors.invalid_cigar; wrapped_error = e)


function error_message(kind::XAMErrorKind)::String
    E = XAMErrors
    return if kind == E.truncated_file
        "input data is truncated; does not contain whole record or header"
    elseif kind == E.closed_stream
        "stream is closed"
    elseif kind == E.bgzf_error
        "malformed BGZF compression"
    elseif kind == E.header_truncated
        "BAM header is truncated"
    elseif kind == E.header_bad_magic_bytes
        "data does not begin with the BAM magic bytes"
    elseif kind == E.header_top_bit_set
        "header text length or number of references in BAM header exceeds 2147483647"
    elseif kind == E.header_reference_mismatch
        "@SQ lines in BAM header do not match the reference sequences in the binary header"
    elseif kind == E.header_invalid_line
        "SAM header line does not start with '@' followed by a two-letter record type and a tab"
    elseif kind == E.header_unknown_record_type
        "SAM header record type is not one of HD, SQ, RG, PG or CO"
    elseif kind == E.header_invalid_field
        "SAM header field is not of the form TAG:VALUE, with a tag matching " *
            "[A-Za-z][A-Za-z0-9] and a non-empty value"
    elseif kind == E.header_duplicate_tag
        "tag occurs more than once in the same SAM header line"
    elseif kind == E.header_hd_not_first
        "@HD line is not the first line of the SAM header"
    elseif kind == E.header_missing_vn
        "@HD line has no VN field"
    elseif kind == E.header_invalid_vn
        "VN field of @HD line is not of the form MAJOR.MINOR"
    elseif kind == E.header_invalid_sort_order
        "SO field of @HD line is not \"unknown\", \"unsorted\", \"queryname\" or \"coordinate\""
    elseif kind == E.header_missing_sn
        "@SQ line has no SN field"
    elseif kind == E.header_invalid_sn
        "SN field of @SQ line is not a valid reference name"
    elseif kind == E.header_duplicate_sn
        "SN field of @SQ line is the same as that of a previous @SQ line"
    elseif kind == E.header_missing_ln
        "@SQ line has no LN field"
    elseif kind == E.header_invalid_ln
        "LN field of @SQ line is not an integer in 1:2147483647"
    elseif kind == E.header_invalid_topology
        "TP field of @SQ line is not \"linear\" or \"circular\""
    elseif kind == E.header_missing_id
        "@RG or @PG line has no ID field"
    elseif kind == E.invalid_reference
        "reference sequence has an invalid name or length"
    elseif kind == E.duplicate_reference
        "two reference sequences have the same name"
    elseif kind == E.invalid_reference_id
        "record's reference ID is not in the references"
    elseif kind == E.unknown_reference
        "record's reference is not present in the destination's references"
    elseif kind == E.reference_length_mismatch
        "record's reference has a different length in the destination's references"
    elseif kind == E.invalid_block_length
        "BAM record's block size is too small to contain its fields"
    elseif kind == E.record_too_long
        "record is too long to be represented in BAM"
    elseif kind == E.missing_fields
        "SAM record has fewer than 11 tab-separated fields"
    elseif kind == E.line_too_long
        "SAM line is longer than 4294967294 bytes"
    elseif kind == E.qual_no_seq
        "SAM record has a quality (QUAL), but no sequence (SEQ)"
    elseif kind == E.qual_seq_mismatch
        "SAM record's quality (QUAL) and sequence (SEQ) have different lengths"
    elseif kind == E.invalid_read_name
        "invalid read name (QNAME)"
    elseif kind == E.invalid_flags
        "invalid flags (FLAG)"
    elseif kind == E.invalid_reference_name
        "invalid reference name (RNAME)"
    elseif kind == E.invalid_position
        "invalid position (POS)"
    elseif kind == E.invalid_mapq
        "invalid mapping quality (MAPQ)"
    elseif kind == E.invalid_cigar
        "invalid CIGAR"
    elseif kind == E.invalid_next_reference_name
        "invalid next reference name (RNEXT)"
    elseif kind == E.invalid_next_position
        "invalid next position (PNEXT)"
    elseif kind == E.invalid_template_length
        "invalid template length (TLEN)"
    elseif kind == E.invalid_sequence
        "invalid sequence (SEQ)"
    elseif kind == E.invalid_quality
        "invalid quality (QUAL)"
    elseif kind == E.invalid_aux_data
        "invalid auxiliary data"
    else
        @assert kind == E.cigar_query_length_mismatch
        "query length of CIGAR differs from the length of the sequence"
    end
end

@noinline unreachable() = error(
    "Unreachable reached. This indicates a bug in XAM2. " *
        "Please report the stacktrace to github.com/BioJulia/XAM2.jl/issues"
)

function Base.showerror(io::IO, error::XAMError)
    print(io, "XAMError: ", error_message(error.kind))
    wrapped_error = error.wrapped_error
    if wrapped_error !== nothing
        print(io, " (")
        showerror(io, wrapped_error)
        wrapped_error isa CIGARError && print(io, " in CIGAR")
        print(io, ')')
    end
    is_first = true
    for (name, value) in (("record", error.record), ("line", error.line), ("column", error.column))
        value === nothing && continue
        print(io, is_first ? " at " : ", ", name, ' ', value)
        is_first = false
    end
    offset = error.offset
    if offset !== nothing
        print(io, is_first ? " at " : ", ", "virtual offset ", offset)
    end
    return nothing
end
