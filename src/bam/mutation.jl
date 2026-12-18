# Errors are thrown by outlined functions, since constructing an error inline makes
# the caller set up a GC frame. See the TODO about this in XAM2.jl.
@noinline throw_invalid_value(msg::String, value) = throw(ArgumentError(string(msg, ", got ", repr(value))))
@noinline throw_argument_error(msg::String) = throw(ArgumentError(msg))
@noinline throw_key_error(key) = throw(KeyError(key))

# Setters for the fixed-length fields of `BAMRecord`.
# Each setter accepts exactly the values its getter can return, plus `nothing` for
# missing, so that `getter(setter!(record, x)) == x`. Invalid input throws, and leaves
# the record unchanged.

"""
    set_flags!(record::BAMRecord, flags::SAMFlags)::BAMRecord

Set the flags of `record`, and return `record`.
Throw an `ArgumentError` if `flags` lacks the `UNMAP` flag, and the record is not
placed (see [`set_placement!`](@ref)), since a mapped record must have a reference and
position. To map an unplaced record, set its placement first.

See also: [`flags`](@ref)
"""
function set_flags!(record::BAMRecord, flags::SAMFlags)
    if !(SAMFlag.UNMAP in flags) && !is_placed(record)
        throw_argument_error("Cannot clear the UNMAP flag of a record without a reference and position")
    end
    record.flags = flags
    return record
end

is_placed(record::BAMRecord) = (record.refID >= 0) & (record.pos >= 0)

"""
    set_mapping_quality!(record::BAMRecord, mapq::Union{Nothing, Integer})::BAMRecord

Set the mapping quality (MAPQ) of `record` to `mapq`, which must be in `0:254`,
or to missing if `mapq` is `nothing`, and return `record`.
Throw an `ArgumentError` if `mapq` is out of range. In particular, to set a missing
mapping quality, pass `nothing`, not 255.

See also: [`mapping_quality`](@ref)
"""
function set_mapping_quality!(record::BAMRecord, mapq::Union{Nothing, Integer})
    record.mapq = if mapq === nothing
        0xff
    else
        in(mapq, 0:254) || throw_invalid_value("Mapping quality must be in 0:254", mapq)
        mapq % UInt8
    end
    return record
end

"""
    set_placement!(record::BAMRecord, ref::Union{Integer, AbstractString}, pos::Integer)::BAMRecord
    set_placement!(record::BAMRecord, nothing)::BAMRecord

Set the reference (RNAME) and 1-based leftmost position (POS) of `record`, and return
`record`. With `nothing`, remove both, making the record unplaced.

`ref` may be a 1-based index into [`references(record)`](@ref references), like the one
returned by [`reference_index`](@ref), or the name of a reference.
`pos` must be within the reference. The end of the alignment is not checked against
the length of the reference, since it depends on the CIGAR.

Throw, leaving the record unchanged:
* A `BoundsError` if `ref` is an out-of-bounds index, or a `KeyError` if no
  reference has the name `ref`.
* An `ArgumentError` if `pos` is not in `1:len`, where `len` is the length of the
  reference.
* An `ArgumentError` when removing the placement of a record that does not have the
  `UNMAP` flag, since a mapped record must have a reference and position, or of a
  record with a CIGAR of more than 65535 operations, which BAM can only store on a
  record with a reference.

See also: [`reference_index`](@ref), [`left_position`](@ref), [`set_next_placement!`](@ref)
"""
function set_placement!(record::BAMRecord, ref::Union{Integer, AbstractString}, pos::Integer)
    ref_id = bam_reference_id(record.refs, ref)
    record.pos = bam_position(record.refs, ref_id, pos)
    record.refID = ref_id
    return record
end

function set_placement!(record::BAMRecord, ::Nothing)
    if !(SAMFlag.UNMAP in record.flags)
        throw_argument_error("Cannot remove the reference and position of a mapped record")
    end
    if has_placeholder_cigar(record)
        throw_argument_error("Cannot remove the reference of a record with more than 65535 CIGAR operations")
    end
    record.refID = Int32(-1)
    record.pos = Int32(-1)
    return record
end

# If the CIGAR field is the placeholder for a CIGAR stored in the CG tag
function has_placeholder_cigar(record::BAMRecord)::Bool
    span = (cigar_offset(record) + 1):seq_offset(record)
    return is_placeholder_cigar(record, @inbounds ImmutableMemoryView(record.data)[span])
end

"""
    set_next_placement!(record::BAMRecord, ref::Union{Integer, AbstractString}, pos::Integer)::BAMRecord
    set_next_placement!(record::BAMRecord, nothing)::BAMRecord

Set the reference (RNEXT) and 1-based leftmost position (PNEXT) of the next segment in
the template of `record`, and return `record`. With `nothing`, remove both.
`ref` and `pos` are as in [`set_placement!`](@ref), and throw likewise.

The flags are not checked or changed. Make sure that when setting or clearing placement,
the MUNMAP and MREVERSE flags are correctly set.

See also: [`next_reference_index`](@ref), [`next_position`](@ref)
"""
function set_next_placement!(record::BAMRecord, ref::Union{Integer, AbstractString}, pos::Integer)
    ref_id = bam_reference_id(record.refs, ref)
    record.next_pos = bam_position(record.refs, ref_id, pos)
    record.next_refID = ref_id
    return record
end

function set_next_placement!(record::BAMRecord, ::Nothing)
    record.next_refID = Int32(-1)
    record.next_pos = Int32(-1)
    return record
end

# The 0-based BAM position of a 1-based position.
# Invariant: The result is in `BAM_POSITIONS`.
# `pos` must be within the reference with the 0-based ID `ref_id`.
# Invariant: The result is in `BAM_POSITIONS`, since reference lengths are at most
# `typemax(Int32)`.
function bam_position(refs::References, ref_id::Int32, pos::Integer)::Int32
    ref_len = @inbounds refs.lengths[ref_id + 1]
    in(pos, 1:ref_len) || throw_position_out_of_range(pos, ref_len)
    return Int32(pos) - Int32(1)
end

@noinline function throw_position_out_of_range(pos::Integer, ref_len::Int32)
    throw(ArgumentError(lazy"Position must be in 1:$ref_len, the length of the reference, got $pos"))
end

# The 0-based reference ID of `ref` in `refs`.
# Invariant: The result is in `0:(length(refs) - 1)`.
function bam_reference_id(refs::References, ref::Union{Integer, AbstractString})::Int32
    ref isa AbstractString && return @something reference_id(refs, ref) throw_key_error(ref)
    in(ref, 1:length(refs)) || throw(BoundsError(refs, ref))
    # References has at most typemax(Int32) elements
    return Int32(ref) - Int32(1)
end

"""
    set_template_length!(record::BAMRecord, tlen::Union{Nothing, Integer})::BAMRecord

Set the observed template length (TLEN) of `record` to `tlen`, or to missing if `tlen`
is `nothing`, and return `record`.
Throw an `ArgumentError` if `tlen` is zero, or does not fit in an `Int32`.
To set a missing template length, pass `nothing`, not zero.

See also: [`template_length`](@ref)
"""
function set_template_length!(record::BAMRecord, tlen::Union{Nothing, Integer})
    record.tlen = if tlen === nothing
        Int32(0)
    else
        if iszero(tlen) || !in(tlen, typemin(Int32):typemax(Int32))
            throw_invalid_value("Template length must be a nonzero Int32", tlen)
        end
        Int32(tlen)
    end
    return record
end

# Aliasing
# Setters that change the length of a variable-length field move the bytes after it.
# A setter's input may be a view of the record's own data, e.g. when setting the name
# from an auxiliary string value with `set_query_name!(r, aux_data(r)["RX"])`, in which
# case the input's bytes may be moved or overwritten before they are read.
# For views of predictable types (see `DataView`), setters handle this without copying:
# 1. `data_indices` finds the indices in `data` of the input's bytes, if it is a view of it.
#    String inputs are checked by their `codeunits`, which for `StringView`s of
#    `MemoryView`s, and substrings of those, is a `MemoryView`. This covers the strings
#    returned by the accessors, so setters only need to handle arrays.
# 2. `replace_region!` writes the new content at a point where the input is intact, and
#    passes the input's current location to the writing function.
# Aliasing by other types, e.g. user-defined views, is not detected, and is the user's
# responsibility, so the docstrings of such setters must warn about it.

# SubArrays with fast linear indexing are contiguous when their first index is an
# `AbstractUnitRange`, or all their indices are scalars.
const ContiguousByteSubArray{N, P} = SubArray{UInt8, N, P, I, true} where {
    I <: Union{Tuple{AbstractUnitRange, Vararg{Any}}, Tuple{Vararg{Integer}}},
}

# Types of byte vectors that are checked for aliasing the record's data.
# Views returned by accessors of `BAMRecord`, and the code units of strings returned
# by them, are `MemoryView`s.
const DataView = Union{
    MemoryView{UInt8},
    ContiguousByteSubArray{1, <:Union{Vector{UInt8}, Memory{UInt8}, MemoryView{UInt8}}},
}

# The indices in `data` of the bytes of `x`, if `x` is a non-empty view of the memory of
# `data`, else `nothing`. This only compares addresses, so `x` may be a view of any memory.
data_indices(::Vector{UInt8}, ::Any) = nothing

function data_indices(data::Vector{UInt8}, x::DataView)::Union{Nothing, UnitRange{Int}}
    n = length(x) % UInt
    iszero(n) && return nothing
    # Comparing addresses does not dereference them, so the objects need not be preserved
    p = UInt(pointer(x))
    d = UInt(pointer(data))
    p < d && return nothing
    start = p - d
    len = length(data) % UInt
    (start <= len) & (n <= len - start) || return nothing
    return ((start + 1) % Int):((start + n) % Int)
end

# Replace the `old_len` bytes of `record.data` after the 0-based `offset` with `new_len`
# bytes written by `write!(data, src)`, moving the bytes after the region.
# Throw an `ArgumentError` if the record would be too long for BAM (invariant 1),
# in which case the record is unchanged and `write!` is not called. This is checked
# before modifying anything.
#
# `src` is the input of the setter, as given by `data_indices` (or `nothing` if it
# does not alias `data`). `write!` gets the index in `data` where the input's bytes
# currently start, or `nothing`. It must write `new_len` bytes at `offset + 1`, and it
# must copy aliased input with `unsafe_move_bytes!`, since the input may overlap the
# region. `write!` is called when the input is intact:
# * When shrinking, before moving the trailing bytes, so the input has not moved.
# * When growing, after moving them, since there is no room before. Input before or
#   inside the region is not moved, and input after it is moved by the growth.
#   Input that overlaps the end of the region would be split in two by the move;
#   this is an internal error, and setters must rule it out beforehand.
#
# This breaks the invariants of the record: The caller must update the length fields
# (e.g. `l_read_name`) to match, and `write!` must not throw.
@inline function replace_region!(
        write!::F,
        record::BAMRecord,
        offset::Int,
        old_len::Int,
        new_len::Int,
        src::Union{Nothing, UnitRange{Int}},
    )::Nothing where {F}
    data = record.data
    old_total = length(data)
    # TODO: Remove this assert when the package is ready for release.
    # Its throw is outlined, since an inline `@assert` makes the function set up a GC frame.
    if !((offset >= 0) & (old_len >= 0) & (new_len >= 0) & (offset + old_len <= old_total))
        throw_assertion_error("invalid region in replace_region!")
    end
    new_total = old_total - old_len + new_len
    new_total > typemax(UInt32) - BAM_FIXED_BYTES && throw_record_too_long()
    n_trailing = old_total - offset - old_len
    region_end = offset + old_len
    trailing_src = region_end + 1
    trailing_dst = offset + new_len + 1
    if new_len <= old_len
        write!(data, src === nothing ? nothing : first(src))
        if new_len < old_len
            unsafe_move_bytes!(data, trailing_dst, trailing_src, n_trailing)
            resize!(data, new_total)
        end
    else
        moved_src = if src === nothing
            nothing
        elseif first(src) > region_end
            first(src) + (new_len - old_len)
        else
            # TODO: Remove this assert when the package is ready for release.
            last(src) <= region_end || throw_assertion_error("input split by replace_region!")
            first(src)
        end
        resize!(data, new_total)
        unsafe_move_bytes!(data, trailing_dst, trailing_src, n_trailing)
        write!(data, moved_src)
    end
    return nothing
end

# Copy `n` bytes of `data` from index `src` to index `dst`, without bounds checking.
# The regions may overlap, since the copy is a `memmove`.
# This uses pointers, because slicing `MemoryView`s adds checks for empty slices,
# which the compiler can't remove.
@inline function unsafe_move_bytes!(data::Vector{UInt8}, dst::Int, src::Int, n::Int)::Nothing
    GC.@preserve data unsafe_copyto!(pointer(data, dst), pointer(data, src), n % UInt)
    return nothing
end

@noinline throw_assertion_error(msg::String) = throw(AssertionError(msg))

@noinline function throw_record_too_long()
    throw_argument_error("Record would be too long to be represented in BAM")
end

"""
    set_query_name!(record::BAMRecord, name::Union{Nothing, AbstractString})::BAMRecord

Set the query name (QNAME) of `record` to `name`, or to missing if `name` is `nothing`,
and return `record`.
Throw an `ArgumentError` if `name` is not a valid name, i.e. if it does not match the
regex `[!-?A-~]{1,254}` from the SAM specification, or is `"*"`, which denotes
a missing name. To set a missing name, pass `nothing`.

This moves the rest of the record's data, which is O(n) in the size of the record.

!!! warning
    `name` must not alias the record's data, except for strings returned by this package,
    such as [`query_name(record)`](@ref query_name), a string value from
    [`aux_data(record)`](@ref aux_data), and substrings of these, which are handled.

See also: [`query_name`](@ref)
"""
function set_query_name!(record::BAMRecord, name::Union{Nothing, AbstractString})
    if name === nothing
        unsafe_set_query_name!(record, "*")
    else
        utf8 = to_utf8_string(name)
        is_valid_query_name(utf8) || throw_invalid_value("Invalid query name", name)
        unsafe_set_query_name!(record, utf8)
    end
    return record
end

# String types whose code units are UTF-8 bytes. For other string types, code units
# may be wider than a byte (e.g. UTF-16), or a byte in the ASCII range may not be that
# ASCII character (e.g. UTF-7), so they must be converted before handling their bytes.
const UTF8String = Union{String, SubString{String}, StringView, SubString{<:StringView}}

# Return `s` as a `UTF8String`: `s` itself if it is one, else a converted `String`.
# The conversion is outlined, since it allocates, and other string types are rare.
to_utf8_string(s::UTF8String) = s
@noinline to_utf8_string(s::AbstractString)::String = String(s)

# Set the query name to `name`, which must be a valid name, or "*".
# Strings are passed to this and `is_valid_query_name` instead of their code units,
# since passing a `CodeUnits` to a function that is not inlined makes the caller set up
# a GC frame.
function unsafe_set_query_name!(record::BAMRecord, name::UTF8String)::Nothing
    bytes = codeunits(name)
    n = length(bytes)
    # A view of the data can't overlap the end of the name region, which is the name's
    # null byte, since a valid name has no null bytes. So `replace_region!` can handle it.
    src = data_indices(record.data, bytes)
    replace_region!(record, 0, record.l_read_name % Int, n + 1, src) do data, src_start
        if src_start === nothing
            for i in 1:n
                @inbounds data[i] = bytes[i]
            end
        else
            unsafe_move_bytes!(data, 1, src_start, n)
        end
        # Invariant 3: The name is null terminated
        @inbounds data[n + 1] = 0x00
    end
    record.l_read_name = (n + 1) % UInt8
    return nothing
end

# Check if `name` matches `[!-?A-~]{1,254}`, and is not `*`.
# A valid name therefore has no null bytes, and its length plus the null byte fits in
# `l_read_name`.
function is_valid_query_name(name::UTF8String)::Bool
    bytes = codeunits(name)
    in(length(bytes), 1:254) || return false
    length(bytes) == 1 && @inbounds(bytes[1]) == UInt8('*') && return false
    for c in bytes
        (in(c, 0x21:0x7e) & (c != 0x40)) || return false
    end
    return true
end

"""
    set_cigar!(record::BAMRecord, cigar::Union{Nothing, BAMCIGAR})::BAMRecord

Set the CIGAR of `record` to `cigar`, or to missing if `cigar` is `nothing`, and return
`record`. To set a `CIGARStrings.CIGAR`, convert it with `BAMCIGAR(cigar)` first.

The CIGAR must match the sequence: If `record` has a sequence, the query length of
`cigar` must equal the length of the sequence. To change both, use
[`set_cigar_and_sequence!`](@ref).

!!! warning
    This removes any `CG` auxiliary field of `record`. A `CG` field is only meaningful
    as the storage of the record's CIGAR, so it would otherwise be stale.

A CIGAR with more than 65535 operations does not fit in BAM's CIGAR field, so it is
stored in a new `CG` auxiliary field, with a placeholder in the CIGAR field, as described
in the SAM specification. [`cigar`](@ref) returns the full CIGAR.

Throw an `ArgumentError`, leaving the record unchanged, if:
* `cigar` has no operations. To set a missing CIGAR, pass `nothing`.
* `record` has a sequence, and the query length of `cigar` differs from its length.
* The record would be too long to be represented in BAM.
* `cigar` has more than 65535 operations, and the record has no reference, or the
  length of the sequence or the reference length of `cigar` is at least `2^28`, or the
  record's auxiliary data is malformed. In these cases the CIGAR can't be stored.

This moves the rest of the record's data, which is O(n) in the size of the record.
`cigar` may be a view of the record's own data, e.g. `cigar(record)`.

See also: [`cigar`](@ref), [`set_cigar_and_sequence!`](@ref)
"""
function set_cigar!(record::BAMRecord, cig::Union{Nothing, BAMCIGAR})
    if cig === nothing
        old_len = 4 * (record.n_cigar_op % Int)
        replace_region!((_, _) -> nothing, record, cigar_offset(record), old_len, 0, nothing)
        record.n_cigar_op = 0x0000
    else
        n_ops = length(cig)
        iszero(n_ops) && throw_argument_error("Cannot set an empty CIGAR. To set a missing CIGAR, pass `nothing`")
        check_cigar_query_length(cig, record.l_seq % Int)
        n_ops > typemax(UInt16) && return set_long_cigar!(record, cig)
        unsafe_set_cigar_field!(record, MemoryView(cig))
    end
    delete_cg_tag!(record)
    return record
end

function check_cigar_query_length(cig::BAMCIGAR, l_seq::Int)::Nothing
    query_len = CIGARStrings.query_length(cig)
    if !iszero(l_seq) && query_len != l_seq
        throw_query_length_mismatch(query_len, l_seq)
    end
    return nothing
end

@noinline function throw_query_length_mismatch(query_len::Int, l_seq::Int)
    throw(ArgumentError(lazy"Query length of CIGAR, $query_len, differs from sequence length $l_seq"))
end

# Replace the CIGAR field with `bytes`, the encoding of at most 65535 CIGAR operations.
# `bytes` may alias the record's data. The CG tag is not changed.
function unsafe_set_cigar_field!(record::BAMRecord, bytes::ImmutableMemoryView{UInt8})::Nothing
    offset = cigar_offset(record)
    old_len = 4 * (record.n_cigar_op % Int)
    new_len = length(bytes)
    src = data_indices(record.data, bytes)
    # Aliased input that overlaps the end of the region would be split by the move
    # when growing. This is not possible for input from accessors, so it's outlined.
    region_end = offset + old_len
    if src !== nothing && (new_len > old_len) & (first(src) <= region_end) & (last(src) > region_end)
        return unsafe_set_cigar_field!(record, copy(bytes))
    end
    replace_region!(record, offset, old_len, new_len, src) do data, src_start
        @inline
        if src_start === nothing
            GC.@preserve data bytes unsafe_copyto!(pointer(data, offset + 1), pointer(bytes), new_len % UInt)
        else
            unsafe_move_bytes!(data, offset + 1, src_start, new_len)
        end
    end
    record.n_cigar_op = (new_len >>> 2) % UInt16
    return nothing
end


# Delete the CG tag, which is stale after a new CIGAR is set.
# If the auxiliary data is malformed, the tag can't be found, but it doesn't need to
# be deleted either: `load_aux_cigar` never reads malformed auxiliary data.
function delete_cg_tag!(record::BAMRecord)::Nothing
    aux = mutable_aux_data(record)
    aux isa XAMError || delete!(aux, "CG")
    return nothing
end

# Set a CIGAR with more than 65535 operations, which is stored in the CG tag, with the
# placeholder `kSmN` in the CIGAR field (see `store_cigar_placeholder!`).
# Outlined, since this is rare. The query length of `cig` has already been checked.
@noinline function set_long_cigar!(record::BAMRecord, cig::BAMCIGAR)::BAMRecord
    l_seq = record.l_seq % Int
    check_long_cigar(record, cig, l_seq)
    old_len = 4 * (record.n_cigar_op % Int)
    check_long_cigar_fits(record, cig, length(record.data) - old_len + 8)
    # The edits below move the record's data, so aliased input is copied, e.g. if the
    # input is the record's current CIGAR stored in the CG tag
    bytes = unaliased(record.data, MemoryView(cig))
    offset = cigar_offset(record)
    ref_len = CIGARStrings.ref_length(cig)
    replace_region!(record, offset, old_len, 8, nothing) do data, _
        store_cigar_placeholder!(data, offset, l_seq, ref_len)
    end
    record.n_cigar_op = 0x0002
    replace_cg_tag!(record, bytes)
    return record
end

# Throw if a CIGAR with more than 65535 operations can't be stored on `record`, if
# the record's sequence length is `l_seq`.
function check_long_cigar(record::BAMRecord, cig::BAMCIGAR, l_seq::Int)::Nothing
    # The placeholder is only recognised on records with a reference
    if record.refID < 0
        throw_argument_error("A CIGAR with more than 65535 operations can only be set on a record with a reference")
    end
    if max(l_seq, CIGARStrings.ref_length(cig)) > 0x0fff_ffff
        throw_argument_error("The lengths of a CIGAR with more than 65535 operations must be less than 2^28")
    end
    # A CG tag in malformed auxiliary data would not be read by `load_aux_cigar`
    if aux_data(record) isa XAMError
        throw_argument_error("A CIGAR with more than 65535 operations can't be set on a record with malformed auxiliary data")
    end
    return nothing
end

# Throw if the record would be too long after appending a CG tag holding `cig`, where
# `len` is the length of the data before appending. Checked before modifying anything.
# This ignores the removal of an existing CG tag, so it may reject records that would
# barely fit.
function check_long_cigar_fits(record::BAMRecord, cig::BAMCIGAR, len::Int)::Nothing
    new_total = len + CG_HEADER_BYTES + 4 * length(cig)
    new_total > typemax(UInt32) - BAM_FIXED_BYTES && throw_record_too_long()
    return nothing
end

# Store the placeholder CIGAR `kSmN` after the 0-based `offset`, where k is the sequence
# length, and m the reference length (see `is_placeholder_cigar`).
function store_cigar_placeholder!(data::Vector{UInt8}, offset::Int, l_seq::Int, ref_len::Int)::Nothing
    mem = MemoryView(data)
    inbounds_store_le!(mem, offset + 1, ((l_seq % UInt32) << 4) | 0x04) # S
    inbounds_store_le!(mem, offset + 5, ((ref_len % UInt32) << 4) | 0x03) # N
    return nothing
end

# Replace any CG tag with one holding `bytes`, the encoding of a CIGAR.
# The auxiliary data must be well-formed, and `bytes` must not alias the record's data.
function replace_cg_tag!(record::BAMRecord, bytes::ImmutableMemoryView{UInt8})::Nothing
    delete!(mutable_aux_data_unchecked(record), "CG")
    copyto!(append_cg_header!(record.data, length(bytes) >>> 2), bytes)
    return nothing
end

# Return `x`, or a copy of it if it aliases `data`.
# The copy is outlined, since it allocates, and aliasing is rare.
@inline function unaliased(data::Vector{UInt8}, x::ImmutableMemoryView{UInt8})::ImmutableMemoryView{UInt8}
    return data_indices(data, x) === nothing ? x : copy_outlined(x)
end

@noinline copy_outlined(x) = copy(x)

# Bytes of a CG tag before its array: tag, type 'B', element type 'I', and count
const CG_HEADER_BYTES = 8

# Append the header of a CG:B:I tag with `n_ops` elements to `data`, grow `data` to fit
# the elements, and return a view of the bytes of the elements, to be filled by the caller.
function append_cg_header!(data::Vector{UInt8}, n_ops::Int)::MutableMemoryView{UInt8}
    old_len = length(data)
    resize!(data, old_len + CG_HEADER_BYTES + 4 * n_ops)
    mem = MemoryView(data)[(old_len + 1):end]
    copyto!(mem, b"CGBI")
    inbounds_store_le!(mem, 5, n_ops % UInt32)
    return mem[(CG_HEADER_BYTES + 1):end]
end

"""
    set_record!(
        record::BAMRecord;
        query_name::Union{Nothing, AbstractString} = nothing,
        flags::SAMFlags = SAMFlags([SAMFlag.UNMAP]),
        reference::Union{Nothing, Integer, AbstractString} = nothing,
        left_position::Union{Nothing, Integer} = nothing,
        mapping_quality::Union{Nothing, Integer} = nothing,
        cigar::Union{Nothing, BAMCIGAR} = nothing,
        sequence::Union{Nothing, AbstractString} = nothing,
        quality_scores::Union{Nothing, AbstractVector{UInt8}} = nothing,
        next_reference::Union{Nothing, Integer, AbstractString} = nothing,
        next_position::Union{Nothing, Integer} = nothing,
        template_length::Union{Nothing, Integer} = nothing,
    )::BAMRecord

Set all fields of `record` except the auxiliary data, and return `record`.
This is the way to build a record from scratch, e.g. in a read simulator.
To avoid allocating a new record for each read, create one record with
[`BAMRecord(refs)`](@ref BAMRecord), and call `set_record!` on it for each read.

The fields that are not given are set to those of an empty record, so the result does
not depend on the previous content of `record`: Missing values, no CIGAR or sequence,
and flags with only `UNMAP` set. The auxiliary data is removed, and can be set
afterwards with [`mutable_aux_data`](@ref).

The keywords are named after the getters, and accept the same values as the
corresponding setters, e.g. [`set_placement!`](@ref) for `reference` and
`left_position`, and [`set_cigar_and_sequence!`](@ref) for `cigar`, `sequence` and
`quality_scores`. `reference` and `left_position` must be given together, and so must
`next_reference` and `next_position`.

Unlike when calling the individual setters, the order of the fields doesn't matter:
E.g. `flags` may lack `UNMAP` if `reference` and `left_position` are given.

Throws like the individual setters. If this throws, `record` is valid, but its content
is unspecified. Inputs may alias the record's data, e.g. be its own
[`query_name`](@ref), in which case they are copied.

# Examples
```julia
record = BAMRecord(refs)
for read in simulated_reads
    set_record!(
        record;
        query_name = read.name,
        flags = SAMFlags([SAMFlag.REVERSE]),
        reference = "chr1",
        left_position = read.pos,
        mapping_quality = 60,
        cigar = read.cigar,
        sequence = read.seq,
        quality_scores = read.qual,
    )
    mutable_aux_data(record)["NM"] = read.nm
    write(writer, record)
end
```

See also: [`reset!`](@ref)
"""
function set_record!(
        record::BAMRecord;
        query_name::Union{Nothing, AbstractString} = nothing,
        flags::SAMFlags = SAMFlags(0x0004),
        reference::Union{Nothing, Integer, AbstractString} = nothing,
        left_position::Union{Nothing, Integer} = nothing,
        mapping_quality::Union{Nothing, Integer} = nothing,
        cigar::Union{Nothing, BAMCIGAR} = nothing,
        sequence::Union{Nothing, AbstractString} = nothing,
        quality_scores::Union{Nothing, AbstractVector{UInt8}} = nothing,
        next_reference::Union{Nothing, Integer, AbstractString} = nothing,
        next_position::Union{Nothing, Integer} = nothing,
        template_length::Union{Nothing, Integer} = nothing,
    )
    check_both_or_neither(reference, left_position, "reference", "left_position")
    check_both_or_neither(next_reference, next_position, "next_reference", "next_position")
    # Copy inputs that alias the data, since `reset!` overwrites it.
    # Strings are normalized first, so their code units are checked for aliasing.
    data = record.data
    name = unaliased_string(data, query_name === nothing ? nothing : to_utf8_string(query_name))
    cig = if cigar === nothing || data_indices(data, MemoryView(cigar)) === nothing
        cigar
    else
        copy_outlined(cigar)
    end
    (seq, qual) = unaliased_seq_qual(data, normalize_seq(sequence), normalize_qual(quality_scores))
    reset!(record)
    # Placement must be set before flags without `UNMAP`, and before a long CIGAR
    set_query_name!(record, name)
    reference === nothing || set_placement!(record, reference, something(left_position))
    set_flags!(record, flags)
    set_mapping_quality!(record, mapping_quality)
    next_reference === nothing || set_next_placement!(record, next_reference, something(next_position))
    set_template_length!(record, template_length)
    set_cigar_and_sequence!(record, cig, seq, qual)
    return record
end

function check_both_or_neither(a, b, name_a::String, name_b::String)::Nothing
    if (a === nothing) != (b === nothing)
        throw(ArgumentError(lazy"`$name_a` and `$name_b` must be given together"))
    end
    return nothing
end

# Return `s`, or a copy of it if its code units alias `data`.
unaliased_string(::Vector{UInt8}, ::Nothing) = nothing

function unaliased_string(data::Vector{UInt8}, s::UTF8String)
    data_indices(data, codeunits(s)) === nothing && return s
    return StringView(copy_outlined(ImmutableMemoryView(codeunits(s))))
end
