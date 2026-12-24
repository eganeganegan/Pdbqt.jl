const VINA_PREFIX = "REMARK VINA RESULT:"

mutable struct ModelBuilder
    id::Int
    atoms::Vector{PDBQTAtom}
    branches::Vector{TorsionBranch}
    branch_stack::Vector{Int}
    torsdof::Union{Int, Nothing}
    score::Union{VinaResult, Nothing}
    remarks::Vector{String}
    explicit_model::Bool
    has_root::Bool
    root_open::Bool
end

function ModelBuilder(id::Int, remarks::Vector{String}, explicit_model::Bool)
    return ModelBuilder(id, PDBQTAtom[], TorsionBranch[], Int[], nothing, nothing,
                        remarks, explicit_model, false, false)
end

parse_error(lineno, message) = throw(ArgumentError("PDBQT line $lineno: $message"))

function finish_model(model::ModelBuilder, lineno)
    isempty(model.branch_stack) || parse_error(lineno, "missing ENDBRANCH")
    model.root_open && parse_error(lineno, "missing ENDROOT")
    return PDBQTModel(model.id, model.atoms, model.branches, model.torsdof,
                      model.score, model.remarks, model.explicit_model, model.has_root)
end

# If the line ends before the field starts, SubString gives us the same
# empty string we'd get by trimming a field full of spaces.
@inline function field(line, first, last)
    stop = min(last, ncodeunits(line))
    return strip(SubString(line, first, stop))
end

@inline function numeric_field(::Type{T}, value, label, lineno, default=nothing) where {T}
    if isempty(value) && default !== nothing
        return default::T
    end
    parsed = tryparse(T, value)
    if parsed === nothing || !isfinite(parsed)
        parse_error(lineno, "invalid $label: $(repr(value))")
    end
    return parsed
end

@inline function column_char(line, column)
    return column <= ncodeunits(line) ? Char(codeunit(line, column)) : ' '
end

# Reuse names like CA across poses instead of allocating a string for each atom
@inline function atom_text(cache, value)
    return get!(() -> String(value), cache, String7(value))
end

function parse_atom(line, record, branch_id, lineno, cache)
    isascii(line) || parse_error(lineno, "atom records must use ASCII columns")
    ncodeunits(line) >= 54 || parse_error(lineno, "atom record ends before the coordinates")
    return PDBQTAtom(
        record,
        numeric_field(Int, field(line, 7, 11), "atom serial", lineno),
        atom_text(cache, field(line, 13, 16)),
        column_char(line, 17),
        atom_text(cache, field(line, 18, 20)),
        column_char(line, 22),
        numeric_field(Int, field(line, 23, 26), "residue number", lineno, 0),
        column_char(line, 27),
        numeric_field(Float64, field(line, 31, 38), "x coordinate", lineno),
        numeric_field(Float64, field(line, 39, 46), "y coordinate", lineno),
        numeric_field(Float64, field(line, 47, 54), "z coordinate", lineno),
        numeric_field(Float64, field(line, 55, 60), "occupancy", lineno, 1.0),
        numeric_field(Float64, field(line, 61, 66), "temperature factor", lineno, 0.0),
        numeric_field(Float64, field(line, 71, 76), "partial charge", lineno, 0.0),
        atom_text(cache, field(line, 78, 79)),
        branch_id,
    )
end

function parse_score(line, mode, lineno)
    values = split(SubString(line, ncodeunits(VINA_PREFIX) + 1))
    length(values) >= 3 || parse_error(lineno, "VINA RESULT requires an affinity and two RMSD values")
    return VinaResult(
        mode,
        numeric_field(Float64, values[1], "affinity", lineno),
        numeric_field(Float64, values[2], "lower RMSD", lineno),
        numeric_field(Float64, values[3], "upper RMSD", lineno),
    )
end

function parse_torsion!(model, record, values, lineno)
    stack = model.branch_stack
    if record == "ROOT"
        (model.has_root || !isempty(model.atoms) || !isempty(model.branches)) &&
            parse_error(lineno, "ROOT must precede the torsion tree")
        model.has_root = model.root_open = true
    elseif record == "ENDROOT"
        model.root_open || parse_error(lineno, "ENDROOT without ROOT")
        model.root_open = false
    elseif record == "TORSDOF"
        (model.root_open || !isempty(stack)) && parse_error(lineno, "TORSDOF within an open torsion block")
        model.torsdof === nothing || parse_error(lineno, "duplicate TORSDOF")
        torsdof = numeric_field(Int, values, "TORSDOF", lineno)
        torsdof >= 0 || parse_error(lineno, "TORSDOF must be nonnegative")
        model.torsdof = torsdof
    else
        endpoints = split(values)
        length(endpoints) == 2 || parse_error(lineno, "$record requires two atom serials")
        atom1 = numeric_field(Int, endpoints[1], "branch atom serial", lineno)
        atom2 = numeric_field(Int, endpoints[2], "branch atom serial", lineno)
        if record == "BRANCH"
            model.root_open && parse_error(lineno, "BRANCH within ROOT")
            id = length(model.branches) + 1
            parent_id = isempty(stack) ? 0 : last(stack)
            push!(model.branches, TorsionBranch(id, parent_id, atom1, atom2))
            push!(stack, id)
        else
            isempty(stack) && parse_error(lineno, "ENDBRANCH without BRANCH")
            branch = model.branches[last(stack)]
            (branch.atom1 == atom1 && branch.atom2 == atom2) ||
                parse_error(lineno, "ENDBRANCH does not match BRANCH $(branch.atom1) $(branch.atom2)")
            pop!(stack)
        end
    end
    return nothing
end

"""
    read_pdbqt(source::Union{AbstractString, IO}) -> PDBQTFile

Read a PDBQT file from a path or from the current position of an open stream.
Each `MODEL` block becomes a separate entry in `file.models`, with room for
one torsion tree per entry. A receptor or ligand written without `MODEL`
delimiters gets model ID 1.

For blank or omitted fields after the coordinates, the defaults are 1.0 for
occupancy, zero for both temperature factor and partial charge, and an empty
string for the atom type.

For an invalid number or an unbalanced block, the reader raises an
`ArgumentError` that identifies the input line where it detected the problem.
"""
read_pdbqt(path::AbstractString) = open(read_pdbqt, path)

function read_pdbqt(io::IO)
    models = PDBQTModel[]
    remarks = String[]
    cache = Dict{String7, String}()
    current = nothing
    lineno = 0

    for line in eachline(io)
        lineno += 1
        if startswith(line, "ATOM  ") || startswith(line, "HETATM")
            if current === nothing
                isempty(models) || parse_error(lineno, "atom record outside MODEL")
                current = ModelBuilder(1, remarks, false)
                remarks = String[]
            end
            stack = current.branch_stack
            branch_id = isempty(stack) ? 0 : last(stack)
            if branch_id == 0 && !current.root_open &&
               (current.has_root || !isempty(current.branches))
                parse_error(lineno, "atom record outside ROOT or BRANCH")
            end
            record = first(line) == 'A' ? :ATOM : :HETATM
            push!(current.atoms, parse_atom(line, record, branch_id, lineno, cache))
            continue
        end

        parts = eachsplit(line; limit=2)
        token = iterate(parts)
        token === nothing && continue
        record, state = token
        remainder = iterate(parts, state)
        values = remainder === nothing ? "" : strip(first(remainder))
        if record == "MODEL"
            current === nothing || parse_error(lineno, "unexpected MODEL within a structure")
            id = numeric_field(Int, values, "model identifier", lineno)
            current = ModelBuilder(id, remarks, true)
            remarks = String[]
        elseif record == "ENDMDL"
            (current !== nothing && current.explicit_model) ||
                parse_error(lineno, "ENDMDL without MODEL")
            push!(models, finish_model(current, lineno))
            current = nothing
        elseif record == "REMARK" && !startswith(lstrip(line), VINA_PREFIX)
            push!(current === nothing ? remarks : current.remarks, String(lstrip(line)))
        elseif record == "REMARK" || record in ("ROOT", "ENDROOT", "BRANCH", "ENDBRANCH", "TORSDOF")
            if current === nothing
                isempty(models) || parse_error(lineno, "$record outside MODEL")
                current = ModelBuilder(1, remarks, false)
                remarks = String[]
            end
            if record == "REMARK"
                current.score === nothing || parse_error(lineno, "duplicate VINA RESULT")
                current.score = parse_score(lstrip(line), current.id, lineno)
            else
                parse_torsion!(current, record, values, lineno)
            end
        elseif record == "ATOM" || record == "HETATM"
            parse_error(lineno, "invalid fixed-width atom record")
        end
    end

    if current !== nothing
        current.explicit_model && parse_error(lineno, "missing ENDMDL")
        push!(models, finish_model(current, lineno))
    elseif !isempty(remarks)
        if isempty(models)
            push!(models, finish_model(ModelBuilder(1, remarks, false), lineno))
        else
            append!(last(models).remarks, remarks)
        end
    end
    return PDBQTFile(models)
end

"""
    parse_pdbqt(content::AbstractString) -> PDBQTFile

Parse a string containing PDBQT records, such as the output of
`sprint(write_pdbqt, model)`. For a filename, use `read_pdbqt(path)`.
"""
parse_pdbqt(content::Union{String, SubString{String}}) = read_pdbqt(IOBuffer(content))
parse_pdbqt(content::AbstractString) = parse_pdbqt(String(content))
