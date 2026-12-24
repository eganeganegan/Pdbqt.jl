"""
    PDBQTAtom(record, serial, name, altloc, resname, chain, resseq, icode,
              x, y, z, occupancy, tempfactor, charge, atom_type, branch_id)

An atom from an `ATOM` or `HETATM` record. The coordinates are in ångströms
and the partial charge is in units of the elementary charge. For the AutoDock
type, use the code from the file, such as `"OA"` for an oxygen acceptor.

When constructing an atom, use a space for any blank character field
(`altloc`, `chain`, or `icode`). Set `branch_id` to zero for a rigid receptor
or a ligand's root group. For an atom inside a branch, use that branch's ID.
"""
struct PDBQTAtom
    record::Symbol
    serial::Int
    name::String
    altloc::Char
    resname::String
    chain::Char
    resseq::Int
    icode::Char
    x::Float64
    y::Float64
    z::Float64
    occupancy::Float64
    tempfactor::Float64
    charge::Float64
    atom_type::String
    branch_id::Int
end

"""
    TorsionBranch(id, parent_id, atom1, atom2)

The serial numbers `atom1` and `atom2` identify the ends of a rotatable bond.
As the reader encounters each `BRANCH` record, it assigns the next ID starting
at 1 and records the enclosing branch as `parent_id`. Branches attached
directly to the root have a parent ID of zero.
"""
struct TorsionBranch
    id::Int
    parent_id::Int
    atom1::Int
    atom2::Int
end

"""
    VinaResult(mode, affinity, rmsd_lb, rmsd_ub)

The score for the pose identified by `mode`, with affinity in kcal/mol and
the lower and upper RMSD bounds in ångströms.
"""
struct VinaResult
    mode::Int
    affinity::Float64
    rmsd_lb::Float64
    rmsd_ub::Float64
end

"""
    PDBQTModel(model_id, atoms, branches, torsdof, vina_result, remarks;
               has_model_record=model_id != 1,
               has_root=!isempty(branches) || torsdof !== nothing)

One receptor, ligand, or docked pose, with atoms in file order and branches
in the order they open. For a ligand, `torsdof` holds the value declared in
the file, which can differ from the number of branches.

The reader puts the parsed Vina score in `vina_result` and keeps the other
`REMARK` lines in `remarks`. If the file omits the score or the
`TORSDOF` record, the corresponding field is `nothing`.

The writer uses `has_model_record` and `has_root` to preserve explicit
`MODEL` and `ROOT` delimiters when you save a single structure.
"""
struct PDBQTModel
    model_id::Int
    atoms::Vector{PDBQTAtom}
    branches::Vector{TorsionBranch}
    torsdof::Union{Int, Nothing}
    vina_result::Union{VinaResult, Nothing}
    remarks::Vector{String}
    has_model_record::Bool
    has_root::Bool
end

function PDBQTModel(model_id, atoms, branches, torsdof, vina_result, remarks;
                    has_model_record::Bool=model_id != 1,
                    has_root::Bool=!isempty(branches) || torsdof !== nothing)
    return PDBQTModel(model_id, atoms, branches, torsdof, vina_result, remarks,
                      has_model_record, has_root)
end

"""
    PDBQTFile(models)

The models in a PDBQT file, in the order they appear on disk. For a rigid
receptor, use `only(file.models)` to get the single model.
"""
struct PDBQTFile
    models::Vector{PDBQTModel}
end

"""
    coordinates(model)

Collect the Cartesian coordinates in a new 3 × N matrix, where column `i`
holds the x, y, and z coordinates of `model.atoms[i]` in ångströms.
"""
function coordinates(model::PDBQTModel)::Matrix{Float64}
    result = Matrix{Float64}(undef, 3, length(model.atoms))
    @inbounds for (i, atom) in enumerate(model.atoms)
        result[1, i] = atom.x
        result[2, i] = atom.y
        result[3, i] = atom.z
    end
    return result
end

"""
    charges(model)

Return the partial charges in atom order, so `charges(model)[i]` corresponds
to column `i` of `coordinates(model)`.
"""
charges(model::PDBQTModel)::Vector{Float64} = [atom.charge for atom in model.atoms]

"""
    atom_types(model)

Collect the AutoDock type of each atom in file order. An atom with a blank
type field contributes an empty string.
"""
atom_types(model::PDBQTModel)::Vector{String} = [atom.atom_type for atom in model.atoms]

"""
    affinities(file)

Return Vina affinities in kcal/mol in the order they appear in the file.
Since unscored models are skipped, the index of a score in this vector
can differ from the index of its pose in `file.models`.
"""
function affinities(file::PDBQTFile)::Vector{Float64}
    result = Float64[]
    sizehint!(result, length(file.models))
    for model in file.models
        score = model.vina_result
        score === nothing || push!(result, score.affinity)
    end
    return result
end

"""
    heavy_atoms(model)

Return a new vector with atoms of AutoDock types `"H"` and `"HD"` filtered out.
The filter uses the type field, so an atom with a missing type stays in the
result.
"""
function heavy_atoms(model::PDBQTModel)::Vector{PDBQTAtom}
    return filter(atom -> atom.atom_type != "H" && atom.atom_type != "HD", model.atoms)
end
