function write_atom(io, record_buffer, atom::PDBQTAtom)
    atom.record in (:ATOM, :HETATM) ||
        throw(ArgumentError("invalid atom record $(repr(atom.record))"))
    for value in (atom.name, atom.resname, atom.atom_type)
        (isascii(value) && all(isprint, value)) ||
            throw(ArgumentError("atom $(atom.serial) contains non-printable or non-ASCII text"))
    end
    for value in (atom.altloc, atom.chain, atom.icode)
        (isascii(value) && isprint(value)) ||
            throw(ArgumentError("atom $(atom.serial) contains a non-printable or non-ASCII code"))
    end
    all(isfinite, (atom.x, atom.y, atom.z, atom.occupancy, atom.tempfactor, atom.charge)) ||
        throw(ArgumentError("atom $(atom.serial) contains a nonfinite number"))

    truncate(record_buffer, 0)
    tag = atom.record == :ATOM ? "ATOM  " : "HETATM"
    write(record_buffer, tag, lpad(atom.serial, 5), ' ')
    write(record_buffer, rpad(atom.name, 4), atom.altloc, rpad(atom.resname, 3), ' ', atom.chain)
    write(record_buffer, lpad(atom.resseq, 4), atom.icode, "   ")
    @printf(record_buffer, "%8.3f%8.3f%8.3f", atom.x, atom.y, atom.z)
    @printf(record_buffer, "%6.2f%6.2f    %6.3f", atom.occupancy, atom.tempfactor, atom.charge)
    write(record_buffer, ' ', lpad(atom.atom_type, 2), '\n')

    # Check the finished line because rounding can push a value past its
    # field width, leaving us with more than 79 bytes plus the newline.
    position(record_buffer) == 80 ||
        throw(ArgumentError("atom $(atom.serial) exceeds a fixed-width PDBQT field"))
    seekstart(record_buffer)
    write(io, record_buffer)
    return nothing
end

function write_branch_atoms(io, record_buffer, atoms, i, id)
    while i <= length(atoms) && atoms[i].branch_id == id
        write_atom(io, record_buffer, atoms[i])
        i += 1
    end
    return i
end

function write_tree(io, model)
    record_buffer = IOBuffer(sizehint=80)
    model.has_root && println(io, "ROOT")
    i = write_branch_atoms(io, record_buffer, model.atoms, 1, 0)
    model.has_root && println(io, "ENDROOT")

    # A branch can have more atoms after its last child, so finish writing
    # those atoms as we work back up the stack to the next branch's parent.
    stack = TorsionBranch[]
    for (id, branch) in enumerate(model.branches)
        (branch.id == id && 0 <= branch.parent_id < id) ||
            throw(ArgumentError("branches must be numbered consecutively in opening order"))
        while !isempty(stack) && last(stack).id != branch.parent_id
            previous = pop!(stack)
            i = write_branch_atoms(io, record_buffer, model.atoms, i, previous.id)
            @printf(io, "ENDBRANCH %d %d\n", previous.atom1, previous.atom2)
        end
        parent_id = isempty(stack) ? 0 : last(stack).id
        parent_id == branch.parent_id ||
            throw(ArgumentError("branch $id refers to a parent that has already closed"))
        if parent_id != 0
            i = write_branch_atoms(io, record_buffer, model.atoms, i, parent_id)
        end
        @printf(io, "BRANCH %d %d\n", branch.atom1, branch.atom2)
        push!(stack, branch)
    end
    while !isempty(stack)
        branch = pop!(stack)
        i = write_branch_atoms(io, record_buffer, model.atoms, i, branch.id)
        @printf(io, "ENDBRANCH %d %d\n", branch.atom1, branch.atom2)
    end
    i > length(model.atoms) ||
        throw(ArgumentError("atom $(model.atoms[i].serial) is out of order or refers to an unknown branch"))
    return nothing
end

function write_model(io, model, explicit_model)
    explicit_model && println(io, "MODEL ", model.model_id)
    score = model.vina_result
    if score !== nothing
        score.mode == model.model_id ||
            throw(ArgumentError("Vina score mode must match the model identifier"))
        all(isfinite, (score.affinity, score.rmsd_lb, score.rmsd_ub)) ||
            throw(ArgumentError("Vina scores must be finite"))
        println(io, VINA_PREFIX, " ", score.affinity, " ", score.rmsd_lb, " ", score.rmsd_ub)
    end
    for remark in model.remarks
        (startswith(lstrip(remark), "REMARK") &&
         first(eachsplit(remark)) == "REMARK" &&
         !occursin('\n', remark) && !occursin('\r', remark) &&
         !startswith(lstrip(remark), VINA_PREFIX)) ||
            throw(ArgumentError("remarks must be complete single-line REMARK records"))
        println(io, remark)
    end
    write_tree(io, model)
    torsdof = model.torsdof
    if torsdof !== nothing
        torsdof >= 0 || throw(ArgumentError("TORSDOF must be nonnegative"))
        println(io, "TORSDOF ", torsdof)
    end
    explicit_model && println(io, "ENDMDL")
    return nothing
end

"""
    write_pdbqt(destination::Union{IO, AbstractString}, file::PDBQTFile)
    write_pdbqt(destination, model::PDBQTModel)
    write_pdbqt(destination, atoms::Vector{PDBQTAtom})

Write a file, a single model, or a vector of rigid atoms to an open stream
or a path. When writing to a path, the writer replaces the destination only
after it finishes writing the temporary file.

For a ligand, pass the whole model so the writer can reconstruct the torsion
tree. Keep the atoms in file order and number the branches consecutively
from 1 in the order they open.

The writer rounds coordinates and partial charges to three decimal places
and uses two for occupancy and temperature factors. If a value exceeds its
field width after rounding, the writer raises an `ArgumentError`.
"""
function write_pdbqt(io::IO, file::PDBQTFile)
    for model in file.models
        empty_model = isempty(model.atoms) && isempty(model.branches) &&
                      isempty(model.remarks) && !model.has_root &&
                      model.vina_result === nothing && model.torsdof === nothing
        explicit_model = model.has_model_record || model.model_id != 1 ||
                         length(file.models) > 1 || empty_model
        write_model(io, model, explicit_model)
    end
    return nothing
end

write_pdbqt(io::IO, model::PDBQTModel) = write_pdbqt(io, PDBQTFile([model]))

function write_pdbqt(io::IO, atoms::Vector{PDBQTAtom})
    return write_pdbqt(io, PDBQTModel(1, atoms, TorsionBranch[], nothing, nothing, String[]))
end

function write_pdbqt(path::AbstractString, data::Union{PDBQTFile, PDBQTModel, Vector{PDBQTAtom}})
    destination = abspath(path)
    mktemp(dirname(destination)) do temporary, io
        write_pdbqt(io, data)
        close(io)
        Base.Filesystem.rename(temporary, destination)
    end
    return nothing
end
