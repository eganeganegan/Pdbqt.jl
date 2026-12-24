const AtomTable = Union{PDBQTModel, Vector{PDBQTAtom}}
const ATOM_SCHEMA = Tables.Schema(fieldnames(PDBQTAtom), fieldtypes(PDBQTAtom))

Tables.istable(::Type{<:AtomTable}) = true
Tables.rowaccess(::Type{<:AtomTable}) = true
Tables.rows(model::PDBQTModel) = model.atoms
Tables.rows(atoms::Vector{PDBQTAtom}) = atoms
Tables.schema(::AtomTable) = ATOM_SCHEMA

Tables.columnnames(::PDBQTAtom) = ATOM_SCHEMA.names
Tables.getcolumn(atom::PDBQTAtom, i::Int) = getfield(atom, i)
Tables.getcolumn(atom::PDBQTAtom, name::Symbol) = getfield(atom, name)
Tables.getcolumn(atom::PDBQTAtom, ::Type, ::Int, name::Symbol) = getfield(atom, name)
