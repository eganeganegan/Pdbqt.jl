module PDBQT

using InlineStrings: String7
using Printf: @printf
import Tables

export PDBQTAtom, TorsionBranch, VinaResult, PDBQTModel, PDBQTFile
export read_pdbqt, parse_pdbqt, write_pdbqt
export coordinates, charges, atom_types, affinities, heavy_atoms

include("types.jl")
include("parser.jl")
include("writer.jl")
include("tables.jl")

end
