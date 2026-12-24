# PDBQT.jl

PDBQT.jl lets you work with AutoDock files in Julia 1.10 or later. For
example, you can take a Vina output file, compare the poses by affinity,
and write one of them to a separate file with its torsion tree intact.

## Install

To try the package from a checkout, start Julia in the project directory
with `julia --project` and run `using Pkg; Pkg.instantiate()`. To install
the GitHub version in your current environment, use the repository URL.

```julia
using Pkg
Pkg.add(url="https://github.com/eganeganegan/PDBQT.jl")
```

## Inspect a docking run

When you read a Vina output file, each `MODEL` block becomes an entry in
`docking.models`. You can check the first pose's affinity and RMSD bounds
in `pose.vina_result` before looking at its coordinates, charges, and branches.

```julia
using PDBQT

docking = read_pdbqt("docking_out.pdbqt")
pose = first(docking.models)

pose.vina_result
affinities(docking)
coordinates(pose)
charges(pose)
pose.branches
```

For a quick look at the scores, `affinities(docking)` gives you the values in
file order. It skips models without a score, though, so using the position
of the lowest value to index `docking.models` could give you the wrong pose.
To save the best-scoring pose, compare the models themselves.

```julia
scored = filter(m -> m.vina_result !== nothing, docking.models)
if !isempty(scored)
    best = argmin(m -> m.vina_result.affinity, scored)
    write_pdbqt("best_pose.pdbqt", best)
end
```

If you'd like to inspect the atoms as a table, load Tables.jl and call
`Tables.columntable(pose)`. The same model works with DataFrames.jl and
CSV.jl through `DataFrame(pose)` and `CSV.write("pose.csv", pose)`.

## Parse and write structures

When the records are already in a string, `parse_pdbqt` gives you the same
structure as `read_pdbqt`. Here's a single carbon atom with a partial charge
of −0.125. We can write it back to a string with `sprint` and check that the
atom survives the round trip.

```@example
using PDBQT

text = "ATOM      1  CA  ALA A  12      12.345  -2.500   0.125  1.00 23.50    -0.125 C "
file = parse_pdbqt(text)
model = only(file.models)

@assert atom_types(model) == ["C"]
encoded = sprint(write_pdbqt, model)
@assert only(parse_pdbqt(encoded).models).atoms == model.atoms
coordinates(model)
```

To save the first pose from the docking run, use
`write_pdbqt("pose.pdbqt", pose)`. Passing the full model gives the writer
the branch information it needs. For a rigid receptor, you can pass a
selection of atoms directly as long as their branch IDs are all zero.

Some files omit the fields after the coordinates. In that case, the reader
assumes full occupancy and sets the temperature factor and partial charge
to zero. When writing, it rounds coordinates and charges to three decimal
places and uses two for occupancy and temperature factors.

See the [API reference](@ref) for the data types and function signatures.
