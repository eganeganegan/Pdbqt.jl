# PDBQT.jl

PDBQT.jl lets you work with AutoDock files in Julia 1.10 or later. For
example, you can take a Vina output file, compare the poses by affinity,
and write one of them to a separate file with its torsion tree intact.

## Install

To install PDBQT from GitHub, run the following in your Julia environment.
If you already have a checkout, start Julia in the project directory with
`julia --project` and run `using Pkg; Pkg.instantiate()` instead.

```julia
using Pkg
Pkg.add(url="https://github.com/eganeganegan/PDBQT.jl")
```

Once the package is registered in General, you can install it by name with
`Pkg.add("PDBQT")`.

## Inspect a docking run

The example below uses the two poses bundled with the package. Each `MODEL`
block becomes an entry in `docking.models`, so you can check the first pose's
affinity and RMSD bounds before looking at its coordinates and branches.

```@example docking
using PDBQT

docking = read_pdbqt(pkgdir(PDBQT, "test", "fixtures", "poses.pdbqt"))
pose = first(docking.models)

@show pose.vina_result
@show affinities(docking)
@show charges(pose)
@show pose.branches
coordinates(pose)
```

For a quick look at the scores, `affinities(docking)` gives you the values in
file order. It skips models without a score, though, so using the position
of the lowest value to index `docking.models` could give you the wrong pose.
To save the best-scoring pose, compare the models themselves.

```@example docking
scored = filter(m -> m.vina_result !== nothing, docking.models)
if !isempty(scored)
    best = argmin(m -> m.vina_result.affinity, scored)
    mktempdir() do dir
        path = joinpath(dir, "best_pose.pdbqt")
        write_pdbqt(path, best)
        only(read_pdbqt(path).models).vina_result
    end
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
