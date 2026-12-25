# Pdbqt.jl

[![CI](https://github.com/eganeganegan/Pdbqt.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/eganeganegan/Pdbqt.jl/actions/workflows/CI.yml)
[![Coverage](https://coveralls.io/repos/github/eganeganegan/Pdbqt.jl/badge.svg?branch=main)](https://coveralls.io/github/eganeganegan/Pdbqt.jl?branch=main)
[![Documentation](https://img.shields.io/badge/docs-manual-blue.svg)](https://eganeganegan.github.io/Pdbqt.jl/)

Pdbqt.jl reads and writes AutoDock and Vina files in Julia 1.10 and later.
You can pick a pose out of a docking run and save it on its own, keeping
the partial charges, AutoDock atom types, and ligand torsion tree that
go with it. The same functions work with rigid receptors.

See the [online manual and API reference](https://eganeganegan.github.io/Pdbqt.jl/).

## Installation

From the checkout, start Julia with `julia --project` and run
`using Pkg; Pkg.instantiate()` to install the dependencies. To use the
package in another environment, run `pkg> dev /path/to/Pdbqt.jl` in the
Julia package REPL. For a GitHub installation, use
`pkg> add https://github.com/eganeganegan/Pdbqt.jl`.

## Quick start

The package includes a small Vina example with two poses. Run this in Julia
after installation to compare their affinities and inspect the first pose.
The reader keeps the atoms in file order, so `xyz[:, i]`, `q[i]`, and
`types[i]` all refer to the same atom.

```julia
using Pdbqt

fixtures = pkgdir(Pdbqt, "test", "fixtures")
docking = read_pdbqt(joinpath(fixtures, "poses.pdbqt"))
pose = first(docking.models)

xyz = coordinates(pose)
q = charges(pose)
types = atom_types(pose)
heavy = heavy_atoms(pose)

scores = affinities(docking)  # [-8.4, -7.123456789] in kcal/mol
pose.vina_result
pose.torsdof
pose.branches
```

The reader extracts affinity and RMSD bounds from `REMARK VINA RESULT:` and
keeps other remarks, including Gnina-specific scores, in `pose.remarks`.
Since `affinities` skips unscored models, use `pose.vina_result` when you need
to match a score to a particular pose.

If you've already opened the file, `read_pdbqt(io)` reads from the current
stream position. For a string containing the records, use `parse_pdbqt(text)`.

## Select atoms and write structures

To extract chain A from a rigid receptor, filter the atom vector and pass
the result straight to `write_pdbqt`. When saving a ligand, pass the whole
pose so the writer also has the bonds it needs to rebuild the torsion tree.

```julia
receptor = only(read_pdbqt(joinpath(fixtures, "receptor.pdbqt")).models)
chain_a = filter(atom -> atom.chain == 'A', receptor.atoms)

mktempdir() do dir
    write_pdbqt(joinpath(dir, "chain_a.pdbqt"), chain_a)
    path = joinpath(dir, "selected_pose.pdbqt")
    write_pdbqt(path, pose)
    @assert only(read_pdbqt(path).models).atoms == pose.atoms
end

text = sprint(write_pdbqt, pose)
```

Although each atom is immutable, you can edit a structure by replacing
entries in `model.atoms`. When editing a ligand, keep the atoms in file order
and number branches from 1 in the order they open. A `branch_id` of zero
identifies an atom in the root group or a rigid receptor.

Each model can contain one torsion tree. The reader skips records such as
`TER` and `END` and reports the line number for malformed numbers or unbalanced
blocks. If an atom line ends after the coordinates, the reader assumes full
occupancy, zero temperature factor and charge, and an empty atom type.

On output, coordinates and charges take three decimal places, while occupancy
and temperature factors take two. [AutoDock 4.2 user guide](https://autodock.scripps.edu/wp-content/uploads/sites/56/2021/10/AutoDock4.2.6_UserGuide.pdf#page=28)

## Tables

Both a model and its atom vector work as Tables.jl inputs, with one row per
atom. To try this example outside the package checkout, add Tables.jl to
your Julia environment with `pkg> add Tables`.

```julia
using Tables

columns = Tables.columntable(pose)
columns.atom_type
columns.charge
```

For a DataFrame or CSV export, load the corresponding package and call
`DataFrame(pose)` or `CSV.write("atoms.csv", pose)`.

## Benchmarks

```sh
julia +1.10 --project --startup-file=no --threads=1 benchmark/runbenchmarks.jl
```

The script generates a 90,000-atom receptor and a Vina file with 40 poses,
each with 80 atoms, a score, and four torsion branches. It checks that both
files survive a read/write round trip before starting the timer.

With the files already in the filesystem cache, the script measures reads
and writes by path. Each write starts from the parsed file in memory and
includes the time it takes to create a temporary file and replace the
destination. The table gives the median of 15 runs after two warmups, and
you can change the sample count by appending an integer to the command.

Throughput uses the actual file size for each operation, while allocated MiB
counts all Julia heap allocations during that run. These measurements come
from an Apple M4 running macOS arm64 with Julia 1.10.12, one Julia thread,
InlineStrings 1.4.6, and Tables 1.14.0.

| Fixture | Operation | File bytes | Median ms | MiB/s | Atoms/s | MiB allocated | Allocations |
|---|---|---:|---:|---:|---:|---:|---:|
| Rigid receptor | Read | 7,200,032 | 56.82 | 120.8 | 1,583,812 | 25.65 | 90,231 |
| Rigid receptor | Write | 7,200,032 | 104.61 | 65.6 | 860,312 | 281.43 | 2,935,855 |
| Vina poses | Read | 263,791 | 2.20 | 114.6 | 1,457,417 | 1.55 | 5,366 |
| Vina poses | Write | 263,418 | 4.29 | 58.5 | 745,197 | 10.32 | 114,673 |

## Run the tests

```sh
julia --project -e 'using Pkg; Pkg.test()'
```
