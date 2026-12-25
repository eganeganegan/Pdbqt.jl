using Pdbqt
using Printf: @printf
using Statistics: median

const RECEPTOR_ATOMS = 90_000
const VINA_POSES = 40
const POSE_ATOMS = 80
const ATOM_FIELDS = (
    ("N", "N", -0.350), ("CA", "C", 0.170), ("C", "C", 0.240),
    ("O", "OA", -0.270), ("CB", "C", 0.060), ("CG", "A", -0.030),
    ("ND1", "NA", -0.420), ("CE1", "A", 0.130), ("HD1", "HD", 0.260),
    ("NE2", "N", -0.310),
)

# Keep the reader's input fixed across changes to write_pdbqt
function fixture_atom(io, serial, resname, chain, resseq, pose=0)
    name, atom_type, charge = ATOM_FIELDS[mod1(serial, length(ATOM_FIELDS))]
    x = (mod(137 * serial + pose, 100_000) - 50_000) / 1000
    y = (mod(653 * serial, 100_000) - 50_000) / 1000
    z = (mod(997 * serial - pose, 100_000) - 50_000) / 1000
    @printf(io, "ATOM  %5d %-4s %-3s %c%4d    %8.3f%8.3f%8.3f%6.2f%6.2f    %6.3f %2s\n",
            serial, name, resname, chain, resseq, x, y, z, 1.0, 12.5, charge, atom_type)
end

function receptor_fixture(io)
    println(io, "REMARK Synthetic rigid receptor")
    for serial in 1:RECEPTOR_ATOMS
        chain, index = divrem(serial - 1, 10_000)
        fixture_atom(io, serial, "HIS", 'A' + chain, div(index, 10) + 1)
    end
end

function ligand_group(io, pose, serials)
    for serial in serials
        fixture_atom(io, serial, "LIG", 'A', 1, pose)
    end
end

function vina_fixture(io)
    for pose in 1:VINA_POSES
        println(io, "MODEL ", pose)
        @printf(io, "REMARK VINA RESULT: %7.3f %7.3f %7.3f\n",
                -12 + (pose - 1) / 8, (pose - 1) / 10, (pose - 1) / 5)
        println(io, "ROOT")
        ligand_group(io, pose, 1:16)
        println(io, "ENDROOT\nBRANCH 1 17")
        ligand_group(io, pose, 17:32)
        println(io, "BRANCH 17 33")
        ligand_group(io, pose, 33:48)
        println(io, "ENDBRANCH 17 33\nENDBRANCH 1 17\nBRANCH 2 49")
        ligand_group(io, pose, 49:64)
        println(io, "BRANCH 49 65")
        ligand_group(io, pose, 65:POSE_ATOMS)
        println(io, "ENDBRANCH 49 65\nENDBRANCH 2 49\nTORSDOF 4\nENDMDL")
    end
end

function sample(operation)
    measurement = @timed operation()
    return (seconds=measurement.time, bytes=measurement.bytes,
            allocations=Base.gc_alloc_count(measurement.gcstats))
end

function report(operation, fixture, action, bytes, atoms, samples)
    for _ in 1:2
        sample(operation)
    end
    measurements = map(1:samples) do _
        GC.gc()
        sample(operation)
    end
    seconds = median([result.seconds for result in measurements])
    allocated_bytes = median([result.bytes for result in measurements])
    allocations = median([result.allocations for result in measurements])
    @printf("| %s | %s | %d | %.2f | %.1f | %.0f | %.2f | %.0f |\n",
            fixture, action, bytes, 1000 * seconds, bytes / (2^20 * seconds),
            atoms / seconds, allocated_bytes / 2^20, allocations)
end

function benchmark_fixture(generate, directory, fixture, models, atoms_per_model, samples)
    input = joinpath(directory, "input.pdbqt")
    output = joinpath(directory, "output.pdbqt")
    open(generate, input, "w")
    file = read_pdbqt(input)
    @assert length(file.models) == models
    @assert all(model -> length(model.atoms) == atoms_per_model, file.models)
    write_pdbqt(output, file)
    roundtrip = read_pdbqt(output)
    @assert length(roundtrip.models) == models
    for (source, copy) in zip(file.models, roundtrip.models)
        @assert source.atoms == copy.atoms && source.branches == copy.branches
        @assert source.torsdof == copy.torsdof && source.vina_result === copy.vina_result
    end

    total_atoms = models * atoms_per_model
    report(() -> read_pdbqt(input), fixture, "Read", filesize(input), total_atoms, samples)
    report(() -> write_pdbqt(output, file), fixture, "Write", filesize(output), total_atoms, samples)
end

function main(samples)
    samples > 0 || throw(ArgumentError("sample count must be positive"))
    cpu = first(Sys.cpu_info()).model
    println("Julia ", VERSION, " | ", Sys.KERNEL, "/", Sys.ARCH, " | ", cpu,
            " | ", Threads.nthreads(), " Julia thread(s) | ", samples, " samples per case")
    println()
    println("| Fixture | Operation | File bytes | Median ms | MiB/s | Atoms/s | MiB allocated | Allocations |")
    println("|---|---|---:|---:|---:|---:|---:|---:|")
    mktempdir() do directory
        benchmark_fixture(receptor_fixture, directory, "Rigid receptor", 1, RECEPTOR_ATOMS, samples)
        benchmark_fixture(vina_fixture, directory, "Vina poses", VINA_POSES, POSE_ATOMS, samples)
    end
end

main(isempty(ARGS) ? 15 : parse(Int, only(ARGS)))
