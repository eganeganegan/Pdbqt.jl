using PDBQT
using Tables
using Test

# Handwritten records catch column offsets that a round trip could miss if
# the reader and writer made the same mistake.
const CARBON = "ATOM      1  CA  ALA A  12      12.345  -2.500   0.125  1.00 23.50    -0.125 C "
const OXYGEN = "HETATM    2  O  BHOH Z  -3C     -1.000   2.000   3.000  0.50 10.25     0.250 OA"
const HYDROGEN = "ATOM      3  H   ALA A  12       1.000   2.000   3.000  1.00  0.00     0.125 HD"
const RIGID = join(["REMARK receptor α", CARBON, OXYGEN, "TER", "END", ""], "\n")

atom_line(line, serial) = line[1:6] * lpad(serial, 5) * line[12:end]

const LIGAND = join([
    "ROOT",
    CARBON,
    "ENDROOT",
    "BRANCH 1 2",
    OXYGEN,
    "BRANCH 2 3",
    HYDROGEN,
    "ENDBRANCH 2 3",
    atom_line(CARBON, 4),
    "ENDBRANCH 1 2",
    "BRANCH 1 5",
    atom_line(OXYGEN, 5),
    "ENDBRANCH 1 5",
    "TORSDOF 3",
    "",
], "\n")

const POSES = "REMARK docking run\n" *
              "MODEL        1\nREMARK VINA RESULT:   -8.4      0.000      0.000\n" *
              "REMARK CNNscore 0.921\n" * LIGAND *
              "ENDMDL\nMODEL 7\nREMARK VINA RESULT: -7.123456789 1.23456789 2.0\n" *
              LIGAND * "ENDMDL\n"

@testset "PDBQT" begin
    @testset "Rigid receptor and atom fields" begin
        file = parse_pdbqt(RIGID)
        model = only(file.models)
        @test model.model_id == 1
        @test model.remarks == ["REMARK receptor α"]
        @test isempty(model.branches)
        @test model.torsdof === nothing
        @test model.vina_result === nothing
        @test isempty(affinities(file))

        carbon, oxygen = model.atoms
        @test (carbon.record, carbon.serial, carbon.name, carbon.altloc) == (:ATOM, 1, "CA", ' ')
        @test (carbon.resname, carbon.chain, carbon.resseq, carbon.icode) == ("ALA", 'A', 12, ' ')
        @test (oxygen.record, oxygen.serial, oxygen.name, oxygen.altloc) == (:HETATM, 2, "O", 'B')
        @test (oxygen.resname, oxygen.chain, oxygen.resseq, oxygen.icode) == ("HOH", 'Z', -3, 'C')
        @test coordinates(model) == [12.345 -1.0; -2.5 2.0; 0.125 3.0]
        @test charges(model) == [-0.125, 0.250]
        @test atom_types(model) == ["C", "OA"]
        @test [a.occupancy for a in model.atoms] == [1.0, 0.5]
        @test [a.tempfactor for a in model.atoms] == [23.5, 10.25]
        @test [a.branch_id for a in model.atoms] == [0, 0]

        io = IOBuffer("skip\r\n" * replace(RIGID, "\n" => "\r\n"))
        readline(io)
        @test read_pdbqt(io).models[1].atoms == model.atoms
        @test isopen(io)
        @test parse_pdbqt(SubString("!" * RIGID, 2)).models[1].atoms == model.atoms
        @test isempty(parse_pdbqt("").models)
        @test isempty(parse_pdbqt(" \t\nEND\n").models)
    end

    @testset "Vina poses and torsion trees" begin
        file = parse_pdbqt(POSES)
        @test [model.model_id for model in file.models] == [1, 7]
        @test affinities(file) == [-8.4, -7.123456789]
        first_pose, second_pose = file.models
        @test first_pose.vina_result === VinaResult(1, -8.4, 0.0, 0.0)
        @test second_pose.vina_result === VinaResult(7, -7.123456789, 1.23456789, 2.0)
        @test first_pose.remarks == ["REMARK docking run", "REMARK CNNscore 0.921"]

        ligand = only(parse_pdbqt(LIGAND).models)
        @test ligand.torsdof == 3
        @test ligand.branches == [TorsionBranch(1, 0, 1, 2),
                                  TorsionBranch(2, 1, 2, 3),
                                  TorsionBranch(3, 0, 1, 5)]
        @test [atom.branch_id for atom in ligand.atoms] == [0, 1, 2, 1, 3]
        @test [atom.serial for atom in heavy_atoms(ligand)] == [1, 2, 4, 5]
        @test isempty(heavy_atoms(only(parse_pdbqt(replace(HYDROGEN, "HD" => "H ")).models)))
        @test affinities(PDBQTFile([ligand, second_pose])) == [-7.123456789]
    end

    @testset "Short, blank, and malformed records" begin
        for cutoff in (54, 55, 60, 66, 67, 70, 76, 77, 78)
            @test length(only(parse_pdbqt(CARBON[1:cutoff]).models).atoms) == 1
        end
        atom = only(only(parse_pdbqt(CARBON[1:54]).models).atoms)
        @test (atom.occupancy, atom.tempfactor, atom.charge, atom.atom_type) == (1.0, 0.0, 0.0, "")
        blank = CARBON[1:54] * " "^12 * CARBON[67:end] * "  \t"
        atom = only(only(parse_pdbqt(blank).models).atoms)
        @test (atom.occupancy, atom.tempfactor, atom.charge, atom.atom_type) == (1.0, 0.0, -0.125, "C")
        @test only(only(parse_pdbqt(rstrip(CARBON)).models).atoms).atom_type == "C"

        for input in (
            "ATOM",
            CARBON[1:53],
            CARBON[1:30] * "    nope" * CARBON[39:end],
            CARBON[1:70] * "   NaN" * CARBON[77:end],
            replace(CARBON, "ALA" => "ÁLA"),
            "MODEL x\nENDMDL",
            "MODEL 1\n",
            "ENDMDL",
            "ROOT\n" * CARBON,
            "ENDROOT",
            "BRANCH 1 2\nENDBRANCH 1 3",
            "BRANCH 1 2\n",
            "BRANCH 1",
            "TORSDOF -1",
            "REMARK VINA RESULT: -8.4 0.0",
        )
            @test_throws ArgumentError parse_pdbqt(input)
        end
        @test_throws "PDBQT line 2" parse_pdbqt("REMARK ok\nATOM")
    end

    @testset "Round-trip serialization" begin
        cases = (RIGID, LIGAND, POSES, "MODEL 1\n" * RIGID * "ENDMDL\n",
                 "ROOT\n" * CARBON * "\nENDROOT\n", "MODEL 1\nENDMDL\n")
        for original in cases
            file = parse_pdbqt(original)
            output = sprint(write_pdbqt, file)
            decoded = parse_pdbqt(output)
            @test length(decoded.models) == length(file.models)
            for (after, before) in zip(decoded.models, file.models)
                @test after.model_id == before.model_id
                @test after.has_model_record == before.has_model_record
                @test after.has_root == before.has_root
                @test after.torsdof == before.torsdof
                @test after.vina_result === before.vina_result
                @test after.remarks == before.remarks
                @test after.branches == before.branches
                @test coordinates(after) == coordinates(before)
                @test charges(after) == charges(before)
                @test atom_types(after) == atom_types(before)
                @test [atom.branch_id for atom in after.atoms] ==
                      [atom.branch_id for atom in before.atoms]
                @test after.atoms == before.atoms
            end

            for line in split(output, '\n')
                (startswith(line, "ATOM  ") || startswith(line, "HETATM")) || continue
                @test ncodeunits(line) == 79
                @test line[67:70] == "    "
                @test line[77] == ' '
                @test length(strip(line[78:79])) in (1, 2)
            end
        end

        model = only(parse_pdbqt(RIGID).models)
        @test only(parse_pdbqt(sprint(write_pdbqt, model.atoms)).models).atoms == model.atoms
        @test startswith(sprint(write_pdbqt, model), "REMARK receptor")
        @test !occursin("ROOT", sprint(write_pdbqt, model))

        overflow = PDBQTAtom(:ATOM, 100000, "C", ' ', "LIG", ' ', 1, ' ',
                             0, 0, 0, 1, 0, 0, "C", 0)
        @test_throws ArgumentError sprint(write_pdbqt, [overflow])
        @test_throws ArgumentError sprint(write_pdbqt, only(parse_pdbqt(LIGAND).models).atoms)

        mktempdir() do dir
            path = joinpath(dir, "receptor.pdbqt")
            @test write_pdbqt(path, model) === nothing
            @test read_pdbqt(path).models[1].atoms == model.atoms
            @test_throws ArgumentError write_pdbqt(path, [overflow])
            @test read_pdbqt(path).models[1].atoms == model.atoms
            @test readdir(dir) == ["receptor.pdbqt"]
            write_pdbqt(path, model.atoms[1:1])
            @test read_pdbqt(path).models[1].atoms == model.atoms[1:1]
        end
    end

    @testset "Tables.jl" begin
        model = only(parse_pdbqt(RIGID).models)
        for input in (model, model.atoms)
            @test Tables.istable(input)
            @test Tables.rowaccess(input)
            @test Tables.rows(input) === model.atoms
            schema = Tables.schema(input)
            @test schema.names == fieldnames(PDBQTAtom)
            @test schema.types == fieldtypes(PDBQTAtom)
            @test Tables.getcolumn(first(Tables.rows(input)), :serial) == 1
            @test Tables.getcolumn(first(Tables.rows(input)), 2) == 1
            columns = Tables.columntable(input)
            @test columns.serial == [1, 2]
            @test columns.x == [12.345, -1.0]
            @test columns.atom_type == ["C", "OA"]
            @test columns.charge == [-0.125, 0.250]
            @test columns.branch_id == [0, 0]
        end
        @test Tables.columntable(PDBQTAtom[]).charge == Float64[]
        empty_model = PDBQTModel(1, PDBQTAtom[], TorsionBranch[], nothing, nothing, String[])
        @test size(coordinates(empty_model)) == (3, 0)
        @test Tables.columntable(empty_model).atom_type == String[]
    end
end
