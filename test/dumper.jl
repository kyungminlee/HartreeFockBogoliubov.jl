@testset "dumper" begin
    dump2str(f, args...) = (io = IOBuffer(); f(io, args...); String(take!(io)))

    @testset "mydump" begin
        @test dump2str(mydump, 3) == "3"
        @test parse(Float64, dump2str(mydump, 0.25)) == 0.25
        @test dump2str(mydump, [1, 2, 3]) == "[1, 2, 3]"
        @test dump2str(mydump, (1, :UP, "x")) == "[1, UP, x]"
        @test dump2str(mydump, :UP) == "UP"
        let s = dump2str(mydump, 1.0 - 2.0im)
            @test startswith(s, "{ real: 1.0")
            @test occursin("imag: -2.0", s)
        end
    end

    unitcell = make_unitcell([1.0 0.0; 0.0 2.0]; OrbitalType=Symbol)
    addorbital!(unitcell, :A, FractCoord([0, 0], [0.0, 0.0]))
    addorbital!(unitcell, :B, FractCoord([0, 0], [0.5, 0.5]))

    @testset "unitcell" begin
        for f in [mydump, dumpall]
            s = dump2str(f, unitcell)
            @test occursin("UnitCell", s)
            @test occursin("Dimension", s) && occursin("2", s)
            @test occursin("Name: A", s)
            @test occursin("Name: B", s)
            @test occursin("- Index: 2", s)
        end
    end

    @testset "solver" begin
        hamspec = FullHamiltonian(unitcell)
        addhopping!(hamspec, hoppingbycarte(unitcell, -1.0, :A, :B, [0.0, 0.0], [0.5, 1.0]))
        addinteraction!(hamspec, interactionbycarte(unitcell, -2.0, :A, :B, [0.0, 0.0], [0.5, 1.0]))
        solver = HFBSolver(hamspec, [2, 2], 0.1)
        s = dump2str(dumpall, solver)
        for key in ["Registry:", "rho:", "t:", "Gamma:", "Delta:", "Momenta:"]
            @test occursin(key, s)
        end
        @test count("    - [", s) == 4    # one line per momentum

        amplitude = make_hfbamplitude(solver)
        s = dump2str(dumpall, hamspec, solver, amplitude, amplitude)
        for key in ["UnitCell:", "Registry:", "CurrentSolution:", "PreviousSolution:"]
            @test occursin(key, s)
        end
    end
end
