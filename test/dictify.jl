using HartreeFockBogoliubov.Dictify
using DataStructures
using JSON
using YAML

# through a JSON string, into plain `Dict`s
viajson(d) = JSON.parse(JSON.json(d))

function viayaml(d)
    io = IOBuffer()
    YAML.write(io, d)
    return YAML.load(String(take!(io)))
end

# `dictify` again and compare: equal dictionaries mean equal objects
function roundtrips(obj)
    d = dictify(obj)
    return (dictify(objectify(d)) == d
            && dictify(objectify(viajson(d))) == d
            && dictify(objectify(viayaml(d))) == d)
end

@testset "Dictify" begin
    @testset "primitives" begin
        @test dictify(1) === 1
        @test dictify(1.5) === 1.5
        @test dictify("a") == "a"
        @test objectify(dictify(:UP)) === :UP
        @test objectify(dictify(0.5 - 2.0im)) === 0.5 - 2.0im
        @test objectify(viajson(dictify(0.5 - 2.0im))) == 0.5 - 2.0im
        @test objectify(dictify((1, :A, [1, 2]))) == (1, :A, [1, 2])
        @test objectify(viajson(dictify((1, :A, [1, 2])))) == (1, :A, [1, 2])
        @test objectify(dictify([1.0, 2.0])) == [1.0, 2.0]
        @test objectify(Any[]) == []
        # a dictionary without a known type is kept as a dictionary
        @test objectify(Dict("a" => 1, "b" => dictify(:x))) == OrderedDict("a" => 1, "b" => :x)
        @test objectify(Dict("type" => "Unknown", "a" => 1)) == OrderedDict("type" => "Unknown", "a" => 1)
        @test roundtrips(Dict("x" => [1, 2, 3], "y" => (:a, 0.5im)))
    end

    @testset "lattice" begin
        fc = FractCoord([1, -2], [0.5, 0.25])
        fc2 = objectify(viajson(dictify(fc)))
        @test fc2.whole == fc.whole && fc2.fraction == fc.fraction
        @test objectify(viajson(dictify(FractCoord([0, 0], [0.0, 0.0])))) isa FractCoord

        uc = make_unitcell([1.0 0.5; 0.0 2.0]; OrbitalType=Symbol)
        addorbital!(uc, :A, FractCoord([0, 0], [0.0, 0.0]))
        addorbital!(uc, :B, FractCoord([0, 0], [0.5, 0.25]))
        for conv in (identity, viajson, viayaml)
            uc2 = objectify(conv(dictify(uc)))
            @test uc2 isa UnitCell{Symbol}
            @test uc2.latticevectors == uc.latticevectors
            @test uc2.reciprocallatticevectors ≈ uc.reciprocallatticevectors
            @test [name for (name, _) in uc2.orbitals] == [:A, :B]
            @test getorbitalcoord(uc2, :B).fraction == [0.5, 0.25]
        end
        # orbital names of other types
        uc3 = make_unitcell([1.0 0.0; 0.0 1.0]; OrbitalType=Tuple{Symbol, Int})
        addorbital!(uc3, (:A, 1), FractCoord([0, 0], [0.0, 0.0]))
        addorbital!(uc3, (:A, 2), FractCoord([0, 0], [0.5, 0.0]))
        @test objectify(viajson(dictify(uc3))) isa UnitCell{Tuple{Symbol, Int}}
        @test roundtrips(uc3)
        uc4 = make_unitcell(reshape([2.0], (1, 1)); OrbitalType=String)
        addorbital!(uc4, "s", FractCoord([0], [0.0]))
        @test objectify(viajson(dictify(uc4))) isa UnitCell{String}
        @test roundtrips(uc4)
    end

    @testset "terms" begin
        terms = [
            HoppingDiagonal(0.5, 1, [0, 0]),
            HoppingDiagonal(1, 2, [1, -1]),
            HoppingOffdiagonal(0.5 + 0.25im, 1, 2, [0, 0], [1, 0]),
            HoppingOffdiagonal(-1.5, 1, 1, [0, 0], [0, 1]),
            InteractionDiagonal(2.0, 1, 2, [0, 0], [0, 0]),
            InteractionOffdiagonal(0.5im, 1, 2, 1, 2, [0, 0], [0, 0], [1, 0], [1, 0]),
            InteractionOffdiagonal(0.5, 1, 2, 1, 2, [0, 0], [0, 0], [1, 0], [1, 0]),
            Pairing(0.25 - 0.5im, 1, 2, [0, 0], [0, 1]),
            Pairing(0.25, 1, 1, [0, 0], [1, 0]),
        ]
        for term in terms, conv in (identity, viajson, viayaml)
            back = objectify(conv(dictify(term)))
            @test typeof(back) == typeof(term)
            @test all(getfield(back, f) == getfield(term, f) for f in fieldnames(typeof(term)))
        end
        @test dictify(Pairing(0.25, 1, 2, [0], [1]))["type"] == "Pairing"
    end

    @testset "Hamiltonian, solver, fields" begin
        ham = make_hubbard(0.3, 1.0, 1.5, 0.7)
        addpairing!(ham, pairingbycarte(ham.unitcell, 0.2 + 0.1im, :UP, :DN, [0.0, 0.0], [0.0, 0.0]))
        addpairing!(ham, pairingbycarte(ham.unitcell, 0.3, :UP, :UP, [0.0, 0.0], [1.0, 0.0]))
        push!(ham.interactions_offdiagonal, InteractionOffdiagonal(0.1im, 1, 2, 1, 2, [0, 0], [0, 0], [1, 0], [1, 0]))
        solver = HFBSolver(ham, [3, 3], 0.25)
        field = random_field(solver, MersenneTwister(3))
        amp = next_hfbamplitude(solver, field)
        k = [0.4, -1.1]
        H = make_hamiltonian(solver, field)(k)

        @test dictify(ham)["type"] == "FullHamiltonian"
        @test length(dictify(ham)["pairings"]) == 2
        @test roundtrips(ham)
        @test roundtrips(solver.hfbhamiltonian)
        @test roundtrips(solver.hfbcomputer)
        @test roundtrips(solver)
        @test roundtrips(field)
        @test roundtrips(amp)

        for conv in (identity, viajson, viayaml)
            ham2 = objectify(conv(dictify(ham)))
            @test ham2 isa FullHamiltonian{Symbol}
            @test length(ham2.pairings) == 2 && length(ham2.interactions_offdiagonal) == 1
            # the name used by old files
            legacy = conv(dictify(ham))
            legacy["type"] = "Hamiltonian"
            @test objectify(legacy) isa FullHamiltonian{Symbol}

            hfbham2 = objectify(conv(dictify(solver.hfbhamiltonian)))
            @test hfbham2 isa HFBHamiltonian{Symbol}
            @test length(hfbham2.pairings) == 2

            field2 = objectify(conv(dictify(field)))
            @test field2 isa HFB.HFBField
            @test field2.Γ == field.Γ && field2.Δ == field.Δ
            amp2 = objectify(conv(dictify(amp)))
            @test amp2 isa HFB.HFBAmplitude
            @test amp2.ρ == amp.ρ && amp2.t == amp.t

            computer2 = objectify(conv(dictify(solver.hfbcomputer)))
            @test computer2 isa HFBComputer{Symbol}
            @test computer2.temperature == 0.25
            @test length(computer2.pairings) == 2
            @test make_hamiltonian(computer2, field2)(k) ≈ H
            @test make_hfbfield(computer2, amp2).Δ ≈ make_hfbfield(solver, amp).Δ

            solver2 = objectify(conv(dictify(solver)))
            @test solver2 isa HFBSolver{Symbol}
            @test solver2.size == [3, 3] && solver2.temperature == 0.25
            @test make_hamiltonian(solver2, field2)(k) ≈ H
            amp3 = next_hfbamplitude(solver2, field2)
            @test amp3.ρ ≈ amp.ρ && amp3.t ≈ amp.t
        end
    end
end
