using Test
using LinearAlgebra

using HartreeFockBogoliubov
using HartreeFockBogoliubov.Spec
using HartreeFockBogoliubov.Generator
using HartreeFockBogoliubov.HFB
using HartreeFockBogoliubov.Util
using HartreeFockBogoliubov.Symmetry
using HartreeFockBogoliubov.Topology

# Kane-Mele model on the honeycomb lattice.
# Orbitals are ordered such that (2p-1, 2p) are the two spins of a site.
function make_kanemele(mAB::Real, λ::Real; spins=[:UP, :DN])
    a0 = [0.0, 0.0]
    a1 = [0.0, 1.0]
    a2 = [-sqrt(3.0) * 0.5, -0.5]
    a3 = [ sqrt(3.0) * 0.5, -0.5]
    b1 = a3 - a2
    b2 = a1 - a3
    b3 = a2 - a1
    orbloc = Dict(:A => a0, :B => a1)

    unitcell = makeunitcell([b1 b2]; OrbitalType=Tuple{Symbol, Symbol})
    for orb in [:A, :B], sp in spins
        addorbital!(unitcell, (orb, sp), carte2fract(unitcell, orbloc[orb]))
    end
    hamspec = Spec.FullHamiltonian(unitcell)
    for sp in spins
        Spec.addhopping!(hamspec, Spec.hoppingbycarte(unitcell,  mAB, (:A, sp), a0))
        Spec.addhopping!(hamspec, Spec.hoppingbycarte(unitcell, -mAB, (:B, sp), a1))
        for a in (a1, a2, a3)
            Spec.addhopping!(hamspec, Spec.hoppingbycarte(unitcell, -1.0, (:A, sp), (:B, sp), a0, a))
        end
        for orb in [:A, :B]
            amplitude = 1im * λ * (sp == :UP ? 1 : -1) * (orb == :A ? 1 : -1)
            r = orbloc[orb]
            for b in (b1, b2, b3)
                Spec.addhopping!(hamspec, Spec.hoppingbycarte(unitcell, -amplitude, (orb, sp), (orb, sp), r, r + b))
            end
        end
    end
    hoppings = Spec.Hopping[hamspec.hoppings_diagonal..., hamspec.hoppings_offdiagonal...]
    return (unitcell, hoppings)
end

@testset "Symmetry" begin
    theta = Float64[0 1 0 0; -1 0 0 0; 0 0 0 1; 0 0 -1 0]

    @testset "isvalidtimereversalmatrix" begin
        @test isvalidtimereversalmatrix(theta)
        @test isvalidtimereversalmatrix(1im * theta)
        @test !isvalidtimereversalmatrix(Matrix{Float64}(I, 4, 4)) # symmetric
        @test !isvalidtimereversalmatrix(2 * theta) # not unitary
        @test !isvalidtimereversalmatrix(zeros(Float64, 2, 3))
    end

    @testset "istimereversal" begin
        (unitcell, hoppings) = make_kanemele(0.3, 0.2)
        hkgen = Generator.hopping_inplace(Topology.squarify(unitcell), hoppings)
        hk = zeros(ComplexF64, 4, 4)
        hkgen([0.0, 0.0], hk)
        @test istimereversal(hk, theta)
        @test !istimereversal(hk + Diagonal([1.0, -1.0, 1.0, -1.0]), theta)
    end

    @testset "timereversalindexgrid" begin
        (n1, n2) = (4, 3)
        grid = timereversalindexgrid(n1, n2)
        @test length(grid) == (2*n1) * (2*n2)
        @test [idx for (idx, (t, _)) in grid if t == :TRIZERO] == [[0, 0], [n1, 0]]
        @test [idx for (idx, (t, _)) in grid if t == :TRIHALF] == [[0, n2], [n1, n2]]
        for (idx, (t, partner)) in grid
            if t in (:NEGZERO, :NEGHALF, :NEGINT)
                @test partner == [mod(-idx[1], 2*n1), mod(-idx[2], 2*n2)]
                @test grid[partner][1] == Dict(:NEGZERO => :POSZERO, :NEGHALF => :POSHALF, :NEGINT => :POSINT)[t]
            else
                @test partner == idx
            end
        end
    end

    @testset "degenerategroups" begin
        @test degenerategroups([1.0, 1.0, 2.0, 3.0, 3.0, 3.0]) == [[1, 2], [3], [4, 5, 6]]
        @test degenerategroups([1.0, 1.05, 2.0]; tolerance=0.1) == [[1, 2], [3]]
        @test degenerategroups([1.0, 2.0]) == [[1], [2]]
    end

    @testset "kramerpairup!" begin
        (unitcell, hoppings) = make_kanemele(0.3, 0.2)
        hkgen = Generator.hopping_inplace(Topology.squarify(unitcell), hoppings)
        hk = zeros(ComplexF64, 4, 4)
        hkgen([0.0, 0.0], hk)
        (eigenvalues, eigenvectors) = eigen(Hermitian(hk))
        kramerpairup!(eigenvalues, eigenvectors, theta)
        @test eigenvectors' * eigenvectors ≈ I
        @test hk * eigenvectors ≈ eigenvectors * Diagonal(eigenvalues)
        for p in 1:2
            @test eigenvectors[:, 2*p] ≈ theta * conj(eigenvectors[:, 2*p-1])
        end
    end
end

@testset "Topology" begin
    @testset "squarify" begin
        (unitcell, hoppings) = make_kanemele(0.3, 0.2)
        squareunitcell = Topology.squarify(unitcell)
        @test squareunitcell.latticevectors == [1.0 0.0; 0.0 1.0]
        @test numorbitals(squareunitcell) == numorbitals(unitcell)
        for i in 1:numorbitals(unitcell)
            @test getorbitalname(squareunitcell, i) == getorbitalname(unitcell, i)
            @test isapprox(getorbitalcoord(squareunitcell, i), FractCoord([0, 0], [0.0, 0.0]))
        end
        # all the orbitals are on one site at the origin
        @test numsites(squareunitcell) == 1
        @test isapprox(getsitecoord(squareunitcell, 1), FractCoord([0, 0], [0.0, 0.0]))
        @test all(getorbitalsiteindex(squareunitcell, i) == 1 for i in 1:numorbitals(unitcell))
    end

    @testset "chernnumber" begin
        # Both spins: Chern numbers of the two spins cancel.
        (unitcell, hoppings) = make_kanemele(0.0, 0.2)
        @test isapprox(chernnumber(unitcell, hoppings, 8, 8, [1, 2]), 0; atol=1E-8)
        # One spin only is a Haldane model.
        (unitcell_up, hoppings_up) = make_kanemele(0.0, 0.2; spins=[:UP])
        (unitcell_dn, hoppings_dn) = make_kanemele(0.0, 0.2; spins=[:DN])
        chern_up = chernnumber(unitcell_up, hoppings_up, 8, 8, [1])
        chern_dn = chernnumber(unitcell_dn, hoppings_dn, 8, 8, [1])
        @test isapprox(abs(chern_up), 1; atol=1E-8)
        @test isapprox(chern_up, -chern_dn; atol=1E-8)
        # Trivial insulator when the staggered potential dominates.
        (unitcell_up, hoppings_up) = make_kanemele(5.0, 0.2; spins=[:UP])
        @test isapprox(chernnumber(unitcell_up, hoppings_up, 8, 8, [1]), 0; atol=1E-8)
    end

    @testset "z2index" begin
        theta = Float64[0 1 0 0; -1 0 0 0; 0 0 0 1; 0 0 -1 0]
        # quantum spin Hall insulator
        (unitcell, hoppings) = make_kanemele(0.0, 0.2)
        (z2, maxdiff) = z2index(unitcell, hoppings, theta, 8, 8, [1])
        @test z2 == 1
        @test isapprox(maxdiff, 0; atol=1E-8)
        # trivial insulator
        (unitcell, hoppings) = make_kanemele(5.0, 0.2)
        (z2, maxdiff) = z2index(unitcell, hoppings, theta, 8, 8, [1])
        @test z2 == 0
        @test isapprox(maxdiff, 0; atol=1E-8)
    end
end

@testset "Util" begin
    @testset "nambufy" begin
        unitcell = makeunitcell([1.0 0.0; 0.0 1.0]; OrbitalType=String)
        addorbital!(unitcell, "UP", FractCoord([0, 0], [0.0, 0.0]))
        addorbital!(unitcell, "DN", FractCoord([0, 0], [0.5, 0.0]))
        nambuunitcell = nambufy(unitcell)
        @test [getorbitalname(nambuunitcell, i) for i in 1:4] ==
                [("UP", "Particle"), ("UP", "Hole"), ("DN", "Particle"), ("DN", "Hole")]
        @test isapprox(getorbitalcoord(nambuunitcell, 3), getorbitalcoord(unitcell, 2))

        tupleunitcell = makeunitcell([1.0 0.0; 0.0 1.0]; OrbitalType=Tuple{String, Symbol})
        addorbital!(tupleunitcell, ("A", :UP), FractCoord([0, 0], [0.0, 0.0]))
        @test [getorbitalname(nambufy(tupleunitcell), i) for i in 1:2] ==
                [("A", :UP, "Particle"), ("A", :UP, "Hole")]

        # orbitals which share a site still share it, and the sites are kept
        sharedunitcell = makeunitcell([1.0 0.0; 0.0 1.0]; SiteType=Symbol, OrbitalType=String)
        addsite!(sharedunitcell, :X, FractCoord([0, 0], [0.0, 0.0]))
        addsite!(sharedunitcell, :Y, FractCoord([0, 0], [0.5, 0.5]))
        addorbital!(sharedunitcell, "UP", 2)
        addorbital!(sharedunitcell, "DN", 2)
        addorbital!(sharedunitcell, "S", 1)
        nambushared = nambufy(sharedunitcell)
        @test nambushared isa UnitCell{Symbol, Tuple{String, String}}
        @test numsites(nambushared) == numsites(sharedunitcell)
        @test nambushared.sites == sharedunitcell.sites
        @test [getorbitalsiteindex(nambushared, i) for i in 1:6] == [2, 2, 2, 2, 1, 1]
        @test getorbitalcoord(nambushared, ("DN", "Hole")) == FractCoord([0, 0], [0.5, 0.5])
        tupleshared = makeunitcell([1.0 0.0; 0.0 1.0]; OrbitalType=Tuple{String, Symbol})
        addorbital!(tupleshared, ("A", :UP), FractCoord([0, 0], [0.5, 0.0]))
        addorbital!(tupleshared, ("A", :DN), FractCoord([0, 0], [0.5, 0.0]))
        nambutupleshared = nambufy(tupleshared)
        @test numsites(nambutupleshared) == 1
        @test [getorbitalsiteindex(nambutupleshared, i) for i in 1:4] == [1, 1, 1, 1]

        (hop1, hop2) = nambufy(Spec.HoppingDiagonal{Float64}(0.5, 2, [0, 0]))
        @test (hop1.amplitude, hop1.i, hop2.amplitude, hop2.i) == (0.5, 3, -0.5, 4)
        (hop1, hop2) = nambufy(Spec.HoppingOffdiagonal{ComplexF64}(1.0 + 2.0im, 1, 2, [0, 0], [1, 0]))
        @test (hop1.amplitude, hop1.i, hop1.j) == (1.0 + 2.0im, 1, 3)
        @test (hop2.amplitude, hop2.i, hop2.j) == (-1.0 + 2.0im, 2, 4)
        @test hop2.Ri == [0, 0] && hop2.Rj == [1, 0]
    end

    @testset "freeze" begin
        unitcell = makeunitcell([1.0 0.0; 0.0 1.0]; OrbitalType=String)
        addorbital!(unitcell, "UP", FractCoord([0, 0], [0.0, 0.0]))
        addorbital!(unitcell, "DN", FractCoord([0, 0], [0.0, 0.0]))
        hamspec = Spec.FullHamiltonian(unitcell)
        for sp in ["UP", "DN"]
            Spec.addhopping!(hamspec, Spec.hoppingbycarte(unitcell, 0.3, sp, [0.0, 0.0]))
            Spec.addhopping!(hamspec, Spec.hoppingbycarte(unitcell, -1.0, sp, sp, [0.0, 0.0], [1.0, 0.0]))
            Spec.addhopping!(hamspec, Spec.hoppingbycarte(unitcell, -1.0, sp, sp, [0.0, 0.0], [0.0, 1.0]))
        end
        Spec.addinteraction!(hamspec, Spec.interactionbycarte(unitcell, -2.0, "UP", "DN", [0.0, 0.0], [0.0, 0.0]))
        Spec.addinteraction!(hamspec, Spec.interactionbycarte(unitcell, -0.7, "UP", "DN", [0.0, 0.0], [1.0, 0.0]))
        Spec.addinteraction!(hamspec, Spec.interactionbycarte(unitcell, -0.7, "UP", "UP", [0.0, 0.0], [0.0, 1.0]))

        solver = HFBSolver(hamspec, [4, 4], 0.1)
        computer = solver.hfbcomputer
        hfbfield = make_hfbfield(computer)
        hfbfield.Γ[:] = [isdiag ? ComplexF64(0.1 * idx) : ComplexF64(0.1 * idx, 0.05 * idx)
                         for (idx, (isdiag, _)) in enumerate(computer.Γ_registry)]
        hfbfield.Δ[:] = [ComplexF64(0.2 * idx, -0.03 * idx) for idx in 1:length(computer.Δ_registry)]

        (nambuunitcell, hoppings_diagonal, hoppings_offdiagonal) = freeze(computer, hfbfield)
        @test numorbitals(nambuunitcell) == 4
        frozen = Generator.hopping_inplace(nambuunitcell, hoppings_diagonal, hoppings_offdiagonal)
        bdg = make_hamiltonian(computer, hfbfield)

        norb = numorbitals(unitcell)
        for k in ([0.0, 0.0], [0.3, -1.1], [2.0, 0.7])
            hk1 = zeros(ComplexF64, 2*norb, 2*norb)
            frozen(k, hk1)
            hk2 = bdg(k)
            @test hk1 ≈ hk2
        end
    end
end
