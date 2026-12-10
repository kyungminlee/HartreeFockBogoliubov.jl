using LinearAlgebra
using Random
using HartreeFockBogoliubov.Util
using HartreeFockBogoliubov.Topology

# Square-lattice Hubbard model with on-site U and nearest-neighbor V
function make_hubbard(μ::Real, t::Real, U::Real, V::Real)
    unitcell = make_unitcell([1.0 0.0; 0.0 1.0]; OrbitalType=Symbol)
    addorbital!(unitcell, :UP, FractCoord([0, 0], [0.0, 0.0]))
    addorbital!(unitcell, :DN, FractCoord([0, 0], [0.0, 0.0]))
    ham = FullHamiltonian(unitcell)
    for sp in [:UP, :DN]
        addhopping!(ham, hoppingbycarte(unitcell, -μ, sp, [0.0, 0.0]))
        addhopping!(ham, hoppingbycarte(unitcell, -t, sp, sp, [0.0, 0.0], [1.0, 0.0]))
        addhopping!(ham, hoppingbycarte(unitcell, -t, sp, sp, [0.0, 0.0], [0.0, 1.0]))
    end
    iszero(U) || Spec.addinteraction!(ham, interactionbycarte(unitcell, U, :UP, :DN, [0.0, 0.0], [0.0, 0.0]))
    if !iszero(V)
        for sp1 in [:UP, :DN], sp2 in [:UP, :DN]
            Spec.addinteraction!(ham, interactionbycarte(unitcell, V, sp1, sp2, [0.0, 0.0], [1.0, 0.0]))
            Spec.addinteraction!(ham, interactionbycarte(unitcell, V, sp1, sp2, [0.0, 0.0], [0.0, 1.0]))
        end
    end
    return ham
end

function random_field(solver, rng)
    amp = make_hfbamplitude(solver)
    amp.ρ[:] = rand(rng, Float64, length(amp.ρ))
    amp.t[:] = rand(rng, ComplexF64, length(amp.t))
    return make_hfbfield(solver, amp)
end

@testset "HFB" begin
    @testset "attractive Hubbard" begin
        # Half filling: μ = U/2 cancels the Hartree shift, leaving BCS with
        # ξ(k) = -2t (cos kx + cos ky) and the gap equation 1 = |U|/N Σ 1/(2E)
        (t, U, n) = (1.0, -4.0, 8)
        ham = make_hubbard(U/2, t, U, 0.0)
        solver = HFBSolver(ham, [n, n], 0.0)
        rng = MersenneTwister(1)
        field = random_field(solver, rng)
        field_t = deepcopy(field)

        calls = Int[]
        (amp, out) = loop(solver, field, 300; callback=(i, run) -> push!(calls, i))
        @test out === field
        @test calls == 1:300
        @test isvalid(solver, field)
        @test isvalid(solver, amp)

        (amp_t, _) = loop_threaded(solver, field_t, 300)
        @test field_t.Γ ≈ field.Γ
        @test field_t.Δ ≈ field.Δ
        @test amp_t.ρ ≈ amp.ρ
        @test amp_t.t ≈ amp.t

        # fixed point
        next = next_hfbfield(solver, field)
        @test isapprox(next.Γ, field.Γ; atol=1e-8)
        @test isapprox(next.Δ, field.Δ; atol=1e-8)

        Hk = make_hamiltonian(solver, field)
        gap = minimum(minimum(abs, eigvals(Hermitian(Hk(k)))) for k in solver.momentumgrid)
        @test gap > 0.1
        ξ(k) = -2t * (cos(k[1]) + cos(k[2]))
        rhs = abs(U) / n^2 * sum(1 / (2 * sqrt(ξ(k)^2 + gap^2)) for k in solver.momentumgrid)
        @test isapprox(rhs, 1; atol=1e-6)
        for k in solver.momentumgrid
            E = sqrt(ξ(k)^2 + gap^2)
            @test isapprox(eigvals(Hermitian(Hk(k))), [-E, -E, E, E]; atol=1e-6)
        end

        # at the fixed point the variational grand potential is the free energy
        (E1, S1, Ω1) = hfbgrandpotential(solver, field)
        (E2, S2, Ω2) = hfbfreeenergy(solver, field, next)
        @test (E1, S1, Ω1) == (E2, S2, Ω2)
        (E3, S3, Ω3) = HFB.hfbfreeenergy_naive(solver, field)
        @test isapprox(Ω1, Ω3; atol=1e-6)
        # and it is below that of the normal state (zero field)
        (E0, S0, Ω0) = hfbgrandpotential(solver, make_hfbfield(solver))
        @test Ω1 < Ω0
    end

    @testset "freeze" begin
        ham = make_hubbard(0.3, 1.0, 1.5, 0.7)
        uc = ham.unitcell
        addpairing!(ham, pairingbycarte(uc, 0.2 + 0.1im, :UP, :DN, [0.0, 0.0], [0.0, 0.0]))
        addpairing!(ham, pairingbycarte(uc, -0.15im, :UP, :UP, [0.0, 0.0], [1.0, 0.0]))
        addpairing!(ham, pairingbycarte(uc, 0.05, :DN, :UP, [0.0, 0.0], [0.0, 1.0]))
        solver = HFBSolver(ham, [3, 3], 0.1)
        rng = MersenneTwister(2)
        field = random_field(solver, rng)
        @test any(!iszero, field.Γ) && any(!iszero, field.Δ)

        (nambuuc, hd, ho) = freeze(solver, field)
        @test numorbital(nambuuc) == 4
        @test getorbitalname(nambuuc, 1) == (:UP, "Particle")
        @test getorbitalname(nambuuc, 2) == (:UP, "Hole")
        gen = Generator.hopping_inplace(nambuuc, hd, ho)
        Hk = make_hamiltonian(solver, field)
        for _ in 1:5
            k = 2π * (rand(rng, 2) .- 0.5)
            out = zeros(ComplexF64, 4, 4)
            gen(k, out)
            @test out ≈ Hk(k)
        end

        # without the fixed pairings and with zero field: two decoupled copies
        solver0 = HFBSolver(make_hubbard(0.3, 1.0, 1.5, 0.7), [3, 3], 0.1)
        (nambuuc0, hd0, ho0) = freeze(solver0.hfbcomputer, make_hfbfield(solver0))
        gen0 = Generator.hopping_inplace(nambuuc0, hd0, ho0)
        out = zeros(ComplexF64, 4, 4)
        gen0([0.3, -0.4], out)
        ε = -2 * (cos(0.3) + cos(0.4)) - 0.3
        @test out ≈ Diagonal([ε, -ε, ε, -ε])
    end

    @testset "simplify" begin
        uc = make_unitcell([1.0 0.0; 0.0 1.0]; OrbitalType=Symbol)
        addorbital!(uc, :A, FractCoord([0, 0], [0.0, 0.0]))
        addorbital!(uc, :B, FractCoord([0, 0], [0.5, 0.5]))
        ham = FullHamiltonian(uc)
        # the same terms, written in different cells
        push!(ham.hoppings_diagonal, HoppingDiagonal(0.3, 1, [0, 0]))
        push!(ham.hoppings_diagonal, HoppingDiagonal(0.2, 1, [2, -1]))
        push!(ham.hoppings_diagonal, HoppingDiagonal(0.5, 2, [0, 0]))
        push!(ham.hoppings_diagonal, HoppingDiagonal(-0.5, 2, [1, 1]))    # cancels
        push!(ham.hoppings_offdiagonal, HoppingOffdiagonal(1.0 + 0.5im, 1, 2, [0, 0], [1, 0]))
        push!(ham.hoppings_offdiagonal, HoppingOffdiagonal(0.25 + 0.0im, 1, 2, [3, 3], [4, 3]))
        push!(ham.hoppings_offdiagonal, HoppingOffdiagonal(0.25 - 0.0im, 2, 1, [1, 2], [0, 2]))  # h.c. form
        push!(ham.hoppings_offdiagonal, HoppingOffdiagonal(0.7, 1, 2, [0, 0], [0, 0]))
        push!(ham.interactions_diagonal, InteractionDiagonal(1.0, 1, 2, [0, 0], [0, 0]))
        push!(ham.interactions_diagonal, InteractionDiagonal(2.0, 2, 1, [5, 5], [5, 5]))
        push!(ham.interactions_diagonal, InteractionDiagonal(0.5, 1, 1, [0, 0], [1, 0]))
        push!(ham.interactions_offdiagonal, InteractionOffdiagonal(0.3im, 1, 2, 1, 2, [0, 0], [0, 0], [1, 0], [1, 0]))
        push!(ham.interactions_offdiagonal, InteractionOffdiagonal(0.2im, 1, 2, 1, 2, [2, 2], [2, 2], [3, 2], [3, 2]))
        push!(ham.pairings, Pairing(0.4, 1, 2, [0, 0], [0, 1]))
        push!(ham.pairings, Pairing(0.1, 1, 2, [1, 1], [1, 2]))
        push!(ham.pairings, Pairing(0.1, 2, 1, [1, 2], [1, 1]))    # opposite sign

        s = simplify(ham)
        @test s.unitcell === ham.unitcell
        @test length(ham.hoppings_diagonal) == 4    # input untouched
        @test length(s.hoppings_diagonal) == 1
        @test s.hoppings_diagonal[1].i == 1 && s.hoppings_diagonal[1].amplitude ≈ 0.5
        @test s.hoppings_diagonal[1].Ri == [0, 0]
        @test length(s.hoppings_offdiagonal) == 2
        @test sort([h.amplitude for h in s.hoppings_offdiagonal]; by=real) ≈ [0.7, 1.5 + 0.5im]
        @test all(h -> h.Ri == [0, 0], s.hoppings_offdiagonal)
        @test length(s.interactions_diagonal) == 2
        @test sort([v.amplitude for v in s.interactions_diagonal]) ≈ [0.5, 3.0]
        @test length(s.interactions_offdiagonal) == 1
        @test s.interactions_offdiagonal[1].amplitude ≈ 0.5im
        @test length(s.pairings) == 1
        @test s.pairings[1].amplitude ≈ 0.4
        @test s.pairings[1].Rj - s.pairings[1].Ri == [0, 1]

        # same band structure
        (g1, g2) = (Generator.hopping_inplace(ham), Generator.hopping_inplace(s))
        for k in ([0.0, 0.0], [0.3, -1.2], [2.0, 0.7])
            (o1, o2) = (zeros(ComplexF64, 2, 2), zeros(ComplexF64, 2, 2))
            g1(k, o1); g2(k, o2)
            @test o1 ≈ o2
        end
        # idempotent, and nothing left of terms that cancel
        s2 = simplify(s)
        @test length(s2.hoppings_offdiagonal) == 2 && length(s2.pairings) == 1
        z = FullHamiltonian(uc)
        push!(z.hoppings_offdiagonal, HoppingOffdiagonal(1.0, 1, 2, [0, 0], [0, 0]))
        push!(z.hoppings_offdiagonal, HoppingOffdiagonal(-1.0, 1, 2, [1, 0], [1, 0]))
        @test isempty(simplify(z).hoppings_offdiagonal)
        @test length(simplify(z; tol=-1).hoppings_offdiagonal) == 1
    end

    @testset "squarify and chern number" begin
        uc = make_unitcell([1.0 0.5; 0.0 0.8]; OrbitalType=Symbol)
        addorbital!(uc, :A, FractCoord([0, 0], [0.0, 0.0]))
        addorbital!(uc, :B, FractCoord([0, 0], [0.5, 0.25]))
        sq = squarify(uc)
        @test sq.latticevectors == [1.0 0.0; 0.0 1.0]
        @test numorbital(sq) == 2
        @test all(fc -> all(iszero, fc.whole) && all(iszero, fc.fraction), [getorbitalcoord(sq, i) for i in 1:2])

        ham = FullHamiltonian(uc)
        push!(ham.hoppings_offdiagonal, HoppingOffdiagonal(1.0, 1, 2, [0, 0], [1, 0]))
        push!(ham.pairings, Pairing(0.4, 1, 2, [0, 0], [0, 1]))
        sqham = squarify(ham)
        @test sqham isa FullHamiltonian{Symbol}
        @test sqham.unitcell.latticevectors == [1.0 0.0; 0.0 1.0]
        @test length(sqham.hoppings_offdiagonal) == 1 && length(sqham.pairings) == 1
        sqhfb = squarify(HFBHamiltonian(ham))
        @test sqhfb isa HFBHamiltonian{Symbol}
        @test length(sqhfb.pairings) == 1

        # Qi-Wu-Zhang model: sin kx σx + sin ky σy + (m + cos kx + cos ky) σz
        function qwz(m)
            c = make_unitcell([1.0 0.0; 0.0 1.0]; OrbitalType=Symbol)
            addorbital!(c, :A, FractCoord([0, 0], [0.0, 0.0]))
            addorbital!(c, :B, FractCoord([0, 0], [0.0, 0.0]))
            hops = Hopping[
                HoppingDiagonal(m, 1, [0, 0]),
                HoppingDiagonal(-m, 2, [0, 0]),
                HoppingOffdiagonal(0.5, 1, 1, [0, 0], [1, 0]),
                HoppingOffdiagonal(0.5, 1, 1, [0, 0], [0, 1]),
                HoppingOffdiagonal(-0.5, 2, 2, [0, 0], [1, 0]),
                HoppingOffdiagonal(-0.5, 2, 2, [0, 0], [0, 1]),
                HoppingOffdiagonal(-0.5im, 1, 2, [0, 0], [1, 0]),
                HoppingOffdiagonal(0.5im, 1, 2, [0, 0], [-1, 0]),
                HoppingOffdiagonal(-0.5, 1, 2, [0, 0], [0, 1]),
                HoppingOffdiagonal(0.5, 1, 2, [0, 0], [0, -1]),
            ]
            return (c, hops)
        end
        (c, hops) = qwz(1.0)
        gen = Generator.hopping_inplace(c, hops)
        out = zeros(ComplexF64, 2, 2)
        (kx, ky) = (0.3, -0.8)
        gen([kx, ky], out)
        @test out ≈ sin(kx) * [0 1; 1 0] + sin(ky) * [0 -im; im 0] + (1 + cos(kx) + cos(ky)) * [1 0; 0 -1]
        ch = chernnumber(c, hops, 12, 12, [1])
        @test isapprox(abs(ch), 1; atol=1e-8)
        @test isapprox(chernnumber(c, hops, 12, 12, [2]), -ch; atol=1e-8)
        @test isapprox(chernnumber(c, hops, 12, 12, [1, 2]), 0; atol=1e-8)
        (c3, hops3) = qwz(3.0)
        @test isapprox(chernnumber(c3, hops3, 12, 12, [1]), 0; atol=1e-8)
    end
end
