using LinearAlgebra

@testset "Pairing" begin
    @testset "term" begin
        p = Pairing(0.3 + 0.1im, 1, 2, [0, 0], [1, 0])
        @test (p.i, p.j, p.Ri, p.Rj) == (1, 2, [0, 0], [1, 0])
        @test p.amplitude == 0.3 + 0.1im
        # c†_j c†_i = -c†_i c†_j: stored in canonical order with the sign flipped
        q = Pairing(0.3 + 0.1im, 2, 1, [1, 0], [0, 0])
        @test (q.i, q.j, q.Ri, q.Rj) == (1, 2, [0, 0], [1, 0])
        @test q.amplitude == -(0.3 + 0.1im)
        @test isapprox(p, Pairing(-(0.3 + 0.1im), 2, 1, [1, 0], [0, 0]))
        @test !isapprox(p, q)
        @test_throws ArgumentError Pairing(1.0, 1, 1, [0, 0], [0, 0])   # Pauli
        @test_throws ArgumentError Pairing(1.0, 1, 2, [0], [0, 0])
        Pairing(1.0, 1, 1, [0, 0], [1, 0])
        @test islocal(p)
        @test !islocal(Pairing(0.5, 1, 2, [3, 1], [4, 1]))
        @test islocal(localized(Pairing(0.5, 1, 2, [3, 1], [4, 1])))
        @test localized(Pairing(0.5, 1, 2, [3, 1], [4, 1])).Rj == [1, 0]
    end

    @testset "addpairing!" begin
        uc = make_unitcell(reshape([1.0], (1, 1)); OrbitalType=Symbol)
        addorbital!(uc, :UP, FractCoord([0], [0.0]))
        addorbital!(uc, :DN, FractCoord([0], [0.0]))
        ham = FullHamiltonian(uc)
        @test isempty(ham.pairings)
        addpairing!(ham, pairingbycarte(uc, 0.4, :UP, :DN, [0.0], [0.0]))
        @test length(ham.pairings) == 1
        addpairing!(ham, pairingbycarte(uc, 0.0, :UP, :DN, [0.0], [1.0]))
        @test length(ham.pairings) == 1    # zero amplitude is dropped
        p = pairingbycarte(uc, 0.4, :DN, :UP, [1.0], [0.0])
        @test (p.i, p.j) == (1, 2) && p.amplitude == -0.4 && p.Rj - p.Ri == [1]
    end

    @testset "two orbitals, exact" begin
        # H = ε (n↑ + n↓) + Δ c†↑ c†↓ + Δ* c↓ c↑
        ε, Δ = 0.3, 0.4 * cis(0.7)
        uc = make_unitcell(reshape([1.0], (1, 1)); OrbitalType=Symbol)
        addorbital!(uc, :UP, FractCoord([0], [0.0]))
        addorbital!(uc, :DN, FractCoord([0], [0.0]))
        ham = FullHamiltonian(uc)
        addhopping!(ham, hoppingbycarte(uc, ε, :UP, [0.0]))
        addhopping!(ham, hoppingbycarte(uc, ε, :DN, [0.0]))
        addpairing!(ham, pairingbycarte(uc, Δ, :UP, :DN, [0.0], [0.0]))
        # an interaction, so that the pair amplitude is collected; fields stay zero
        Spec.addinteraction!(ham, interactionbycarte(uc, -1.0, :UP, :DN, [0.0], [0.0]))

        solver = HFBSolver(ham, [1], 0.0)
        @test length(solver.hfbhamiltonian.pairings) == 1
        @test length(solver.hfbcomputer.pairings) == 1
        field = make_hfbfield(solver)
        H = make_hamiltonian(solver, field)([0.0])
        @test H ≈ H'
        E = sqrt(ε^2 + abs2(Δ))
        @test eigvals(Hermitian(H)) ≈ [-E, -E, E, E]

        # the mean-field Δ matrix does not contain the fixed term
        @test all(iszero, make_Deltamatrix(solver, field)([0.0]))
        P = make_pairingmatrix(solver)([0.0])
        @test P ≈ [0 Δ; -Δ 0]

        # exact ground state in span{|0>, c†↑ c†↓ |0>}
        (vals, vecs) = eigen(Hermitian([0 conj(Δ); Δ 2ε]))
        (a0, a2) = vecs[:, 1]
        amp = HFB.next_hfbamplitude(solver, field)
        (idx,) = [n for (n, (isdiag, i, j, r)) in enumerate(solver.hfbcomputer.t_registry) if (i, j) == (1, 2)]
        @test amp.t[idx] ≈ conj(a0) * a2          # <c↓ c↑>
        for (n, (isdiag, i, j, r)) in enumerate(solver.hfbcomputer.ρ_registry)
            isdiag && @test amp.ρ[n] ≈ abs2(a2)
        end
        # the fixed pairing counts in full in the energy
        (Etot, S, Ω) = HFB.hfbfreeenergy_naive(solver, field)
        @test Etot ≈ vals[1]
    end

    @testset "p-wave chain" begin
        # H = Σ -t c†(x) c(x+1) + h.c. - μ n(x) + Δ c†(x) c†(x+1) + h.c.
        t, μ, Δ = 1.0, 0.3, 0.25 + 0.1im
        uc = make_unitcell(reshape([1.0], (1, 1)); OrbitalType=Symbol)
        addorbital!(uc, :A, FractCoord([0], [0.0]))
        ham = FullHamiltonian(uc)
        addhopping!(ham, hoppingbycarte(uc, -μ, :A, [0.0]))
        addhopping!(ham, hoppingbycarte(uc, -t, :A, :A, [0.0], [1.0]))
        addpairing!(ham, pairingbycarte(uc, Δ, :A, :A, [0.0], [1.0]))
        computer = HFBComputer(HFBHamiltonian(ham), 0.0)
        field = make_hfbfield(computer)
        Hk = make_hamiltonian(computer, field)
        Pk = make_pairingmatrix(computer)
        for k in [0.0, 0.3, 1.1, -2.0, pi]
            H = Hk([k])
            @test H ≈ H'
            ξ = -2t * cos(k) - μ
            E = sqrt(ξ^2 + 4 * abs2(Δ) * sin(k)^2)
            @test eigvals(Hermitian(H)) ≈ [-E, E]
            @test isapprox(Pk([k]), [2im * Δ * sin(k);;]; atol=1e-12)
            @test isapprox(Pk([k]), -transpose(Pk([-k])); atol=1e-12)
        end
    end
end
