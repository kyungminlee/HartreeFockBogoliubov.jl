using LinearAlgebra
using Random
using HartreeFockBogoliubov.Util
using HartreeFockBogoliubov.LinearizedGap
using HartreeFockBogoliubov.Topology
using HartreeFockBogoliubov.Dictify

# Bosons on a chain with one orbital per unit cell:
#   Σ_r [ -t (b†(r) b(r+1) + h.c.) - μ b†(r) b(r) ]
#   + V Σ_r b†(r) b†(r+1) b(r+1) b(r) + δ Σ_r [ b†(r) b†(r+1) + h.c. ]
function make_bosechain(μ::Real, t::Real, V::Real, δ::Number; statistics=Bosonic())
    unitcell = makeunitcell(reshape([1.0], (1, 1)); OrbitalType=Symbol)
    addorbital!(unitcell, :A, FractCoord([0], [0.0]))
    ham = FullHamiltonian(unitcell; statistics=statistics)
    addhopping!(ham, hoppingbycarte(unitcell, -μ, :A, [0.0]))
    addhopping!(ham, hoppingbycarte(unitcell, -t, :A, :A, [0.0], [1.0]))
    iszero(V) || addinteraction!(ham, interactionbycarte(unitcell, V, :A, :A, [0.0], [1.0]; statistics=statistics))
    iszero(δ) || addpairing!(ham, pairingbycarte(unitcell, δ, :A, :A, [0.0], [1.0]; statistics=statistics))
    return ham
end

# Two orbitals per unit cell, at the same position:
#   -t Σ_r [ b†_A(r) b_B(r) + b†_B(r) b_A(r+1) + h.c. ] - Σ_r [ μA n_A(r) + μB n_B(r) ]
#   + V Σ_r b†_A(r) b†_B(r) b_B(r) b_A(r) + Σ_r [ δ b†_B(r) b†_A(r) + h.c. ]
# The fixed pairing is given with the orbitals in decreasing order on purpose.
function make_boseladder(μA::Real, μB::Real, t::Real, V::Real, δ::Number)
    unitcell = makeunitcell(reshape([1.0], (1, 1)); OrbitalType=Symbol)
    addorbital!(unitcell, :A, FractCoord([0], [0.0]))
    addorbital!(unitcell, :B, FractCoord([0], [0.0]))
    ham = FullHamiltonian(unitcell; statistics=Bosonic())
    addhopping!(ham, hoppingbycarte(unitcell, -μA, :A, [0.0]))
    addhopping!(ham, hoppingbycarte(unitcell, -μB, :B, [0.0]))
    addhopping!(ham, hoppingbycarte(unitcell, -t, :A, :B, [0.0], [0.0]))
    addhopping!(ham, hoppingbycarte(unitcell, -t, :B, :A, [0.0], [1.0]))
    addinteraction!(ham, interactionbycarte(unitcell, V, :B, :A, [0.0], [0.0]; statistics=Bosonic()))
    addpairing!(ham, pairingbycarte(unitcell, δ, :B, :A, [0.0], [0.0]; statistics=Bosonic()))
    return ham
end

# coth(E/2T), which is 1 + 2n(E)
bose_coth(E, T) = T == 0 ? 1.0 : coth(E / (2T))

# Momentum sums of the chain with dispersion ξ(k) and pairing Δ(k), for
# (1/2) Σ_k [ξ (b†(k) b(k) + b(-k) b†(-k)) + Δ b†(k) b†(-k) + conj(Δ) b(-k) b(k)]:
#   <b†(k) b(k)> = (ξ/E coth(E/2T) - 1)/2,  <b(-k) b(k)> = -Δ/(2E) coth(E/2T)
function chain_amplitudes(ξ, Δ, ks, T)
    (ρ0, ρ1, t1) = (0.0, 0.0, 0.0im)
    for k in ks
        E = sqrt(ξ(k)^2 - abs2(Δ(k)))
        c = bose_coth(E, T)
        ρ0 += (ξ(k) / E * c - 1) / 2
        ρ1 += (ξ(k) / E * c - 1) / 2 * cos(k)
        t1 += -Δ(k) / (2E) * c * cos(k)
    end
    return (ρ0, ρ1, t1) ./ length(ks)
end

# Selfconsistent solution of the chain, by iteration of the three numbers
# ρ0 = <b†(r) b(r)>, ρ1 = <b†(r+1) b(r)>, t1 = <b(r+1) b(r)>
function chain_bruteforce(μ, t, V, δ, ks, T; maxiter=2000, tol=1e-13)
    (ρ0, ρ1, t1) = (0.1, 0.0, 0.0im)
    for iter in 1:maxiter
        ξ(k) = -2t * cos(k) - μ + 2V * ρ0 + 2V * ρ1 * cos(k)
        Δ(k) = 2 * (δ + V * t1) * cos(k)
        new = chain_amplitudes(ξ, Δ, ks, T)
        change = maximum(abs, new .- (ρ0, ρ1, t1))
        (ρ0, ρ1, t1) = new
        change < tol && break
    end
    return (ρ0, ρ1, t1)
end

function chain_solution(μ, t, V, δ, n, T)
    solver = HFBSolver(make_bosechain(μ, t, V, δ), [n], T)
    field = make_hfbfield(solver)
    (amp, _) = loop(solver, field, 2000; tolerance=1e-13)
    return (solver, field, amp)
end

@testset "Bosonic" begin
    @testset "statistics" begin
        @test Fermionic() isa ParticleStatistics
        @test Bosonic() isa ParticleStatistics
        ham = make_bosechain(-3.0, 1.0, 0.5, 0.3)
        @test ham.statistics == Bosonic()
        @test FullHamiltonian(ham.unitcell).statistics == Fermionic()
        @test simplify(ham).statistics == Bosonic()
        @test HFBHamiltonian(ham).statistics == Bosonic()
        solver = HFBSolver(ham, [4], 0.1)
        @test solver.hfbcomputer.statistics == Bosonic()
        fsolver = HFBSolver(make_bosechain(-3.0, 1.0, 0.5, 0.3; statistics=Fermionic()), [4], 0.1)
        @test fsolver.hfbcomputer.statistics == Fermionic()
        @test fsolver.eigensolver === HFB.eigh
        @test HFBComputer(ham.unitcell, ham.hoppings_diagonal, ham.hoppings_offdiagonal, 0.1).statistics == Fermionic()
        @test HFBComputer(ham.unitcell, ham.hoppings_diagonal, ham.hoppings_offdiagonal, 0.1;
                          statistics=Bosonic()).statistics == Bosonic()
        @test squarify(ham).statistics == Bosonic()
        @test squarify(HFBHamiltonian(ham)).statistics == Bosonic()
    end

    @testset "terms" begin
        # exchange of the two creation operators: sign for fermions, none for bosons
        @test Pairing(0.5, 2, 1, [0], [1]).amplitude == -0.5
        pb = Pairing(0.5, 2, 1, [0], [1]; statistics=Bosonic())
        @test (pb.amplitude, pb.i, pb.j, pb.Ri, pb.Rj) == (0.5, 1, 2, [1], [0])
        @test InteractionOffdiagonal(0.5, 2, 1, 1, 2, [0], [0], [1], [1]).amplitude == -0.5
        @test InteractionOffdiagonal(0.5, 2, 1, 1, 2, [0], [0], [1], [1]; statistics=Bosonic()).amplitude == 0.5
        @test HFB.PairingMeanField(0.5, (2, 1, [1]), (1, 2, [0])).amplitude == -0.5
        @test HFB.PairingMeanField(0.5, (2, 1, [1]), (1, 2, [0]); statistics=Bosonic()).amplitude == 0.5
        # two bosons on the same orbital are not supported
        @test_throws ArgumentError InteractionDiagonal(1.0, 1, 1, [0], [0]; statistics=Bosonic())
        @test_throws ArgumentError Pairing(1.0, 1, 1, [0], [0]; statistics=Bosonic())
    end

    @testset "boseeinstein" begin
        n = boseeinstein(0.5)
        @test n(1.0) ≈ 1 / (exp(2.0) - 1)
        @test n(1e-8) ≈ 0.5e8 rtol=1e-6
        @test_throws DomainError n(0.0)
        @test_throws DomainError n(-1.0)
        n0 = boseeinstein(0)
        @test n0(1.0) == 0
        @test_throws DomainError n0(-1.0)
        @test_throws ArgumentError boseeinstein(-1.0)
        @test_throws ArgumentError boseeinstein(1.0; ttol=-1.0)
    end

    @testset "paraunitaryeigen" begin
        rng = MersenneTwister(11)
        for n in [1, 2, 3, 5], trial in 1:5
            A = randn(rng, ComplexF64, 2n, 2n)
            H = A' * A + 0.1 * I
            η = Diagonal(vcat(ones(n), -ones(n)))
            (E, T) = paraunitaryeigen(H)
            @test length(E) == 2n && all(E .> 0)
            @test issorted(E[1:n]) && issorted(E[n+1:end])
            @test T' * η * T ≈ η
            @test T' * H * T ≈ Diagonal(E)
            # the energies are the eigenvalues of ηH, in magnitude
            @test sort(E) ≈ sort(abs.(eigvals(η * H)))
        end
        # Bogoliubov-de Gennes structure [A B; conj(B) conj(A)]: both halves are the same
        for n in [1, 2, 4], trial in 1:5
            A = randn(rng, ComplexF64, n, n); A = A' * A + 4n * I
            B = randn(rng, ComplexF64, n, n); B = 0.2 * (B + transpose(B))
            H = [A B; conj(B) conj(A)]
            @test isposdef(Hermitian(H))
            η = Diagonal(vcat(ones(n), -ones(n)))
            (E, T) = paraunitaryeigen(H)
            @test E[1:n] ≈ E[n+1:end]
            @test T' * η * T ≈ η
            @test T' * H * T ≈ Diagonal(E)
        end
        # a single mode: E = sqrt(ξ² - |Δ|²)
        (E, T) = paraunitaryeigen([2.0 0.5im; -0.5im 2.0])
        @test E ≈ [sqrt(3.75), sqrt(3.75)]

        @test_throws ArgumentError paraunitaryeigen([1.0 2.0; 2.0 1.0])
        @test_throws ArgumentError paraunitaryeigen([-1.0 0.0; 0.0 1.0])
        @test_throws ArgumentError paraunitaryeigen(zeros(2, 2))
        @test_throws ArgumentError paraunitaryeigen(ones(3, 3))
        @test_throws ArgumentError paraunitaryeigen(ones(2, 4))
        err = try
            paraunitaryeigen([1.0 2.0; 2.0 1.0]; momentum=[0.25])
        catch e
            e
        end
        @test err isa ArgumentError
        @test occursin("not positive definite at momentum [0.25]", err.msg)
        @test occursin("condensate", err.msg)
    end

    @testset "Hamiltonian matrix" begin
        ham = make_boseladder(-3.0, -3.5, 1.0, 0.4, 0.2 + 0.1im)
        solver = HFBSolver(ham, [6], 0.3)
        rng = MersenneTwister(5)
        amp = make_hfbamplitude(solver)
        amp.ρ[:] = 0.2 * rand(rng, Float64, length(amp.ρ))
        amp.t[:] = 0.2 * rand(rng, ComplexF64, length(amp.t))
        field = make_hfbfield(solver, amp)
        Hk = make_hamiltonian(solver, field)
        hop = make_hoppingmatrix(solver)
        Γ = make_Gammamatrix(solver, field)
        Δ = make_Deltamatrix(solver, field)
        P = make_pairingmatrix(solver)
        for k in [[0.3], [-1.1], [2.5]]
            H = Hk(k)
            @test H ≈ H'
            (h11, h12, h21, h22) = (H[1:2:end, 1:2:end], H[1:2:end, 2:2:end], H[2:2:end, 1:2:end], H[2:2:end, 2:2:end])
            @test h11 ≈ hop(k) + Γ(k)
            @test h22 ≈ transpose(hop(-k) + Γ(-k))
            @test h12 ≈ Δ(k) + P(k)
            # bosonic pairing block: symmetric under (i, k) ↔ (j, -k)
            @test Δ(k) ≈ transpose(Δ(-k))
            @test P(k) ≈ transpose(P(-k))
            @test norm(P(k)) > 0.1
            # eigenvalues come in ± pairs between k and -k
            (e1, T1) = solver.eigensolver(H)
            (e2, _) = solver.eigensolver(Hk(-k))
            @test all(e1[1:2] .> 0) && all(e1[3:4] .< 0)
            @test e1[1:2] ≈ -e2[3:4]
            η = Diagonal([1.0, -1.0, 1.0, -1.0])
            @test T1' * η * T1 ≈ Diagonal([1.0, 1.0, -1.0, -1.0])
            @test T1' * H * T1 ≈ Diagonal(abs.(e1))
        end
    end

    @testset "fixed pairing on a chain" begin
        (μ, t, V, δ, n) = (-3.0, 1.0, 0.5, 0.3, 16)
        ks = [2π * i / n for i in 0:n-1]
        ξ(k) = -2t * cos(k) - μ
        Δ(k) = 2δ * cos(k)
        for T in [0.0, 0.4, 1.5]
            solver = HFBSolver(make_bosechain(μ, t, V, δ), [n], T)
            # zero mean field: free bosons with the fixed pairing
            field = make_hfbfield(solver)
            Hk = make_hamiltonian(solver, field)
            for k in solver.momentumgrid
                E = sqrt(ξ(k[1])^2 - abs2(Δ(k[1])))
                (e, _) = solver.eigensolver(Hk(k))
                @test e ≈ [E, -E]
            end
            amp = next_hfbamplitude(solver, field)
            hint = make_hint(solver, amp)
            (ρ0, ρ1, t1) = chain_amplitudes(ξ, Δ, ks, T)
            @test hint.ρ[:A, :A, [0]] ≈ ρ0
            @test only(v for ((i, j, R), v) in hint.ρ if R != [0]) ≈ ρ1
            @test only(values(hint.t)) ≈ t1
            @test ρ0 > 0 && abs(t1) > 1e-3
            if T == 0
                # quantum depletion only
                @test ρ0 ≈ sum((ξ(k) / sqrt(ξ(k)^2 - Δ(k)^2) - 1) / 2 for k in ks) / n
            end
            amp_t = next_hfbamplitude_threaded(solver, field)
            @test amp_t.ρ ≈ amp.ρ && amp_t.t ≈ amp.t
        end
        # without pairing and at zero temperature nothing is occupied
        solver = HFBSolver(make_bosechain(μ, t, V, 0.0), [n], 0.0)
        amp = next_hfbamplitude(solver, make_hfbfield(solver))
        @test all(iszero, amp.ρ) && all(iszero, amp.t)
        # ... and at finite temperature the Bose-Einstein distribution
        solver = HFBSolver(make_bosechain(μ, t, V, 0.0), [n], 0.8)
        hint = make_hint(solver, next_hfbamplitude(solver, make_hfbfield(solver)))
        @test hint.ρ[:A, :A, [0]] ≈ sum(1 / (exp(ξ(k) / 0.8) - 1) for k in ks) / n
    end

    @testset "selfconsistency: chain" begin
        (μ, t, V, n) = (-3.0, 1.0, 0.5, 12)
        ks = [2π * i / n for i in 0:n-1]
        for (δ, T) in [(0.3, 0.0), (0.3, 0.7), (0.2 - 0.25im, 0.7), (0.0, 1.0)]
            (solver, field, amp) = chain_solution(μ, t, V, δ, n, T)
            @test isvalid(solver, field) && isvalid(solver, amp)
            next = next_hfbfield(solver, field)
            @test isapprox(next.Γ, field.Γ; atol=1e-10)
            @test isapprox(next.Δ, field.Δ; atol=1e-10)

            (ρ0, ρ1, t1) = chain_bruteforce(μ, t, V, δ, ks, T)
            hint = make_hint(solver, amp)
            @test isapprox(hint.ρ[:A, :A, [0]], ρ0; atol=1e-9)
            @test isapprox(only(v for ((i, j, R), v) in hint.ρ if R != [0]), ρ1; atol=1e-9)
            @test isapprox(only(values(hint.t)), t1; atol=1e-9)
            if !iszero(δ)
                @test abs(t1) > 1e-3
                @test abs(ρ1) > 1e-3
            end

            (amp_t, field_t) = loop_threaded(solver, make_hfbfield(solver), 2000; tolerance=1e-13)
            @test isapprox(amp_t.ρ, amp.ρ; atol=1e-9) && isapprox(amp_t.t, amp.t; atol=1e-9)
        end
    end

    @testset "selfconsistency: two orbitals" begin
        (μA, μB, t, V, δ, n, T) = (-3.0, -3.6, 1.0, 0.8, 0.5 + 0.3im, 10, 0.9)
        solver = HFBSolver(make_boseladder(μA, μB, t, V, δ), [n], T)
        field = make_hfbfield(solver)
        (amp, _) = loop(solver, field, 2000; tolerance=1e-13)
        hint = make_hint(solver, amp)

        # Independent calculation: with ψ = (b_A(k), b_B(k), b†_A(-k), b†_B(-k)),
        # H = (1/2) ψ† H(k) ψ and <ψ ψ†> = (1 - exp(-ηH/T))⁻¹ η
        ks = [2π * i / n for i in 0:n-1]
        η = Diagonal([1.0, 1.0, -1.0, -1.0])
        (nA, nB, ρAB, tAB) = (0.1, 0.1, 0.0im, 0.0im)   # <b†_B b_A>, <b_B b_A>
        for iter in 1:2000
            h(k) = [(-μA + V * nB)                      (-t * (1 + cis(-k)) + V * ρAB);
                    (-t * (1 + cis(k)) + V * conj(ρAB))  (-μB + V * nA)]
            D = [0 (δ + V * tAB); (δ + V * tAB) 0]
            (mA, mB, mAB, sAB) = (0.0, 0.0, 0.0im, 0.0im)
            for k in ks
                H = [h(k) D; conj(D) transpose(h(-k))]
                G = inv(I - exp(-(η * H) / T)) * η
                mA += real(G[1, 1]) - 1
                mB += real(G[2, 2]) - 1
                mAB += G[1, 2]       # <b_A b†_B> = <b†_B b_A>
                sAB += G[1, 4]       # <b_A(k) b_B(-k)>
            end
            new = (mA, mB, mAB, sAB) ./ n
            change = maximum(abs, new .- (nA, nB, ρAB, tAB))
            (nA, nB, ρAB, tAB) = new
            change < 1e-13 && break
        end
        @test isapprox(hint.ρ[:A, :A, [0]], nA; atol=1e-9)
        @test isapprox(hint.ρ[:B, :B, [0]], nB; atol=1e-9)
        @test isapprox(hint.ρ[:A, :B, [0]], ρAB; atol=1e-9)
        @test isapprox(hint.t[:A, :B, [0]], tAB; atol=1e-9)
        @test abs(ρAB) > 1e-2 && abs(tAB) > 1e-2 && abs(imag(tAB)) > 1e-3
    end

    @testset "grand potential" begin
        (μ, t, n) = (-3.0, 1.0, 12)
        ks = [2π * i / n for i in 0:n-1]
        # quadratic Hamiltonian: Ω = Σ_k [T log(1 - exp(-E/T)) + (E - ξ)/2] per unit cell
        for δ in [0.0, 0.3, 0.2 - 0.25im], T in [0.0, 0.5, 2.0]
            solver = HFBSolver(make_bosechain(μ, t, 0.0, δ), [n], T)
            (E, S, Ω) = hfbgrandpotential(solver, make_hfbfield(solver))
            expected = 0.0
            for k in ks
                ξ = -2t * cos(k) - μ
                Ek = sqrt(ξ^2 - abs2(2δ * cos(k)))
                expected += (Ek - ξ) / 2
                T > 0 && (expected += T * log(1 - exp(-Ek / T)))
            end
            @test isapprox(Ω, expected / n; atol=1e-12)
            @test S >= 0
            T == 0 && @test S == 0
            @test (E - T * S) / n ≈ Ω
            (E3, S3, Ω3) = HFB.hfbfreeenergy_naive(solver, make_hfbfield(solver))
            @test (E3, S3, Ω3) == (E, S, Ω)
        end

        # interacting: thermodynamic derivatives at the selfconsistent solution
        (V, δ, T) = (0.5, 0.3, 0.7)
        function solution(μ, T)
            (sol, fld, amp) = chain_solution(μ, t, V, δ, n, T)
            return (hfbgrandpotential(sol, fld)..., real(make_hint(sol, amp).ρ[:A, :A, [0]]), sol, fld)
        end
        (E, S, Ω, N, solver, field) = solution(μ, T)
        @test N > 0.01 && S / n > 0.01
        # stationary, and equal to the free energy with the fields of the fixed point
        (E2, S2, Ω2) = hfbfreeenergy(solver, field, next_hfbfield(solver, field))
        @test (E2, S2, Ω2) == (E, S, Ω)
        (_, _, Ω3) = HFB.hfbfreeenergy_naive(solver, field)
        @test isapprox(Ω3, Ω; atol=1e-9)
        rng = MersenneTwister(7)
        for trial in 1:3
            perturbed = deepcopy(field)
            perturbed.Γ .+= 1e-4 * randn(rng, length(field.Γ))
            perturbed.Δ .+= 1e-4 * randn(rng, ComplexF64, length(field.Δ))
            (_, _, Ωp) = hfbgrandpotential(solver, perturbed)
            @test abs(Ωp - Ω) < 1e-6
        end
        h = 1e-4
        dΩdμ = (solution(μ + h, T)[3] - solution(μ - h, T)[3]) / (2h)
        @test isapprox(dΩdμ, -N; atol=1e-7)
        dΩdT = (solution(μ, T + h)[3] - solution(μ, T - h)[3]) / (2h)
        @test isapprox(dΩdT, -S / n; atol=1e-7)
    end

    @testset "no condensate" begin
        # chemical potential above the bottom of the band
        solver = HFBSolver(make_bosechain(-1.0, 1.0, 0.5, 0.0), [8], 0.1)
        field = make_hfbfield(solver)
        err = try
            loop(solver, field, 10)
        catch e
            e
        end
        @test err isa ArgumentError
        @test occursin("not positive definite at momentum", err.msg)
        @test occursin("condensate", err.msg)
        @test_throws ArgumentError next_hfbamplitude(solver, field)
        @test_throws ArgumentError next_hfbfield(solver, field)
        @test_throws ArgumentError hfbgrandpotential(solver, field)
        @test_throws ArgumentError HFB.hfbfreeenergy_naive(solver, field)
        # pairing too strong
        solver = HFBSolver(make_bosechain(-3.0, 1.0, 0.5, 0.8), [8], 0.1)
        @test_throws ArgumentError loop(solver, make_hfbfield(solver), 10)
        # zero mode
        solver = HFBSolver(make_bosechain(-2.0, 1.0, 0.5, 0.0), [8], 0.1)
        @test_throws ArgumentError loop(solver, make_hfbfield(solver), 10)
    end

    @testset "fermionic-only features" begin
        solver = HFBSolver(make_bosechain(-3.0, 1.0, 0.5, 0.3), [8], 0.1)
        field = make_hfbfield(solver)
        @test_throws ArgumentError linearizedpairingkernel(solver)
        @test_throws ArgumentError freeze(solver, field)
        @test_throws ArgumentError freeze(solver.hfbcomputer, field)
    end

    @testset "hint" begin
        (solver, field, amp) = chain_solution(-3.0, 1.0, 0.5, 0.2 - 0.25im, 8, 0.7)
        hint = make_hint(solver, amp)
        back = make_hfbamplitude(solver, hint)
        @test back.ρ == amp.ρ && back.t == amp.t
        # the same amplitudes labeled by the opposite displacement:
        # ρ(i, j, R) = conj(ρ(j, i, -R)) and, for bosons, t(i, j, R) = t(j, i, -R)
        flipped = HFB.HFBAmplitudeHint{Symbol}(
            typeof(hint.ρ)((j, i, -R) => conj(v) for ((i, j, R), v) in hint.ρ),
            typeof(hint.t)((j, i, -R) => v for ((i, j, R), v) in hint.t))
        back = make_hfbamplitude(solver, flipped)
        @test back.ρ ≈ amp.ρ && back.t ≈ amp.t
        @test abs(imag(only(amp.t))) > 1e-3
    end

    @testset "IO" begin
        (solver, field, amp) = chain_solution(-3.0, 1.0, 0.5, 0.2 - 0.25im, 8, 0.7)
        ham = solver.hamiltonian
        for conv in (identity, viajson, viayaml)
            d = conv(dictify(ham))
            @test d["statistics"] == "Bosonic"
            ham2 = objectify(d)
            @test ham2 isa FullHamiltonian{Symbol}
            @test ham2.statistics == Bosonic()
            @test roundtrips(ham)

            hfbham2 = objectify(conv(dictify(solver.hfbhamiltonian)))
            @test hfbham2.statistics == Bosonic()
            @test roundtrips(solver.hfbhamiltonian)

            computer2 = objectify(conv(dictify(solver.hfbcomputer)))
            @test computer2.statistics == Bosonic()
            @test computer2.fermi(-1.0) ≈ 1 + computer2.fermi(1.0)
            @test roundtrips(solver.hfbcomputer)

            solver2 = objectify(conv(dictify(solver)))
            @test solver2.hamiltonian.statistics == Bosonic()
            @test solver2.hfbcomputer.statistics == Bosonic()
            field2 = objectify(conv(dictify(field)))
            amp2 = objectify(conv(dictify(amp)))
            @test field2.Γ == field.Γ && field2.Δ == field.Δ
            @test amp2.ρ == amp.ρ && amp2.t == amp.t
            # the restored solver reproduces the solution
            next = next_hfbamplitude(solver2, field2)
            @test isapprox(next.ρ, amp.ρ; atol=1e-10) && isapprox(next.t, amp.t; atol=1e-10)
            @test hfbgrandpotential(solver2, field2)[3] ≈ hfbgrandpotential(solver, field)[3]

            # data written before the statistics was stored is fermionic
            for obj in (ham, solver.hfbhamiltonian, solver.hfbcomputer)
                old = conv(dictify(obj))
                delete!(old, "statistics")
                @test objectify(old).statistics == Fermionic()
            end
            bad = conv(dictify(ham))
            bad["statistics"] = "Anyonic"
            @test_throws ArgumentError objectify(bad)
        end
        fham = make_hubbard(0.3, 1.0, 1.5, 0.7)
        @test dictify(fham)["statistics"] == "Fermionic"
        @test objectify(dictify(fham)).statistics == Fermionic()

        dump2str(f, args...) = (io = IOBuffer(); f(io, args...); String(take!(io)))
        s = dump2str(dumpall, solver)
        @test occursin("Statistics: Bosonic", s)
        fsolver = HFBSolver(fham, [2, 2], 0.1)
        @test occursin("Statistics: Fermionic", dump2str(dumpall, fsolver))
    end
end
