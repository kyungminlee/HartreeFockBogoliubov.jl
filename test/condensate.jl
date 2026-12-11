using LinearAlgebra
using Random

# Bosons on a hypercubic lattice with one orbital per unit cell:
#   -t Σ_<r,r'> (b†(r) b(r') + h.c.) - μ Σ_r b†(r) b(r) + v Σ_r b†(r) b†(r) b(r) b(r)
function make_bosehubbard(d::Integer, μ::Real, t::Real, v::Real)
    unitcell = makeunitcell(Matrix{Float64}(I, d, d); OrbitalType=Symbol)
    addorbital!(unitcell, :A, FractCoord(zeros(Int, d), zeros(d)))
    ham = FullHamiltonian(unitcell; statistics=Bosonic())
    addhopping!(ham, hoppingbycarte(unitcell, -μ, :A, zeros(d)))
    for a in 1:d
        e = zeros(d)
        e[a] = 1
        addhopping!(ham, hoppingbycarte(unitcell, -t, :A, :A, zeros(d), e))
    end
    addinteraction!(ham, interactionbycarte(unitcell, v, :A, :A, zeros(d), zeros(d); statistics=Bosonic()))
    return ham
end

# Selfconsistent solution of the model above with a condensate, by iteration of
#   ρ = <b̃† b̃>, s = <b̃ b̃>, n = |<b>|²  (condensate real and positive)
# with ξ(k) = ε(k) - μ + 4v(ρ + n), Δ = 2v(s + n), and
#   0 = ε(0) - μ + 2v n + 4v ρ + 2v s.
function bosehubbard_bruteforce(d, μ, t, v, L, T; maxiter=5000, tol=1e-13)
    grid = vec(collect(Iterators.product(ntuple(_ -> [2π * i / L for i in 0:L-1], d)...)))
    ε(k) = -2t * sum(cos, k)
    (ρ, s) = (0.0, 0.0)
    n = 1.1 * (μ + 2d * t) / (2v)
    for _ in 1:maxiter
        ξ(k) = ε(k) - μ + 4v * (ρ + n)
        Δ = 2v * (s + n)
        E(k) = sqrt(ξ(k)^2 - Δ^2)
        ρ2 = sum((ξ(k) / E(k) * bose_coth(E(k), T) - 1) / 2 for k in grid) / length(grid)
        s2 = sum(-Δ / (2E(k)) * bose_coth(E(k), T) for k in grid) / length(grid)
        n2 = (μ + 2d * t - 4v * ρ2 - 2v * s2) / (2v)
        change = max(abs(ρ2 - ρ), abs(s2 - s), abs(n2 - n))
        (ρ, s, n) = (ρ2, s2, n2)
        change < tol && break
    end
    return (ρ, s, n)
end

# Two orbitals per unit cell, with on-site repulsion (bounded from below):
# the ladder above, plus u Σ_r [ n_A (n_A - 1) + n_B (n_B - 1) ]
function make_bosedimer(μA::Real, μB::Real, t::Real, u::Real, V::Real, δ::Number)
    ham = make_boseladder(μA, μB, t, V, δ)
    unitcell = ham.unitcell
    addinteraction!(ham, interactionbycarte(unitcell, u, :A, :A, [0.0], [0.0]; statistics=Bosonic()))
    addinteraction!(ham, interactionbycarte(unitcell, u, :B, :B, [0.0], [0.0]; statistics=Bosonic()))
    return ham
end

@testset "condensate" begin
    @testset "amplitude" begin
        solver = HFBSolver(make_boseladder(-3.0, -3.5, 1.0, 0.4, 0.2 + 0.1im), [6], 0.3)
        computer = solver.hfbcomputer
        φ = [0.3 + 0.4im, -0.7 + 0.1im]
        amplitude = condensateamplitude(solver, φ)
        @test amplitude isa HFBAmplitude
        @test !isempty(computer.ρ_registry) && !isempty(computer.t_registry)
        for (idx, (_, i, j, _)) in enumerate(computer.ρ_registry)
            @test amplitude.ρ[idx] ≈ φ[i] * conj(φ[j])
        end
        for (idx, (_, i, j, _)) in enumerate(computer.t_registry)
            @test amplitude.t[idx] ≈ φ[i] * φ[j]
        end
        other = condensateamplitude(computer, φ)
        @test other.ρ == amplitude.ρ && other.t == amplitude.t
        zero_amplitude = condensateamplitude(solver, [0.0, 0.0])
        @test all(iszero, zero_amplitude.ρ) && all(iszero, zero_amplitude.t)
    end

    @testset "errors" begin
        solver = HFBSolver(make_boseladder(-3.0, -3.5, 1.0, 0.4, 0.2 + 0.1im), [6], 0.3)
        amplitude = make_hfbamplitude(solver)
        field = make_hfbfield(solver)
        for φ in ([1.0], [1.0, 2.0, 3.0], ComplexF64[])
            @test_throws ArgumentError condensateamplitude(solver, φ)
            @test_throws ArgumentError condensateenergy(solver, amplitude, φ)
            @test_throws ArgumentError condensategradient(solver, amplitude, φ)
            @test_throws ArgumentError solvecondensate(solver, amplitude, φ)
            @test_throws ArgumentError hfbgrandpotential(solver, field, φ)
            @test_throws ArgumentError loop(solver, field, Vector{ComplexF64}(φ), 1)
            @test_throws ArgumentError loop_threaded(solver, field, Vector{ComplexF64}(φ), 1)
        end
        @test_throws ArgumentError solvecondensate(solver, amplitude, [1.0, 1.0]; tolerance=0)
        @test_throws ArgumentError loop(solver, field, ComplexF64[1.0, 1.0], 1; tolerance=-1)

        fsolver = HFBSolver(make_hubbard(0.3, 1.0, 1.5, 0.7), [2, 2], 0.1)
        famplitude = make_hfbamplitude(fsolver)
        ffield = make_hfbfield(fsolver)
        φ = ones(ComplexF64, 2)
        err = try
            condensateamplitude(fsolver, φ)
        catch e
            e
        end
        @test err isa ArgumentError
        @test occursin("bosonic", err.msg)
        @test_throws ArgumentError condensateenergy(fsolver, famplitude, φ)
        @test_throws ArgumentError condensategradient(fsolver, famplitude, φ)
        @test_throws ArgumentError solvecondensate(fsolver, famplitude, φ)
        @test_throws ArgumentError hfbgrandpotential(fsolver, ffield, φ)
        @test_throws ArgumentError loop(fsolver, ffield, φ, 1)
    end

    @testset "energy of a single orbital" begin
        (μ, t, v) = (-1.5, 1.0, 0.25)
        solver = HFBSolver(make_bosehubbard(1, μ, t, v), [8], 0.0)
        empty = make_hfbamplitude(solver)
        for φ in (0.7 + 0.2im, -0.3im, 1.3)
            n = abs2(φ)
            @test condensateenergy(solver, empty, [φ]) ≈ (-2t - μ) * n + v * n^2
            @test condensategradient(solver, empty, [φ]) ≈ [((-2t - μ) + 2v * n) * φ]
        end
        # with fluctuations: 4v ρ̃ |φ|² + v (t̃ conj(φ)² + conj(t̃) φ²)
        (ρ, s) = (0.3, -0.1 + 0.05im)
        amplitude = make_hfbamplitude(solver, (idx, i, j, r) -> ρ, (idx, i, j, r) -> s)
        φ = 0.7 + 0.2im
        n = abs2(φ)
        @test condensateenergy(solver, amplitude, [φ]) ≈
              (-2t - μ) * n + v * n^2 + 4v * ρ * n + 2v * real(s * conj(φ)^2)
        @test condensategradient(solver, amplitude, [φ]) ≈
              [((-2t - μ) + 2v * n + 4v * ρ) * φ + 2v * s * conj(φ)]
        @test condensateenergy(solver, amplitude, [0.0]) == 0
        @test all(iszero, condensategradient(solver, amplitude, [0.0]))
    end

    @testset "gradient is the derivative of the energy" begin
        rng = MersenneTwister(1)
        models = [
            make_bosechain(-2.5, 1.0, 0.5, 0.2 + 0.1im),
            make_boseladder(-3.0, -3.5, 1.0, 0.4, 0.2 + 0.1im),
            make_bosedimer(-1.0, -1.4, 1.0, 0.3, 0.4, 0.2 + 0.1im),
            make_bosehubbard(2, -4.5, 1.0, 0.3),
        ]
        for ham in models
            solver = HFBSolver(ham, fill(4, dimension(ham.unitcell)), 0.2)
            computer = solver.hfbcomputer
            norb = numorbitals(ham.unitcell)
            amplitude = make_hfbamplitude(
                computer,
                (idx, i, j, r) -> computer.ρ_registry[idx][1] ? rand(rng) : randn(rng, ComplexF64),
                (idx, i, j, r) -> randn(rng, ComplexF64))
            φ = randn(rng, ComplexF64, norb)
            g = condensategradient(solver, amplitude, φ)
            @test length(g) == norb
            h = 1e-5
            for i in 1:norb, (unit, part) in ((1.0, real), (1.0im, imag))
                δ = zeros(ComplexF64, norb)
                δ[i] = unit * h
                slope = (condensateenergy(solver, amplitude, φ + δ) -
                         condensateenergy(solver, amplitude, φ - δ)) / (2h)
                @test isapprox(slope, 2 * part(g[i]); atol=1e-7)
            end
            # the phase of the condensate matters only through the pairings
            @test condensateenergy(computer, amplitude, φ) ≈ condensateenergy(solver, amplitude, φ)
            @test condensateenergy(solver, amplitude, -φ) ≈ condensateenergy(solver, amplitude, φ)
        end
    end

    @testset "Gross-Pitaevskii" begin
        (μ, t, v) = (-1.5, 1.0, 0.25)
        solver = HFBSolver(make_bosehubbard(1, μ, t, v), [8], 0.0)
        empty = make_hfbamplitude(solver)
        for guess in ([0.3], [2.0 + 1.0im], [-0.1im])
            φ = solvecondensate(solver, empty, guess)
            @test abs2(φ[1]) ≈ (μ + 2t) / (2v)
            # the phase is that of the starting point
            @test isapprox(angle(φ[1]), angle(guess[1]); atol=1e-6)
            @test maximum(abs, condensategradient(solver, empty, φ)) <= 1e-10
        end
        @test solvecondensate(solver.hfbcomputer, empty, [0.3]) ≈ solvecondensate(solver, empty, [0.3])
        # zero is a stationary point
        @test solvecondensate(solver, empty, [0.0]) == [0.0]
        # no condensate below the band
        below = HFBSolver(make_bosehubbard(1, -2.5, t, v), [8], 0.0)
        @test isapprox(solvecondensate(below, make_hfbamplitude(below), [0.5]), [0.0]; atol=1e-4)
        err = try
            solvecondensate(solver, empty, [0.3]; maxiter=1)
        catch e
            e
        end
        @test err isa ErrorException && occursin("did not converge", err.msg)
        # only a repulsion between the two orbitals: no minimum
        unbounded = HFBSolver(make_boseladder(0.5, 0.2, 1.0, 0.4, 0.0), [6], 0.0)
        @test_throws ErrorException solvecondensate(unbounded, make_hfbamplitude(unbounded), [1.0, 1.0])
        field = make_hfbfield(unbounded, condensateamplitude(unbounded, [1.0, 1.0]))
        @test_throws Exception loop(unbounded, field, ComplexF64[1.0, 1.0], 5)

        # two orbitals, with a fixed pairing which fixes the phase
        ladder = HFBSolver(make_bosedimer(-1.0, -1.4, 1.0, 0.3, 0.4, 0.2 + 0.1im), [6], 0.0)
        lempty = make_hfbamplitude(ladder)
        φ = solvecondensate(ladder, lempty, [1.0, 1.0])
        @test maximum(abs, condensategradient(ladder, lempty, φ)) <= 1e-10
        @test all(x -> abs(x) > 0.1, φ)
        e = condensateenergy(ladder, lempty, φ)
        @test e < 0
        rng = MersenneTwister(2)
        for _ in 1:10
            @test condensateenergy(ladder, lempty, φ + 1e-3 * randn(rng, ComplexF64, 2)) > e
        end
    end

    @testset "Bogoliubov spectrum" begin
        (μ, t, v) = (-1.5, 1.0, 0.25)
        solver = HFBSolver(make_bosehubbard(1, μ, t, v), [8], 0.0)
        φ = solvecondensate(solver, make_hfbamplitude(solver), [0.5 + 0.5im])
        n = abs2(φ[1])
        field = make_hfbfield(solver, condensateamplitude(solver, φ))
        hk = make_hamiltonian(solver, field)
        for k in (0.3, 1.0, 2.5, Float64(π))
            (E, _) = paraunitaryeigen(hk([k]))
            ε = 2t * (1 - cos(k))
            @test E ≈ fill(sqrt(ε * (ε + 4v * n)), 2)
        end
        # the zero mode at zero momentum
        @test isapprox(minimum(eigvals(Hermitian(hk([0.0])))), 0; atol=1e-8)
        # which is an error, not a meaningless result
        err = try
            next_hfbamplitude(solver, field)
        catch e
            e
        end
        @test err isa ArgumentError && occursin("condensate", err.msg)
        @test_throws ArgumentError loop(solver, field, copy(φ), 1)
        @test_throws ArgumentError hfbgrandpotential(solver, field, φ)
        @test_throws ArgumentError paraunitaryeigen([1.0 1.0; 1.0 1.0])
        # and no stable quasiparticles with a smaller condensate
        small = make_hfbfield(solver, condensateamplitude(solver, 0.9 * φ))
        @test_throws ArgumentError next_hfbamplitude(solver, small)
    end

    @testset "selfconsistent solution" begin
        for (d, L, T) in ((1, 8, 0.0), (2, 6, 0.0), (2, 6, 0.4))
            (t, v) = (1.0, 0.25)
            μ = -2d * t + 0.5
            solver = HFBSolver(make_bosehubbard(d, μ, t, v), fill(L, d), T)
            gp = solvecondensate(solver, make_hfbamplitude(solver), [0.6 + 0.3im])
            condensate = 1.1 * gp
            field = make_hfbfield(solver, condensateamplitude(solver, condensate))
            changes = Float64[]
            result = loop(solver, field, condensate, 500;
                          tolerance=1e-12, callback=(i, n, change) -> push!(changes, change))
            @test result[2] === field && result[3] === condensate
            @test length(changes) < 500 && changes[end] <= 1e-12
            amplitude = result[1]

            (ρ, s, n) = bosehubbard_bruteforce(d, μ, t, v, L, T)
            @test n > 0.5
            @test isapprox(abs2(condensate[1]), n; atol=1e-9)
            @test isapprox(amplitude.ρ[1], ρ; atol=1e-9)
            # s is for a real condensate: the anomalous amplitude follows the phase
            @test isapprox(amplitude.t[1], s * cis(2 * angle(condensate[1])); atol=1e-9)
            @test isapprox(angle(condensate[1]), angle(gp[1]); atol=1e-6)
            @test ρ > 0 && s < 0

            # selfconsistency
            next = next_hfbamplitude(solver, field)
            @test isapprox(next.ρ, amplitude.ρ; atol=1e-9) && isapprox(next.t, amplitude.t; atol=1e-9)
            total = make_hfbfield(solver, amplitude + condensateamplitude(solver, condensate))
            @test isapprox(total.Γ, field.Γ; atol=1e-9) && isapprox(total.Δ, field.Δ; atol=1e-9)
            @test maximum(abs, condensategradient(solver, amplitude, condensate)) <= 1e-9
            # the spectrum has a gap
            @test minimum(eigvals(Hermitian(make_hamiltonian(solver, field)(zeros(d))))) > 1e-3

            # threaded
            condensate2 = 1.1 * gp
            field2 = make_hfbfield(solver, condensateamplitude(solver, condensate2))
            calls = Ref(0)
            (amplitude2, _, _) = loop_threaded(solver, field2, condensate2, 500;
                                               tolerance=1e-12, callback=(i, n) -> (calls[] += 1))
            @test calls[] == length(changes)
            @test isapprox(condensate2, condensate; atol=1e-9)
            @test isapprox(amplitude2.ρ, amplitude.ρ; atol=1e-9)
            @test isapprox(field2.Γ, field.Γ; atol=1e-9) && isapprox(field2.Δ, field.Δ; atol=1e-9)

            # grand potential: energy of the state, and stationary at the solution
            (E, S, Ω) = hfbgrandpotential(solver, field, condensate)
            N = L^d
            @test Ω ≈ (E - T * S) / N
            (E0, S0, Ω0) = hfbfreeenergy(solver, field, make_hfbfield(solver, amplitude))
            ec = condensateenergy(solver, amplitude, condensate)
            @test E ≈ E0 + N * ec && S ≈ S0 && Ω ≈ Ω0 + ec
            T == 0 && @test S == 0
            # the Gross-Pitaevskii state is a Gaussian state without fluctuations
            T == 0 && @test Ω < condensateenergy(solver, make_hfbamplitude(solver), gp)
            h = 1e-4
            for δ in ([1.0 + 0im], [1.0im])
                slope = (hfbgrandpotential(solver, field, condensate + h * δ)[3] -
                         hfbgrandpotential(solver, field, condensate - h * δ)[3]) / (2h)
                @test isapprox(slope, 0; atol=1e-7)
            end
            rng = MersenneTwister(3)
            δfield = make_hfbfield(solver)
            δfield.Γ .= [computer_isdiag ? randn(rng) + 0im : randn(rng, ComplexF64)
                         for computer_isdiag in first.(solver.hfbcomputer.Γ_registry)]
            δfield.Δ .= randn(rng, ComplexF64, length(δfield.Δ))
            # (the third derivative is large, since the gap is small)
            h = 1e-5
            slope = (hfbgrandpotential(solver, field + h * δfield, condensate)[3] -
                     hfbgrandpotential(solver, field - h * δfield, condensate)[3]) / (2h)
            @test isapprox(slope, 0; atol=1e-7)
        end
    end

    @testset "two orbitals" begin
        solver = HFBSolver(make_bosedimer(-1.0, -1.4, 1.0, 0.3, 0.4, 0.0), [8], 0.1)
        gp = solvecondensate(solver, make_hfbamplitude(solver), [1.0, 1.0])
        condensate = Vector{ComplexF64}(1.1 * gp)
        field = make_hfbfield(solver, condensateamplitude(solver, condensate))
        changes = Float64[]
        (amplitude, _, _) = loop(solver, field, condensate, 1000;
                                 tolerance=1e-11, callback=(i, n, change) -> push!(changes, change))
        @test changes[end] <= 1e-11
        @test all(x -> abs(x) > 0.1, condensate)
        @test maximum(abs, condensategradient(solver, amplitude, condensate)) <= 1e-9
        next = next_hfbamplitude(solver, field)
        @test isapprox(next.ρ, amplitude.ρ; atol=1e-8) && isapprox(next.t, amplitude.t; atol=1e-8)
        total = make_hfbfield(solver, amplitude + condensateamplitude(solver, condensate))
        @test isapprox(total.Γ, field.Γ; atol=1e-8) && isapprox(total.Δ, field.Δ; atol=1e-8)
        (E, S, Ω) = hfbgrandpotential(solver, field, condensate)
        @test S > 0 && isfinite(Ω)
    end
end
