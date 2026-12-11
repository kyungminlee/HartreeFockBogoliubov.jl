using LinearAlgebra
using HartreeFockBogoliubov.LinearizedGap

# Jacobian of the self-consistency map Δ → t → Δ at zero mean field,
# by central finite difference
function pairing_jacobian(solver; ε=1E-5)
    n = length(make_hfbfield(solver).Δ)
    jacobian = zeros(ComplexF64, (n, n))
    for b in 1:n
        fp = make_hfbfield(solver)
        fm = make_hfbfield(solver)
        fp.Δ[b] = ε
        fm.Δ[b] = -ε
        dp = make_hfbfield(solver, next_hfbamplitude(solver, fp)).Δ
        dm = make_hfbfield(solver, next_hfbamplitude(solver, fm)).Δ
        jacobian[:, b] = (dp - dm) / (2ε)
    end
    return jacobian
end

@testset "LinearizedGap" begin
    @testset "attractive Hubbard" begin
        # On-site attraction only: single pairing channel, and the kernel is
        # the BCS expression |U|/N Σ tanh(ξ/2T) / (2ξ)
        (μ, t, U, T, n) = (0.3, 1.0, -4.0, 0.5, 4)
        solver = HFBSolver(make_hubbard(μ, t, U, 0.0), [n, n], T)
        kernel = linearizedpairingkernel(solver)
        npairing = length(solver.hfbcomputer.Δ_registry)
        @test npairing == 1
        @test size(kernel) == (npairing, npairing)
        @test all(isfinite, kernel)
        @test kernel ≈ kernel'

        ks = [2π * (i-1) / n for i in 1:n]
        ξs = [-2 * t * (cos(kx) + cos(ky)) - μ for kx in ks for ky in ks]
        bcs = abs(U) / n^2 * sum(tanh(ξ / (2 * T)) / (2 * ξ) for ξ in ξs)
        @test kernel[1, 1] ≈ bcs
        @test isapprox(kernel, pairing_jacobian(solver); atol=1E-7)
    end

    @testset "extended Hubbard" begin
        # With the same coupling in every channel, K = V⋅χ is proportional to the
        # (Hermitian, positive semidefinite) pair susceptibility χ
        let solver = HFBSolver(make_hubbard(0.3, 1.0, -2.0, -2.0), [4, 6], 0.3)
            kernel = linearizedpairingkernel(solver)
            npairing = length(solver.hfbcomputer.Δ_registry)
            @test npairing > 1
            @test size(kernel) == (npairing, npairing)
            @test all(isfinite, kernel)
            @test isapprox(kernel, kernel'; atol=1E-10)
            @test all(>=(-1E-10), eigvals(Hermitian(kernel)))
            @test isapprox(kernel, pairing_jacobian(solver); atol=1E-7)
        end

        # With different couplings, K = V⋅χ is no longer Hermitian, but still
        # is the Jacobian of the self-consistency map
        for (μ, U, V, T, shape) in [(0.3, -4.0, -1.5, 0.5, [4, 4]),
                                    (0.0, -4.0, -1.0, 0.2, [4, 4]),
                                    (0.3, -4.0, -1.5, 0.5, [3, 5])]
            solver = HFBSolver(make_hubbard(μ, 1.0, U, V), shape, T)
            kernel = linearizedpairingkernel(solver)
            npairing = length(solver.hfbcomputer.Δ_registry)
            @test size(kernel) == (npairing, npairing)
            @test all(isfinite, kernel)
            @test isapprox(kernel, pairing_jacobian(solver); atol=1E-7)
        end
    end
end
