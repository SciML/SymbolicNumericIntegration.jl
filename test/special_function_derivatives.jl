using StableRNGs: StableRNG
using SymbolicNumericIntegration: Ci, Ei, Erfi, Li, Si, integrate
using Symbolics: @variables, build_function, derivative
using Test

@variables x

@testset "Special-function derivatives" begin
    t, h = 0.75, 1.0e-5
    for f in (Ei, Si, Ci, Li, Erfi)
        @testset "$f" begin
            differentiated = build_function(derivative(f(2x), x), x; expression = false)
            finite_difference = (f(2 * (t + h)) - f(2 * (t - h))) / (2h)
            @test differentiated(t) ≈ finite_difference rtol = 1.0e-7
        end
    end
end

@testset "Gaussian exponential integrals" begin
    for (integrand, reference) in ((x * exp(-x^2), t -> t * exp(-t^2)), (exp(x^2), t -> exp(t^2)))
        sol, unsolved, _ = integrate(integrand, x; num_trials = 4, rng = StableRNG(41041))
        @test isequal(unsolved, 0)
        differentiated = build_function(derivative(sol, x), x; expression = false)
        for t in (0.25, 1.0)
            @test differentiated(t) ≈ reference(t) rtol = 1.0e-6
        end
    end
end
