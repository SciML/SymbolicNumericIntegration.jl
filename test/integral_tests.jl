using StableRNGs: StableRNG
using SymbolicNumericIntegration
using Symbolics
using Test

include("integral_setup.jl")

@testset "rational decomposition" begin
    denominator = expand(x^2 - 5x + 6)
    decomposition = SymbolicNumericIntegration.decompose_rational(denominator; rng = StableRNG(2718))
    product = simplify(expand(denominator * decomposition))
    @test isequal(Symbolics.value(Num(product)), 1)
end

n = test_integrals(;
    symbolic = false, verbose = false, homotopy = true, num_steps = 2,
    num_trials = 10, rng = StableRNG(2718)
)
@test n > 0
