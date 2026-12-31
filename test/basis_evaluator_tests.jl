using StableRNGs: StableRNG
using SymbolicNumericIntegration: best_hints, default_plan, init_basis_matrix
using Symbolics: @variables, value
using Test

@variables x a
var = value(x)
basis = [x^2 / 2]

@testset "Evaluator reuse without parameters" begin
    evaluator_cache = Ref{Union{Nothing, Tuple}}(nothing)
    plan = default_plan(; rng = StableRNG(628212))
    A₁, X₁, V₁ = init_basis_matrix(x, var, basis; evaluator_cache, plan)
    evaluators = evaluator_cache[]
    @test evaluators !== nothing
    A₂, X₂, V₂ = init_basis_matrix(x, var, basis; evaluator_cache, plan)
    @test evaluator_cache[] === evaluators
    @test !isequal(X₁, X₂)
    @test all(M -> only(M) ≈ 1, (A₁, V₁, A₂, V₂))
    @test isequal(best_hints(x, var, basis; plan), basis)
    @test isnothing(best_hints(x, var, basis; num_trials = 0, plan))
    @test isnothing(best_hints(x, var, [x]; plan))
end

@testset "Fresh parameter substitutions" begin
    evaluator_cache = Ref{Union{Nothing, Tuple}}(nothing)
    for seed in (628212, 628213)
        parameter = randn(StableRNG(seed))
        plan = default_plan(; rng = StableRNG(seed))
        A, _, V = init_basis_matrix(a * x, var, basis; evaluator_cache, plan)
        @test evaluator_cache[] === nothing
        @test only(A) ≈ inv(parameter)
        @test only(V) ≈ inv(parameter)
    end
    plan = default_plan(; rng = StableRNG(628212))
    @test isequal(best_hints(a * x, var, basis; plan), basis)
end
