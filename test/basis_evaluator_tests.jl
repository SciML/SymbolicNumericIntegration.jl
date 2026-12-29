using Random: randn, seed!
using SymbolicNumericIntegration: best_hints, init_basis_matrix
using Symbolics: @variables, value
using Test

@variables x a
var = value(x)
basis = [x^2 / 2]

@testset "Evaluator reuse without parameters" begin
    evaluator_cache = Ref{Union{Nothing, Tuple}}(nothing)
    seed!(628212)
    A₁, X₁, V₁ = init_basis_matrix(x, var, basis; evaluator_cache)
    evaluators = evaluator_cache[]
    @test evaluators !== nothing
    A₂, X₂, V₂ = init_basis_matrix(x, var, basis; evaluator_cache)
    @test evaluator_cache[] === evaluators
    @test !isequal(X₁, X₂)
    @test all(M -> only(M) ≈ 1, (A₁, V₁, A₂, V₂))
    @test isequal(best_hints(x, var, basis), basis)
    @test isnothing(best_hints(x, var, basis; num_trials = 0))
    @test isnothing(best_hints(x, var, [x]))
end

@testset "Fresh parameter substitutions" begin
    evaluator_cache = Ref{Union{Nothing, Tuple}}(nothing)
    for seed in (628212, 628213)
        seed!(seed)
        parameter = randn()
        seed!(seed)
        A, _, V = init_basis_matrix(a * x, var, basis; evaluator_cache)
        @test evaluator_cache[] === nothing
        @test only(A) ≈ inv(parameter)
        @test only(V) ≈ inv(parameter)
    end
    @test isequal(best_hints(a * x, var, basis), basis)
end
