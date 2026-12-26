using SymbolicNumericIntegration
using SymbolicNumericIntegration: DefaultSTLSQ, NumericalPlan, _solve_sparse_linear,
    _stlsq_solve, apply_partial_int_rules, factor_rational, inverse, is_linear_poly,
    is_poly, kernel, poly_deg, simplify_trigs, sparse_coefficients
using Symbolics
using Test

@testset "built-in STLSQ solver" begin
    M = [1.0 0.0 0.0; 1.0 1.0 0.0; 1.0 2.0 4.0; 1.0 3.0 9.0; 1.0 4.0 16.0]
    true_q = [2.0, 0.0, -0.5]
    y = M * true_q
    thresholds = exp.(-10:1:0)

    q = @inferred _stlsq_solve(M, y, thresholds)
    @test q ≈ true_q atol = 1.0e-10
    @test q[2] == 0.0

    # Unsorted thresholds are handled without mutating the caller's vector
    unsorted = reverse(thresholds)
    unsorted_copy = copy(unsorted)
    q_unsorted = _stlsq_solve(M, y, unsorted)
    @test unsorted == unsorted_copy
    @test q_unsorted ≈ true_q atol = 1.0e-10

    # Float32 generic element type support
    M32 = Float32.(M)
    y32 = Float32.(y)
    q32 = @inferred _stlsq_solve(M32, y32, Float32.(thresholds))
    @test eltype(q32) == Float32
    @test q32 ≈ Float32.(true_q) atol = 1.0e-4

    # Complex linear system through sparse_coefficients
    Mc = [
        1.0 + 0.0im 0.0 + 0.0im 1.0 + 1.0im
        1.0 + 1.0im 2.0 + 0.0im 0.0 + 1.0im
        2.0 - 1.0im 0.0 + 1.0im 1.0 + 0.0im
        0.5 + 0.5im 1.0 - 1.0im 2.0 + 0.0im
    ]
    qc_true = [0.5 + 0.25im, 0.0 + 0.0im, 0.25 - 0.5im]
    rhs = Mc * qc_true
    Ac = Mc ./ rhs
    plan = NumericalPlan(1.0e-6, 5.0, true, DefaultSTLSQ(thresholds))
    qc = sparse_coefficients(Ac, ones(1, size(Ac, 1)), plan)
    @test qc ≈ qc_true atol = 1.0e-8
    @test qc[2] == 0.0

    # Unsupported optimizer without DataDrivenSparse loaded throws ArgumentError
    @test_throws ArgumentError _solve_sparse_linear(:unsupported, M, y)
    bad_plan = NumericalPlan(1.0e-6, 5.0, true, :unsupported)
    @test_throws ArgumentError sparse_coefficients(M, ones(1, size(M, 1)), bad_plan)
end

@testset "direct rule dispatch" begin
    @variables x y

    @test poly_deg(3) == 0
    @test poly_deg(x) == 1
    @test poly_deg(2x + 1) == 1
    @test poly_deg(x^3 + 2x) == 3
    @test isnan(poly_deg(x^-1))
    @test isnan(poly_deg(sin(x)))
    @test is_poly(x^2 + 3x + 1)
    @test !is_poly(sin(x))
    @test is_linear_poly(2x + 5)
    @test !is_linear_poly(x^2 + 1)

    @test isequal(kernel(x^2), x^2)
    @test isequal(kernel(sin(x)), sin(x))
    @test isequal(kernel(exp(x + y)), exp(x) * exp(y))
    @test isequal(kernel(x * cos(2x)), x * cos(2x))
    @test isequal(kernel(log(x)), 1)

    @test isequal(inverse(1 / x), x)
    @test isequal(inverse(x^-1), x)
    @test isequal(inverse(x / y), y / x)
    @test isequal(inverse(x^2), (1 / x)^2)

    @test isequal(factor_rational(1 / (x + 1)), 1 / (x + 1))
    @test isequal(factor_rational(x), x)

    @test isequal(simplify_trigs(tan(x)), sin(x) / cos(x))
    @test isequal(simplify_trigs(cot(x)), cos(x) / sin(x))
    @test isequal(simplify_trigs(tanh(x)), sinh(x) / cosh(x))
    @test isequal(simplify_trigs(exp(x) * exp(y)), exp(x + y))
    @test isequal(simplify_trigs(sin(x + y)), sin(x) * cos(y) + cos(x) * sin(y))
    @test isequal(simplify_trigs(sin(2x)), 2 * sin(x) * cos(x))

    # apply_partial_int_rules representative coverage
    for (expr, expected_du) in [
            (sin(x), x),
            (cos(x), x),
            (exp(x), x),
            (log(x), x),
            (sqrt(x), x),
            (1 / log(x), x),
            (asin(x), x),
            (asinh(x), x),
            (x^2, x),
            (x^-1, x),
            (1, 1),
        ]
        y_out, dy_out = apply_partial_int_rules(expr, x)
        @test y_out !== nothing
        @test isequal(dy_out, expected_du)
    end
end
