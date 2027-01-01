using Test
using Symbolics: Symbolics, @variables, substitute, value

include("axiom.jl")

expected = value(x^2)
@test accept_integral(value(x^2 + 7), expected, x)
@test accept_integral(expected + (3 + 4im), expected, x)
@test !accept_integral(value(x^2 + x), expected, x)
@test !accept_integral(value(x^2 + a), expected, x)
