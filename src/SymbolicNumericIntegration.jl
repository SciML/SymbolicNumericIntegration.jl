module SymbolicNumericIntegration

using DataDrivenDiffEq: DataDrivenCommonOptions
using DataDrivenSparse: STLSQ, SparseLinearSolver
using DataStructures: Queue
using LinearAlgebra: diag, qr
using Random: AbstractRNG, TaskLocalRNG, default_rng
using SpecialFunctions: cosint, erfi, expint, sinint
using StatsAPI: coef
using Statistics: mean, std
using SymbolicLimits: limit
using SymbolicUtils: @acrule, @rule, @syms, BasicSymbolic, arguments, expand, issym, operation,
    simplify, substitute
using SymbolicUtils.Code: toexpr
using SymbolicUtils.Rewriters: Chain, Fixpoint, PassThrough, Prewalk
import Symbolics
using Symbolics: @register_derivative, @register_symbolic, @variables, Differential, Equation,
    Num, build_function, expand_derivatives, get_variables, scalarize, unwrap, value
using TermInterface: iscall

"""
    NumericalPlan

Internal configuration for the numerical verification stage of symbolic-numeric
integration. This type and its fields are implementation details, not an extension
interface or part of the public API.
"""
struct NumericalPlan{R <: AbstractRNG}
    abstol::Float64
    radius::Float64
    complex_plane::Bool
    opt
    rng::R
end

function NumericalPlan(abstol, radius, complex_plane, opt; rng = default_rng())
    return NumericalPlan{typeof(rng)}(abstol, radius, complex_plane, opt, rng)
end

default_plan(; rng = default_rng()) = NumericalPlan(1.0e-6, 5.0, true, STLSQ(exp.(-10:1:0)); rng)

include("utils.jl")
include("tree.jl")
include("special.jl")

include("cache.jl")
include("roots.jl")

include("rules.jl")
include("candidates.jl")
include("homotopy.jl")

export Ei, Si, Ci, Li

include("numeric_utils.jl")
include("sparse.jl")
include("integral.jl")

export integrate, generate_basis, best_hints

include("symbolic.jl")

using PrecompileTools: @compile_workload, @setup_workload

@setup_workload begin
    @compile_workload begin
        @variables x
        integrate(x, x; symbolic = true, detailed = false)
        integrate(exp(-x), (x, 0, Inf); symbolic = true, detailed = false)
    end
end

end # module
