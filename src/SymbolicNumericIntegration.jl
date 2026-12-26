module SymbolicNumericIntegration

using DataStructures: Queue
using LinearAlgebra: diag, mul!, qr
using SpecialFunctions: cosint, erfi, expint, sinint
using Statistics: mean, std
using SymbolicLimits: limit
using SymbolicUtils: @acrule, @rule, @syms, BasicSymbolic, arguments, expand, issym, operation,
    simplify, substitute, unwrap_const
using SymbolicUtils.Code: toexpr
using SymbolicUtils.Rewriters: Chain, Fixpoint, PassThrough, Prewalk
import Symbolics
using Symbolics: @register_symbolic, @variables, Differential, Equation, Num, build_function,
    expand_derivatives, get_variables, scalarize, unwrap, value
import Symbolics: derivative
using TermInterface: iscall

"""
    DefaultSTLSQ

Internal default sequentially thresholded least squares optimizer so core
package loads do not eagerly depend on `DataDrivenSparse` and its transitive
dependency stack.
"""
struct DefaultSTLSQ{T <: AbstractVector{Float64}}
    thresholds::T
end

const DEFAULT_STLSQ_THRESHOLDS = exp.(-10:1:0)
default_opt() = DefaultSTLSQ(DEFAULT_STLSQ_THRESHOLDS)

"""
    NumericalPlan

Internal configuration for the numerical verification stage of symbolic-numeric
integration. This type and its fields are implementation details, not an extension
interface or part of the public API.
"""
struct NumericalPlan{O}
    abstol::Float64
    radius::Float64
    complex_plane::Bool
    opt::O
    function NumericalPlan(abstol::Real, radius::Real, complex_plane::Bool, opt::O) where {O}
        return new{O}(Float64(abstol), Float64(radius), complex_plane, opt)
    end
end

default_plan() = NumericalPlan(1.0e-6, 5.0, true, default_opt())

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
    @variables x
    @compile_workload begin
        integrate(x, x; symbolic = false, num_steps = 1, num_trials = 1, detailed = false)
        integrate(x, x; symbolic = true, detailed = false)
    end
end

end # module
