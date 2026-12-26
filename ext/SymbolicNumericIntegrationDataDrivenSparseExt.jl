module SymbolicNumericIntegrationDataDrivenSparseExt

using DataDrivenDiffEq: DataDrivenCommonOptions
using DataDrivenSparse: AbstractSparseRegressionAlgorithm, SparseLinearSolver
using StatsAPI: coef
import SymbolicNumericIntegration: _solve_sparse_linear

function _solve_sparse_linear(
        opt::AbstractSparseRegressionAlgorithm, M::AbstractMatrix, y::AbstractVector
    )
    solver = SparseLinearSolver(
        opt;
        options = DataDrivenCommonOptions(
            verbose = false,
            maxiters = 1000
        )
    )
    res, _... = solver(M', permutedims(y))
    return vec(coef(first(res)))
end

end
