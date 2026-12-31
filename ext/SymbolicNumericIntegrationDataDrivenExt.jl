module SymbolicNumericIntegrationDataDrivenExt

using DataDrivenDiffEq: DataDrivenCommonOptions
using DataDrivenSparse: AbstractSparseRegressionAlgorithm, SparseLinearSolver
using StatsAPI: coef
using SymbolicNumericIntegration: solve_sparse_coefficients
import SymbolicNumericIntegration: _sparse_coefficients

function _sparse_coefficients(A, b, opt::AbstractSparseRegressionAlgorithm)
    solver = SparseLinearSolver(
        opt; options = DataDrivenCommonOptions(verbose = false, maxiters = 1000)
    )
    return solve_sparse_coefficients(A, b) do X, targets
        res, _... = solver(X, targets)
        vec(coef(first(res)))
    end
end

end
