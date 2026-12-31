# solve_sparse returns a sparse set of coefficients q such that
# eq = sum( q[i] * diff(basis[i],x) for i in 1:length(basis) )
function solve_sparse(eq, x, basis; plan = default_plan(), AX = nothing)
    abstol = plan.abstol

    if AX == nothing
        A, _, V = init_basis_matrix(eq, x, basis; plan)
    else
        A, _, V = AX
    end

    # find a linearly independent subset of the basis
    l = find_independent_subset(A; abstol)
    A, V, basis = A[:, l], V[:, l], basis[l]

    y₁, ε₁ = sparse_fit(A, V, basis; plan)
    if ε₁ < abstol
        return y₁, ε₁
    end

    rank = sum(l)

    if rank == 1
        y₂, ε₂ = find_singlet(A, basis; abstol)
        if ε₂ < abstol
            return y₂, ε₂
        end
    elseif rank < 8
        y₃, ε₃ = find_dense(A, basis; abstol)
        if ε₃ < abstol
            return y₃, ε₃
        end
    end

    return y₁, ε₁
end

function prune_basis(eq, x, basis; plan = default_plan())
    A, X = init_basis_matrix(eq, x, basis; plan)
    l = find_independent_subset(A; plan.abstol)
    return basis[l]
end

# init_basis_matrix transforms the integration problem into a linear system
#
# It returns A, X, V, where
#
#   A: the normalized training matrix, we seek a vector q such that A * q = 1
#   X: a vector of complex test points
#   V: a verification matrix of dimensions [nv, size(A,2)]
function init_basis_matrix(eq, x, basis; plan = default_plan(), nv = 1, evaluator_cache = nothing)
    n = length(basis)

    A = zeros(Complex{Float64}, (n + nv, n))
    X = zeros(Complex{Float64}, n + nv)

    evaluators = evaluator_cache === nothing ? nothing : evaluator_cache[]
    if evaluators === nothing
        eq = value(eq)
        basis = value.(basis)
        S = subs_symbols(eq, x)
        if !isempty(S)
            eq = substitute(eq, S)
            basis = [substitute(y, S) for y in basis]
            evaluator_cache = nothing
        end

        evaluators = (fun!(eq, x), deriv_fun!.(basis, x))
        if evaluator_cache !== nothing
            evaluator_cache[] = evaluators
        end
    end
    eq_fun, Δbasis_fun = evaluators

    k = 1
    l = 10 * (n + nv) # max attempt

    while k <= n + nv && l > 0
        try
            x₀ = test_point(plan.complex_plane, plan.radius)
            X[k] = x₀
            b₀ = eq_fun(X[k])

            if is_proper(b₀)
                for j in 1:n
                    A[k, j] = Δbasis_fun[j](X[k]) / b₀
                end
                if all(is_proper, A[k, :])
                    k += 1
                end
            end
        catch e
            println("Error from init_basis_matrix: ", e)
        end
        l -= 1
    end

    return A[1:n, :], X[1:n], A[(n + 1):end, :]
end

sparse_coefficients(A, b, plan) = _sparse_coefficients(A, b, plan.opt)

_sparse_coefficients(A, b, ::Nothing) = solve_sparse_coefficients(stlsq, A, b)

function _sparse_coefficients(A, b, opt)
    throw(
        ArgumentError(
            lazy"Unsupported sparse regression optimizer $(typeof(opt)); use opt = nothing or load DataDrivenSparse and DataDrivenDiffEq and pass a DataDrivenSparse optimizer."
        )
    )
end

function solve_sparse_coefficients(solve, A, b)
    if eltype(A) <: Real
        return solve(A', b)
    end

    # Keep thresholding the real and imaginary coefficients separately.
    real_system = [real(A) -imag(A); imag(A) real(A)]
    n = size(A, 1)
    targets = permutedims(vcat(ones(n), zeros(n)))
    q = solve(real_system', targets)
    m = size(A, 2)
    return complex.(q[1:m], q[(m + 1):(2m)])
end

function stlsq(X, b)
    thresholds = exp.(-10:1:0)
    coefficients = b / X
    previous = similar(coefficients)
    active = vec(abs.(coefficients) .> first(thresholds))
    best = similar(coefficients)
    best_score = Inf
    n = length(b)
    tol = sqrt(eps())

    for (j, λ) in enumerate(thresholds)
        for _ in 1:1000
            previous .= coefficients
            coefficients[1:1, active] .= b / X[active, :]
            active .= vec(abs.(coefficients) .> λ)
            coefficients[1:1, .!active] .= 0

            rss = sum(abs2, coefficients * X .- b)
            score = n * log(rss / n) + count(active) * log(n)
            if j == 1 || score <= best_score
                best .= coefficients
                best_score = score
            end

            any(active) || break
            δ = norm(coefficients .- previous)
            (δ < tol || δ / norm(coefficients) < tol) && break
        end
    end

    return vec(best)
end

# Returns vector q, such that A * q = 1, and it passes
# the verification test (V)
function sparse_fit(A, V, basis; plan = default_plan())
    n, m = size(A)

    try
        b = ones((1, n))
        q₀ = sparse_coefficients(A, b, plan)

        ε = rms(V * q₀ .- 1)
        q = nice_parameter.(q₀)

        if sum(iscomplex.(q)) > 2
            return nothing, Inf
        end   # eliminating complex coefficients

        sol = sum(q[i] * expr(basis[i]) for i in 1:length(basis) if q[i] != 0; init = 0)
        return sol, abs(ε)

    catch e
        println("Error from sparse_fit: ", e)
        return nothing, Inf
    end
end

function find_singlet(A, basis; abstol = 1.0e-6)
    σ = vec(std(A; dims = 1))
    μ = vec(mean(A; dims = 1))
    l = (σ .< abstol) .* (abs.(μ) .> abstol)
    if sum(l) == 1
        k = findfirst(l)
        return nice_parameter(1 / μ[k]) * expr(basis[k]), σ[k]
    else
        return nothing, Inf
    end
end

function find_dense(A, basis; abstol = 1.0e-6)
    n = size(A, 1)
    b = ones(n)

    try
        q = A \ b
        if minimum(abs.(q)) > abstol
            ε = maximum(abs.(A * q .- b))
            if ε < abstol
                y = sum(nice_parameter.(q) .* expr.(basis))
                return y, ε
            end
        end
    catch e
        #
    end
    return nothing, Inf
end

############################# Hints Generation ###############################

function hints(eq, x, basis; plan = default_plan(), evaluator_cache = nothing)
    abstol = plan.abstol
    A, X, V = init_basis_matrix(eq, x, basis; plan, evaluator_cache)
    # find a linearly independent subset of the basis
    l = find_independent_subset(A; abstol)
    A, V, basis = A[:, l], V[:, l], basis[l]

    n, m = size(A)

    try
        b = ones((1, n))
        q = sparse_coefficients(A, b, plan)

        ε = abs(rms(V * q .- 1))

        if ε < abstol
            sel = abs.(q) .> abstol
            h = [basis[i] for i in 1:length(basis) if sel[i]]
        else
            h = []
        end

        return h, ε
    catch
        # println("Error from hints: ", e)
    end

    return 0, Inf
end

"""
    best_hints(eq, x, basis; plan = default_plan(), num_trials = 10)

Select a compact successful candidate basis from repeated numerical trials.

## Arguments

  - `eq`: Scalar symbolic integrand.
  - `x`: Independent symbolic variable.
  - `basis`: Candidate terms, typically from `generate_basis(eq, x)`.

## Keyword Arguments

  - `plan`: Numerical verification configuration used for every trial.
  - `num_trials`: Number of candidate-selection trials.

## Returns

The shortest successful vector of basis terms, or `nothing` when no trial passes
the numerical residual tolerance.
"""
function best_hints(eq, x, basis; plan = default_plan(), num_trials = 10)
    H = []
    L = Int[]
    evaluator_cache = Ref{Union{Nothing, Tuple}}(nothing)

    for _ in 1:num_trials
        try
            h, err = hints(eq, x, basis; plan, evaluator_cache)
            if err < plan.abstol
                push!(H, h)
                push!(L, length(h))
            end
        catch e
            #
        end
    end

    if isempty(L)
        return nothing
    end

    _, idx = findmin(L)
    return H[idx]
end
