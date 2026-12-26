# solve_sparse returns a sparse set of coefficients q such that
# eq = sum( q[i] * diff(basis[i],x) for i in 1:length(basis) )
function solve_sparse(eq, x, basis; plan = default_plan(), AX = nothing)
    abstol = plan.abstol

    if AX == nothing
        A, X, V = init_basis_matrix(eq, x, basis; plan)
    else
        A, X, V = AX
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

    # moving toward the poles
    modify_basis_matrix!(A, X, eq, x, basis)
    y₄, ε₄ = sparse_fit(A, V, basis; plan)

    if ε₄ < abstol || ε₄ < ε₁
        return y₄, ε₄
    else
        return y₁, ε₁
    end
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
function init_basis_matrix(eq, x, basis; plan = default_plan(), nv = 1)
    n = length(basis)
    eq = value(eq)
    basis = value.(basis)

    A = zeros(Complex{Float64}, (n + nv, n))
    X = zeros(Complex{Float64}, n + nv)

    S = subs_symbols(eq, x)
    if !isempty(S)
        eq = substitute(eq, S)
        basis = [substitute(y, S) for y in basis]
    end

    eq_fun = fun!(eq, x)
    Δbasis_fun = deriv_fun!.(basis, x)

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

function modify_basis_matrix!(A, X, eq, x, basis)
    n, m = size(A)
    eq_fun = fun!(eq, x)
    Δeq_fun = deriv_fun!(eq, x)
    Δbasis_fun = deriv_fun!.(basis, x)

    for k in 1:n
        # One Newton iteration toward the poles
        # note the + sign instead of the usual - in Newton-Raphson's method. This is
        # because we are moving toward the poles and not zeros.

        X[k] += eq_fun(X[k]) / Δeq_fun(X[k])
        b₀ = eq_fun(X[k])
        for j in 1:m
            A[k, j] = Δbasis_fun[j](X[k]) / b₀
        end
    end
    return
end

function _stlsq_solve(
        M::AbstractMatrix{T},
        y::AbstractVector{T},
        thresholds::AbstractVector{<:Real};
        abstol = sqrt(eps(float(T))),
        reltol = sqrt(eps(float(T))),
        maxiters::Int = 1000
    ) where {T <: Real}
    TF = float(T)
    M_f = M isa AbstractMatrix{TF} ? M : Matrix{TF}(M)
    y_f = y isa AbstractVector{TF} ? y : Vector{TF}(y)
    n_obs, n_feat = size(M_f)
    sorted_thresholds = issorted(thresholds) ? thresholds : sort(thresholds)
    λ_min = TF(first(sorted_thresholds))
    abstol_f = TF(abstol)
    reltol_f = TF(reltol)

    q = Vector{TF}(M_f \ y_f)
    q_prev = zeros(TF, n_feat)
    active = BitVector(abs(qi) > λ_min for qi in q)
    best_q = zeros(TF, n_feat)
    best_bic = TF(Inf)
    res = Vector{TF}(undef, n_obs)
    log_nobs = log(TF(n_obs))

    for (j, λ_raw) in enumerate(sorted_thresholds)
        λ = TF(λ_raw)
        for _ in 1:maxiters
            copyto!(q_prev, q)
            if any(active)
                @views q[active] .= M_f[:, active] \ y_f
            end

            dof = 0
            @inbounds for i in eachindex(q)
                if abs(q[i]) > λ
                    active[i] = true
                    dof += 1
                else
                    active[i] = false
                    q[i] = zero(TF)
                end
            end

            mul!(res, M_f, q)
            rss_val = zero(TF)
            @inbounds for i in eachindex(res)
                d = res[i] - y_f[i]
                rss_val += d * d
            end
            cur_bic = TF(n_obs) * log(rss_val / TF(n_obs)) + TF(dof) * log_nobs
            if cur_bic <= best_bic || j == 1
                copyto!(best_q, q)
                best_bic = cur_bic
            end

            dof == 0 && break
            Δsq = zero(TF)
            nrmsq = zero(TF)
            @inbounds for i in eachindex(q)
                diff = q[i] - q_prev[i]
                Δsq += diff * diff
                nrmsq += q[i] * q[i]
            end
            Δ = sqrt(Δsq)
            (Δ < abstol_f || Δ / sqrt(nrmsq) < reltol_f) && break
        end
    end

    return best_q
end

function _solve_sparse_linear(opt::DefaultSTLSQ, M::AbstractMatrix, y::AbstractVector)
    return _stlsq_solve(M, y, opt.thresholds)
end

function _solve_sparse_linear(opt, M::AbstractMatrix, y::AbstractVector)
    throw(
        ArgumentError(
            lazy"Unsupported sparse optimizer of type $(typeof(opt)). Load `DataDrivenSparse` to use DataDrivenSparse optimizers, or omit `opt` to use the built-in STLSQ solver."
        )
    )
end

function sparse_coefficients(A, b, plan)
    if eltype(A) <: Real
        return _solve_sparse_linear(plan.opt, A, vec(b))
    end

    # DataDrivenSparse's public STLSQ solver operates on real-valued threshold
    # comparisons. Realifying the regression preserves the complex linear system
    # without extending its private active-set implementation.
    RT = real(eltype(A))
    real_system = [real(A) -imag(A); imag(A) real(A)]
    n = size(A, 1)
    targets = vcat(ones(RT, n), zeros(RT, n))
    q = _solve_sparse_linear(plan.opt, real_system, targets)
    m = size(A, 2)
    return complex.(q[1:m], q[(m + 1):(2m)])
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

function hints(eq, x, basis; plan = default_plan())
    abstol = plan.abstol
    A, X, V = init_basis_matrix(eq, x, basis; plan)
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
            h = Any[]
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
    H = Vector{Any}()
    L = Int[]

    # Pre-cache compiled integrand and basis derivatives once when there are no
    # symbolic constants to substitute, avoiding redundant `build_function` calls
    # across trials.
    was_cached = !isempty(basis) && all(b -> b isa ExprCache, basis)
    if isempty(sym_consts(eq, x))
        eq_work = cache(eq)
        basis_work = was_cached ? basis : cache.(basis)
    else
        eq_work = eq
        basis_work = basis
    end

    for _ in 1:num_trials
        try
            h, err = hints(eq_work, x, basis_work; plan)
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
    best = H[idx]
    return was_cached ? best : expr.(best)
end
