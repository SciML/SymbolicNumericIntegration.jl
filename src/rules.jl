########################## Predicates #########################################

# Helper to extract numeric value from symbolic substitution result
function extract_numeric_val(T, expr)
    try
        val = value(Num(expr))
        return T(val)
    catch
        return T(expr)
    end
end

is_pos_int(x) = is_proper(x) && isinteger(x) && x > 0
is_neg_int(x) = is_proper(x) && isinteger(x) && x < 0
is_int_gt_one(x) = is_proper(x) && isinteger(x) && x > 1
is_pos(x) = is_proper(x) && x > 0
is_neg(x) = is_proper(x) && x < 0
is_neg_one(x) = is_proper(x) && (x ≈ -1)
is_pos_half(x) = is_proper(x) && (x ≈ 0.5)
is_neg_half(x) = is_proper(x) && (x ≈ -0.5)
is_abs_half(x) = is_proper(x) && (x ≈ 0.5 || x ≈ -0.5)

###############################################################################

terms(eq) = terms(ops(eq)...)
terms(::Add, eq) = [t for t in arguments(eq)]
terms(::Any, eq) = [eq]

factors(eq, x) = factors(ops(eq)..., x)
factors(::Any, eq, x) = isdependent(eq, x) ? [one(x), eq] : [one(x)]

function factors(::Pow, eq, x)
    p, k = arguments(eq)
    return [p^(i * sign(k)) for i in 0:abs(k)]
end

function factors(::Mul, eq, x)
    terms = [factors(q, x) for q in arguments(eq)]
    n = length(terms)

    l = Any[one(x)]

    for j in 1:n
        m = length(l)
        for t in terms[j]
            for k in 1:m
                push!(l, l[k] * t)
            end
        end
    end

    return unique(l)
end

extract_power(::Pow, eq) = [arguments(eq)[2]]
extract_power(::Term, eq) = [1]
extract_power(::Mul, eq) = union([extract_power(t) for t in arguments(eq)]...)
extract_power(::Any, eq) = []
extract_power(eq) = extract_power(ops(eq)...)

###############################################################################

is_var(eq) = isequal(eq, var(eq))

function poly_deg(eq)
    y = unwrap_const(value(eq))
    if is_number(y)
        return 0
    elseif is_var(y)
        return 1
    elseif iscall(y)
        op = operation(y)
        a = arguments(y)
        if op === (+)
            d = 0
            for t in a
                dt = poly_deg(t)
                isnan(dt) && return NaN
                d = max(d, dt)
            end
            return d
        elseif op === (*)
            d = 0
            for t in a
                dt = poly_deg(t)
                isnan(dt) && return NaN
                d += dt
            end
            return d
        elseif op === (^) && length(a) == 2
            k = unwrap_const(a[2])
            if is_pos_int(k)
                db = poly_deg(a[1])
                return isnan(db) ? NaN : Int(k) * db
            else
                return NaN
            end
        else
            return NaN
        end
    else
        return NaN
    end
end

is_poly(eq) = let deg = poly_deg(eq)
    is_number(deg) && !isnan(deg)
end
is_linear_poly(eq) = poly_deg(eq) == 1

function kernel(eq)
    y = unwrap_const(value(eq))
    if !iscall(y)
        return is_var(y) ? y : 1
    end
    op = operation(y)
    a = arguments(y)
    if op === (+)
        return sum(kernel, a)
    elseif op === (*)
        return prod(kernel, a)
    elseif op === (^) && length(a) == 2
        base, exp_arg = a[1], unwrap_const(a[2])
        if is_linear_poly(base) && is_pos_int(exp_arg)
            return y
        elseif iscall(base) && length(arguments(base)) == 1 && is_pos_int(exp_arg)
            bop = operation(base)
            barg = arguments(base)[1]
            if (bop === sin || bop === cos || bop === sinh || bop === cosh || bop === exp) &&
                    is_linear_poly(barg)
                return y
            end
        end
        return 1
    elseif length(a) == 1
        arg = a[1]
        if op === exp && iscall(arg) && operation(arg) === (+) && length(arguments(arg)) == 2
            u, v = arguments(arg)
            return exp(u) * exp(v)
        elseif (op === sin || op === cos || op === sinh || op === cosh || op === exp) &&
                is_linear_poly(arg)
            return y
        end
        return 1
    else
        return is_linear_poly(y) ? y : 1
    end
end

function term_coefficient(::Mul, eq, x)
    return prod(t for t in arguments(eq) if !isdependent(t, x); init = 1)
end
term_coefficient(::Add, eq, x) = minimum(abs(term_coefficient(t, x)) for t in arguments(eq))
term_coefficient(::Any, eq, x) = is_number(eq) ? eq : 1
term_coefficient(eq, x) = term_coefficient(ops(eq)..., x)

equivalent(eq, x) = eq / term_coefficient(eq, x)

########################## Transformation Rules ###############################

function _trig_angle_multiple(op, n, u)
    n1 = n - 1
    if op === sin
        return sin(n1 * u) * cos(u) + cos(n1 * u) * sin(u)
    elseif op === cos
        return cos(n1 * u) * cos(u) - sin(n1 * u) * sin(u)
    elseif op === tan
        return (tan(n1 * u) + tan(u)) / (1 - tan(n1 * u) * tan(u))
    elseif op === csc
        return sec(n1 * u) * sec(u) * csc(n1 * u) * csc(u) /
            (sec(n1 * u) * csc(u) + csc(n1 * u) * sec(u))
    elseif op === sec
        return sec(n1 * u) * sec(u) * csc(n1 * u) * csc(u) /
            (csc(n1 * u) * csc(u) - sec(n1 * u) * sec(u))
    elseif op === cot
        return (cot(n1 * u) * cot(u) - 1) / (cot(n1 * u) + cot(u))
    end
    return nothing
end

function _trig_angle_add(op, u, v)
    if op === sin
        return sin(u) * cos(v) + cos(u) * sin(v)
    elseif op === cos
        return cos(u) * cos(v) - sin(u) * sin(v)
    elseif op === tan
        return (tan(u) + tan(v)) / (1 - tan(u) * tan(v))
    elseif op === csc
        return sec(u) * sec(v) * csc(u) * csc(v) /
            (sec(u) * csc(v) + csc(u) * sec(v))
    elseif op === sec
        return sec(u) * sec(v) * csc(u) * csc(v) /
            (csc(u) * csc(v) - sec(u) * sec(v))
    elseif op === cot
        return (cot(u) * cot(v) - 1) / (cot(u) + cot(v))
    end
    return nothing
end

function _trig_angle_sub(op, u, v)
    if op === sin
        return sin(u) * cos(v) - cos(u) * sin(v)
    elseif op === cos
        return cos(u) * cos(v) + sin(u) * sin(v)
    elseif op === tan
        return (tan(u) - tan(v)) / (1 + tan(u) * tan(v))
    elseif op === csc
        return sec(u) * sec(v) * csc(u) * csc(v) /
            (sec(u) * csc(v) - csc(u) * sec(v))
    elseif op === sec
        return sec(u) * sec(v) * csc(u) * csc(v) /
            (csc(u) * csc(v) + sec(u) * sec(v))
    elseif op === cot
        return (cot(u) * cot(v) + 1) / (cot(u) - cot(v))
    end
    return nothing
end

function _trig_reciprocal(op)
    op === sin && return csc
    op === cos && return sec
    op === tan && return cot
    op === csc && return sin
    op === sec && return cos
    op === cot && return tan
    return nothing
end

function _simplify_trigs_node(y)
    if !iscall(y)
        return y
    end
    op = operation(y)
    a = arguments(y)
    # Match the top-level rule before recursing (Prewalk semantics)
    if length(a) == 1
        arg = a[1]
        if op === tan
            return sin(arg) / cos(arg)
        elseif op === sec
            return one(arg) / cos(arg)
        elseif op === csc
            return one(arg) / sin(arg)
        elseif op === cot
            return cos(arg) / sin(arg)
        elseif op === tanh
            return sinh(arg) / cosh(arg)
        elseif op === sech
            return one(arg) / cosh(arg)
        elseif op === csch
            return one(arg) / sinh(arg)
        elseif op === coth
            return cosh(arg) / sinh(arg)
        elseif iscall(arg)
            aop = operation(arg)
            aa = arguments(arg)
            if aop === (*) && length(aa) == 2
                n = unwrap_const(aa[1])
                if is_int_gt_one(n)
                    rew = _trig_angle_multiple(op, n, aa[2])
                    rew !== nothing && return rew
                end
            elseif aop === (+) && length(aa) == 2
                rew = _trig_angle_add(op, aa[1], aa[2])
                rew !== nothing && return rew
            elseif aop === (-) && length(aa) == 2
                rew = _trig_angle_sub(op, aa[1], aa[2])
                rew !== nothing && return rew
            end
        end
    elseif op === (/) && length(a) == 2 && iscall(a[2])
        num = unwrap_const(a[1])
        if is_number(num) && num == 1
            den = a[2]
            dop = operation(den)
            da = arguments(den)
            if length(da) == 1
                rop = _trig_reciprocal(dop)
                rop !== nothing && return rop(da[1])
            elseif dop === (^) && length(da) == 2 && iscall(da[1]) && length(arguments(da[1])) == 1
                rop = _trig_reciprocal(operation(da[1]))
                rop !== nothing && return rop(arguments(da[1])[1])^da[2]
            end
        end
    elseif op === (*)
        exp_sum = nothing
        exp_count = 0
        other_prod = nothing
        for f in a
            if iscall(f) && operation(f) === exp && length(arguments(f)) == 1
                exp_arg = arguments(f)[1]
                exp_sum = exp_sum === nothing ? exp_arg : exp_sum + exp_arg
                exp_count += 1
            else
                other_prod = other_prod === nothing ? f : other_prod * f
            end
        end
        if exp_count >= 2
            merged = exp(exp_sum)
            return other_prod === nothing ? merged : merged * other_prod
        end
    end

    new_args = Any[_simplify_trigs_node(t) for t in a]
    if all(i -> new_args[i] === a[i], eachindex(a))
        return y
    end
    return op(new_args...)
end

function simplify_trigs(eq)
    cur = value(eq)
    prev = nothing
    for _ in 1:20
        next = _simplify_trigs_node(cur)
        (isequal(next, cur) || (prev !== nothing && isequal(next, prev))) && break
        prev = cur
        cur = next
    end
    return expand(cur)
end

##############################################################################

function factor_poly(p)
    x = var(p)
    r, s = find_roots(p, x)
    s = s[1:2:end]
    r = nice_parameter.(r)
    s = nice_parameter.(s)
    return [
        [(x - u) for u in r];
        [(x^2 - 2 * real(u) * x + abs2(u)) for u in s]
    ]
end

function decompose_rational(eq)
    if poly_deg(eq) == 1
        return inverse(eq)
    end
    x = var(eq)

    d = poly_deg(eq)

    for j in 1:10  # will try 10 times to find the roots
        r, s = find_roots(eq, x)
        if length(r) + length(s) >= d
            break
        end
    end

    s = s[1:2:end]
    r = nice_parameter.(r)
    s = nice_parameter.(s)

    F = Any[(x^2 - 2 * real(u) * x + abs2(u))^-1 for u in s] ∪
        [x * (x^2 - 2 * real(u) * x + abs2(u))^-1 for u in s]
    for i in eachindex(r)
        μ = sum(r[1:i] .== r[i])
        push!(F, (x - r[i])^-μ)
    end
    F = unique(F)

    n = length(F)
    A = zeros(Complex, (n, n))
    b = zeros(Complex, n)

    for i in 1:n
        x₀ = test_point(false, 1.0)
        d = Dict(x => x₀)
        b[i] = 1 / extract_numeric_val(Complex, substitute(eq, d))
        for j in 1:n
            A[i, j] = extract_numeric_val(Complex, substitute(F[j], d))
        end
    end

    q₀ = A \ b
    q = nice_parameter.(q₀)
    p = sum(F[i] * q[i] for i in 1:n if q[i] != 0; init = zero(x))
    return p
end

function factor_rational(eq)
    y = unwrap_const(value(eq))
    if !iscall(y)
        return y
    end
    op = operation(y)
    a = arguments(y)
    if op === (+)
        return sum(factor_rational, a)
    elseif op === (*)
        return prod(factor_rational, a)
    elseif op === (^) && length(a) == 2 && is_poly(a[1])
        k = unwrap_const(a[2])
        if is_neg_int(k)
            return expand(decompose_rational(a[1])^(-k))
        end
        return y
    elseif op === (/) && length(a) == 2
        num, den = a[1], a[2]
        if iscall(den) && operation(den) === (^) && length(arguments(den)) == 2
            base = arguments(den)[1]
            k = unwrap_const(arguments(den)[2])
            if is_poly(base) && is_pos_int(k)
                return expand(num * decompose_rational(base)^k)
            end
        end
        if is_poly(den)
            return expand(num * decompose_rational(den))
        end
        return y
    elseif op === sqrt && length(a) == 1 && is_poly(a[1])
        return prod(sqrt(f) for f in factor_poly(a[1]))
    elseif op === log && length(a) == 1 && is_poly(a[1])
        return sum(log(f) for f in factor_poly(a[1]))
    else
        return y
    end
end

###############################################################################

function inverse(eq)
    y = unwrap_const(value(eq))
    if iscall(y)
        op = operation(y)
        a = arguments(y)
        if op === (/) && length(a) == 2
            return isequal(unwrap_const(a[1]), 1) ? a[2] : inverse(a[1]) * a[2]
        elseif op === (^) && length(a) == 2
            return isequal(unwrap_const(a[2]), -1) ? a[1] : inverse(a[1])^a[2]
        end
    end
    return 1 / y
end

###############################################################################

@syms ω

is_sym(x) = first(ops(x)) isa Sym

h_rules = [
    @rule +(~~xs) => ω + sum(~~xs)
    @rule *(~~xs) => ω + sum(~~xs)
    @rule ~x / ~y => ω + ~x + ~y
    @rule ^(~x, ~y) => ω + ~x + ~y
    @rule (~f)(~x) => ω + ~x
    @rule ~x::is_sym => ω
]

# complexity returns a measure of the complexity of an equation
# it is roughly similar ro kolmogorov complexity
function complexity(eq)
    eq = value(eq)
    if iscall(eq)
        return 1 + sum(complexity(t) for t in args(eq))
    elseif is_number(eq)
        return abs(eq)
    else
        return 1
    end
end
