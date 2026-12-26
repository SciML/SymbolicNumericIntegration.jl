transformer(eq) = transformer(ops(eq)...)

function transformer(::Mul, eq)
    return vcat([transformer(t) for t in arguments(eq)]...)
end

function transformer(::Div, eq)
    a = transformer(arguments(eq)[1])
    b = transformer(arguments(eq)[2])
    b = [(1 / q, k) for (q, k) in b]
    return [a; b]
end

function transformer(::Pow, eq)
    y, k = arguments(eq)
    if is_number(k)
        r = nice_parameter(k)
        if r isa Integer || r isa Rational
            if denominator(r) == 1
                return [(y, k)]
            else
                return [(y^(1 / denominator(r)), numerator(r))]
            end
        end
    end
    return [(eq, 1)]
end

function transformer(::Any, eq)
    return [(eq, 1)]
end

function transform(eq, x)
    p = transformer(eq)
    p = p[isdependent.(first.(p), x)]
    return p
end

const u = let
    @variables _u[1:20]
    scalarize(_u)
end

function rename_factors(p, ab = ())
    n = length(p)
    q = 1
    ks = Int[]
    sub = Dict()

    for (a, b) in ab
        sub[a] = b
    end

    for (i, (y, k)) in enumerate(p)
        μ = u[i]
        q *= μ^k
        sub[μ] = y
        push!(ks, k)
    end

    return q, sub, ks
end

##############################################################################

@register_symbolic Ei(z)
@register_symbolic Si(z)
@register_symbolic Ci(z)
@register_symbolic Li(z)
@register_symbolic Erfi(z)

derivative(::typeof(Ei), args::NTuple{1, Any}, ::Val{1}) = exp(args[1]) / args[1]
derivative(::typeof(Si), args::NTuple{1, Any}, ::Val{1}) = sin(args[1]) / args[1]
derivative(::typeof(Ci), args::NTuple{1, Any}, ::Val{1}) = cos(args[1]) / args[1]
derivative(::typeof(Li), args::NTuple{1, Any}, ::Val{1}) = 1 / log(args[1])
function derivative(::typeof(Erfi), args::NTuple{1, Any}, ::Val{1})
    return 2 / sqrt(2) * exp(args[1]^2)
end

@syms 𝑥 si(𝑥) ci(𝑥) ei(𝑥) li(𝑥) erfi_(𝑥)

##############################################################################

guard_zero(x) = isequal(x, 0) ? one(x) : x

# The core of ansatz generation.
# The name is not accurate and should be changed (not really homotopy,
# just inspired from!)
function generate_homotopy(eq, x)
    eq = value(eq)
    x = value(x)

    if is_add(eq)
        return unique(union([generate_homotopy(t, x) for t in args(eq)]...))
    end

    p = transform(eq, x)
    q, sub, ks = rename_factors(p, (si => Si, ci => Ci, ei => Ei, li => Li, erfi_ => Erfi))
    S = 0

    for i in 1:length(ks)
        μ = u[i]
        y, dy = apply_partial_int_rules(sub[μ], x)

        y = substitute(y, sub)
        ∂y = guard_zero(diff(dy, x))

        for j in 1:ks[i]
            h = substitute((q / μ^j) / ∂y, sub)
            S += expand((ω + y) * (ω + h))
        end
    end

    S = substitute(S, Dict(ω => 1))
    return unique([x; [equivalent(t, x) for t in terms(S)]])
end

########################## Main Integration Rules ##################################

function _is_one_lit(x)
    v = unwrap_const(x)
    return is_number(v) && v == 1
end

function apply_partial_int_rules(eq, x)
    y = value(eq)

    if !iscall(y)
        return _is_one_lit(y) ? (𝑥, 1) : (y + y^2, y)
    end

    op = operation(y)
    a = arguments(y)

    if length(a) == 1
        u = a[1]
        # trigonometric functions
        if op === sin
            return (cos(u) + si(u), u)
        elseif op === cos
            return (sin(u) + ci(u), u)
        elseif op === tan
            return (log(cos(u)), u)
        elseif op === csc
            return (log(csc(u) + cot(u)) + log(sin(u)), u)
        elseif op === sec
            return (log(sec(u) + tan(u)) + log(cos(u)), u)
        elseif op === cot
            return (log(sin(u)), u)
            # hyperbolic functions
        elseif op === sinh
            return (cosh(u), u)
        elseif op === cosh
            return (sinh(u), u)
        elseif op === tanh
            return (log(cosh(u)), u)
        elseif op === csch
            return (log(tanh(u / 2)), u)
        elseif op === sech
            return (atan(sinh(u)), u)
        elseif op === coth
            return (log(sinh(u)), u)
            # inverse trigonometric functions
        elseif op === asin
            return (u * asin(u) + sqrt(1 - u * u), u)
        elseif op === acos
            return (u * acos(u) + sqrt(1 - u * u), u)
        elseif op === atan
            return (u * atan(u) + log(u * u + 1), u)
        elseif op === acsc
            return (u * acsc(u) + atanh(1 - u^(-2)), u)
        elseif op === asec
            return (u * asec(u) + acosh(u), u)
        elseif op === acot
            return (u * acot(u) + log(u * u + 1), u)
            # inverse hyperbolic functions
        elseif op === asinh
            return (u * asinh(u) + sqrt(u * u + 1), u)
        elseif op === acosh
            return (u * acosh(u) + sqrt(u * u - 1), u)
        elseif op === atanh
            return (u * atanh(u) + log(u + 1), u)
        elseif op === acsch
            return (acsch(u), u)
        elseif op === asech
            return (asech(u), u)
        elseif op === acoth
            return (u * acot(u) + log(u + 1), u)
            # logarithmic, exponential, and square-root functions
        elseif op === log
            return (u + u * log(u) + sum(pow_minus_rule(u, x, -1); init = one(u)), u)
        elseif op === exp
            return (exp(u) + ei(u) + erfi_(x), u)
        elseif op === sqrt
            return (sum(sqrt_rule(u, x, 0.5); init = one(u)), u)
        end
    elseif length(a) == 2
        if op === (/) && _is_one_lit(a[1])
            d = a[2]
            if iscall(d)
                dop = operation(d)
                da = arguments(d)
                if length(da) == 1
                    u = da[1]
                    # 1/trigonometric functions
                    if dop === sin
                        return (log(csc(u) + cot(u)) + log(sin(u)), u)
                    elseif dop === cos
                        return (log(sec(u) + tan(u)) + log(cos(u)), u)
                    elseif dop === tan
                        return (log(sin(u)) + log(tan(u)), u)
                    elseif dop === csc
                        return (cos(u) + log(csc(u)), u)
                    elseif dop === sec
                        return (sin(u) + log(sec(u)), u)
                    elseif dop === cot
                        return (log(cos(u)) + log(cot(u)), u)
                        # 1/hyperbolic functions
                    elseif dop === sinh
                        return (log(tanh(u / 2)) + log(sinh(u)), u)
                    elseif dop === cosh
                        return (atan(sinh(u)) + log(cosh(u)), u)
                    elseif dop === tanh
                        return (log(sinh(u)) + log(tanh(u)), u)
                    elseif dop === csch
                        return (cosh(u) + log(csch(u)), u)
                    elseif dop === sech
                        return (sinh(u) + log(sech(u)), u)
                    elseif dop === coth
                        return (log(cosh(u)) + log(coth(u)), u)
                        # 1/log and 1/sqrt
                    elseif dop === log
                        return (log(log(u)) + li(u), u)
                    elseif dop === sqrt
                        return (sum(sqrt_rule(u, x, -0.5); init = one(u)), u)
                    end
                elseif dop === (^) && length(da) == 2 && is_univar_poly(da[1])
                    u, k = da[1], unwrap_const(da[2])
                    if is_pos_int(k)
                        return (sum(pow_minus_rule(u, x, -k); init = one(u)), u)
                    end
                end
            end
            if is_univar_poly(d)
                return (sum(pow_minus_rule(d, x, -1); init = one(d)), d)
            end
            return (log(d), d)
        elseif op === (^)
            base, k = a[1], unwrap_const(a[2])
            if iscall(base) && operation(base) === exp && length(arguments(base)) == 1 &&
                    is_neg(k)
                u = arguments(base)[1]
                return (exp(-u)^(-k), u)
            elseif is_abs_half(k)
                return (sum(sqrt_rule(base, x, k); init = one(base)), base)
            elseif is_neg_one(k)
                return (log(base) + base * log(base), base)
            elseif is_neg_int(k)
                return (sum(base^i for i in (k + 1):-1), base)
            elseif is_pos_int(k)
                return (sum(base^(i + 1) for i in 1:(k + 1)), base)
            end
        end
    end

    return (y + y^2, y)
end

################################################################

function pow_minus_rule(p, x, k; abstol = 1.0e-8)
    if !is_univar_poly(p)
        return [p^k, p^(k + 1), log(p), p * log(p)]
    end

    # x = var(p)
    d = poly_deg(p)

    for j in 1:10  # will try 10 times to find the roots
        r, s = find_roots(p, x)
        if length(r) + length(s) >= d
            break
        end
    end
    s = s[1:2:end]
    r = nice_parameter.(r)
    s = nice_parameter.(s)

    # applying ∫ 1 / ((x-z₁)(x-z₂)) dx = ... + c₁ * log(x-z₁) + c₂ * log(x-z₂)
    q = Any[log(x - u) for u in r]
    for i in eachindex(s)
        β = s[i]
        if abs(imag(β)) > abstol
            push!(q, atan((x - real(β)) / imag(β)))
            push!(q, (1 + x) * log(x^2 - 2 * real(β) * x + abs2(β)))
        else
            push!(q, log(x - real(β)))
        end
    end
    q = unique(q)

    if k ≈ -1
        return [[p^k]; q]
    else
        return [[p^k, p^(k + 1)]; q]
    end
end

function sqrt_rule(p, x, k)
    h = Any[p^k, p^(k + 1)]

    Δ = diff(p, x)
    push!(h, log(Δ / 2 + sqrt(p)))

    if !is_univar_poly(p)
        return h
    end

    # x = var(p)

    if poly_deg(p) == 2
        r, s = find_roots(p, x)
        l = leading(p, x)
        if length(r) == 2
            if sum(r) ≈ 0
                r₁ = abs(r[1])
                if l > 0
                    push!(h, acosh(x / r₁))
                else
                    push!(h, asin(x / r₁))
                end
            end
        elseif real(s[1]) ≈ 0
            push!(h, asinh(x / imag.(s[1])))
        end
    end

    return h
end
