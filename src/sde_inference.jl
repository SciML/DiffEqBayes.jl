# Euler-Maruyama transition pseudo-likelihood for discretely observed SDEs.
#
# Between two consecutive observations the SDE `du = f(u, p, t) dt + G(u, p, t) dW` is
# approximated by one Euler-Maruyama step started at the earlier observation, so that
#
#     data[:, i + 1] | data[:, i] ~ N(data[:, i] + f Δt, G Gᵀ Δt + Diagonal(sigma .^ 2))
#
# with `f` and `G` evaluated at `(data[:, i], p, t[i])` and `Δt = t[i + 1] - t[i]`. The
# density is evaluated in closed form, so no trajectory is simulated and the result is a
# deterministic, differentiable function of the parameters.

_em_component(x::Number, _) = x
_em_component(x::AbstractArray, j) = x[j]

# Difference of two observations or two observation times. Integer and rational endpoints
# are widened first (integers to a signed type), so unsigned or fixed-width values cannot
# wrap around or overflow and large timestamps keep their exact spacing.
_em_widen(x::Integer) = signed(widen(x))
_em_widen(x::Rational) = widen(x)
_em_difference(a, b) = a - b
function _em_difference(a::Union{Integer, Rational}, b::Union{Integer, Rational})
    return _em_widen(a) - _em_widen(b)
end

_em_spacing(t, i) = float(_em_difference(t[i + 1], t[i]))

# The state handed to the drift and diffusion is rebuilt from an observation column with
# the array type of `prob.u0`, so callbacks written for that type keep working. Slicing is
# only a shortcut when it is known to produce that type.
_em_state(::Number, data, i) = data[1, i]
_em_state(::Vector, data::Matrix, i) = data[:, i]
function _em_state(u0::AbstractVector, data, i)
    return copyto!(similar(u0, eltype(data)), view(data, :, i))
end

function _em_check_length(x, n, name)
    if !(x isa Number || length(x) == n)
        throw(DimensionMismatch("The $name has $(length(x)) entries for $n states."))
    end
    return nothing
end

# An out-of-place diffusion must return the shape announced by `noise_rate_prototype`.
function _em_check_noise_shape(diffusion, prototype)
    if prototype === nothing
        if diffusion isa AbstractMatrix
            message = "The diffusion returned a matrix, but the problem has no " *
                "`noise_rate_prototype`."
            throw(DimensionMismatch(message))
        end
    elseif !(diffusion isa AbstractMatrix) || size(diffusion) != size(prototype)
        message = "The diffusion must return a matrix of size $(size(prototype)) to " *
            "match `noise_rate_prototype`."
        throw(DimensionMismatch(message))
    end
    return nothing
end

# Diagonal noise: `diffusion` holds one coefficient per state (or one shared number). The
# standard deviation is formed with `hypot` so that neither the diffusion nor `sigma` is
# squared before scaling, which could overflow.
function _em_transition_logpdf(y, u, drift, diffusion, dt, sigma)
    n = length(y)
    _em_check_length(drift, n, "drift")
    _em_check_length(diffusion, n, "diffusion")
    scale = sqrt(dt)
    logp = zero(scale)
    for j in 1:n
        deviation = hypot(
            float(_em_component(diffusion, j)) * scale, float(_em_component(sigma, j))
        )
        deviation > 0 || return -Inf
        change = _em_difference(y[j], _em_component(u, j))
        residual = change - _em_component(drift, j) * dt
        logp -= log(2π) / 2 + log(deviation) + abs2(residual / deviation) / 2
    end
    return logp
end

# Non-diagonal noise: `diffusion` is the `length(u) × m` matrix multiplying `m` Wiener
# processes, so the transition covariance has off-diagonal entries. The covariance is never
# formed: `factor` stacks `sqrt(Δt) Gᵀ` on `Diagonal(sigma)`, so `factorᵀ factor` is the
# covariance, and its QR factorization gives the density and a reliable rank test. Forming
# `G Gᵀ` first would let rounding hide a rank-deficient diffusion. Each column of `factor`
# is scaled to unit norm first (its norm is the standard deviation of that state), so the
# rank test does not depend on the units of the states. The factorization always runs in
# at least double precision: a covariance that `sigma` barely regularizes is too
# ill-conditioned for single precision.
function _em_transition_logpdf(y, u, drift, diffusion::AbstractMatrix, dt, sigma)
    n = length(y)
    m = size(diffusion, 2)
    _em_check_length(drift, n, "drift")
    if size(diffusion, 1) != n
        rows = size(diffusion, 1)
        throw(DimensionMismatch("The diffusion matrix has $rows rows for $n states."))
    end
    spacing = convert(promote_type(typeof(float(dt)), Float64), dt)
    scale = sqrt(spacing)
    T = promote_type(eltype(diffusion), typeof(scale), float(eltype(sigma)))
    factor = zeros(T, m + n, n)
    deviations = Vector{T}(undef, n)
    half_logdet = zero(T)
    for j in 1:n
        for k in 1:m
            factor[k, j] = convert(T, diffusion[j, k]) * scale
        end
        factor[m + j, j] = abs(_em_component(sigma, j))
        column = view(factor, :, j)
        deviation = norm(column)
        (isfinite(deviation) && deviation > 0) || return -Inf
        column ./= deviation
        deviations[j] = deviation
        half_logdet += log(deviation)
    end
    triangular = qr(factor).R
    # A positive `sigma` on every state makes the covariance positive definite by
    # construction, so only an exactly vanishing pivot is rejected. Otherwise the rank
    # has to be established numerically.
    threshold = all(s -> s > 0, sigma) ? zero(eps(T)) : (m + n) * eps(T)
    for j in 1:n
        pivot = abs(triangular[j, j])
        # A vanishing pivot means the covariance is singular: there is no density.
        pivot > threshold || return -Inf
        half_logdet += log(pivot)
    end
    residual = map(1:n) do j
        change = _em_difference(y[j], _em_component(u, j))
        return (change - _em_component(drift, j) * spacing) / deviations[j]
    end
    whitened = transpose(UpperTriangular(triangular)) \ residual
    return -(n * log(2π) + 2 * half_logdet + sum(abs2, whitened)) / 2
end

# Sum of the transition log-densities over all consecutive observation pairs. `T` is the
# element type of the sampled parameters; it sizes the in-place buffers so that automatic
# differentiation can write dual numbers into them.
function _em_loglikelihood(
        prob::SciMLBase.SDEProblem, p, t, data, sigma, ::Type{T}
    ) where {T}
    S = promote_type(T, float(eltype(data)))
    logp = zero(S)
    u0 = prob.u0
    prototype = prob.noise_rate_prototype
    if SciMLBase.isinplace(prob)
        drift = similar(u0, S)
        diffusion = if prototype === nothing
            similar(u0, S)
        else
            fill!(similar(prototype, S), zero(S))
        end
        for i in 1:(length(t) - 1)
            u = _em_state(u0, data, i)
            prob.f(drift, u, p, t[i])
            prob.g(diffusion, u, p, t[i])
            logp += _em_transition_logpdf(
                view(data, :, i + 1), u, drift, diffusion, _em_spacing(t, i), sigma
            )
        end
    else
        for i in 1:(length(t) - 1)
            u = _em_state(u0, data, i)
            drift = prob.f(u, p, t[i])
            diffusion = prob.g(u, p, t[i])
            _em_check_noise_shape(diffusion, prototype)
            logp += _em_transition_logpdf(
                view(data, :, i + 1), u, drift, diffusion, _em_spacing(t, i), sigma
            )
        end
    end
    return logp
end

function _em_loglikelihood(prob::SciMLBase.SDEProblem, p, t, data, sigma)
    return _em_loglikelihood(prob, p, t, data, sigma, eltype(p))
end

function _check_sde_inference_inputs(prob::SciMLBase.SDEProblem, t, data, sigma)
    u0 = prob.u0
    if !(u0 isa Union{Number, AbstractVector})
        throw(ArgumentError("`sde_inference` requires a scalar or vector state `u0`."))
    end
    n = length(u0)
    prototype = prob.noise_rate_prototype
    if !(prob.f isa SciMLBase.SDEFunction)
        # Split functions evaluate the drift through a cache owned by the problem, which
        # cannot hold dual numbers and is shared between concurrent evaluations.
        throw(ArgumentError("`sde_inference` does not support split or dynamical SDEs."))
    elseif prob.f.mass_matrix != LinearAlgebra.I
        throw(ArgumentError("`sde_inference` does not support mass matrices."))
    elseif prob.noise !== nothing
        throw(ArgumentError("`sde_inference` does not support custom `noise` processes."))
    elseif length(t) < 2
        throw(ArgumentError("`sde_inference` needs at least two observation times."))
    elseif !all(i -> 0 < _em_spacing(t, i) < Inf, 1:(length(t) - 1))
        message = "The observation times `t` must be finite and strictly increasing, " *
            "with finite spacing."
        throw(ArgumentError(message))
    elseif size(data) != (n, length(t))
        expected = (n, length(t))
        throw(DimensionMismatch("`data` must have size $expected, got $(size(data))."))
    elseif !(sigma isa Number || length(sigma) == n)
        throw(DimensionMismatch("`sigma` must be a number or have $n entries."))
    elseif !all(s -> isfinite(s) && s >= 0, sigma)
        throw(ArgumentError("`sigma` must be finite and non-negative."))
    elseif prototype !== nothing && size(prototype, 2) < n && all(iszero, sigma)
        # Fewer Wiener processes than states: `G Gᵀ Δt` is singular for every parameter.
        message = "The problem has fewer noise terms than states, so the " *
            "Euler-Maruyama transition covariance is singular. Pass `sigma > 0`."
        throw(ArgumentError(message))
    end
    return nothing
end

"""
    sde_inference(prob::SDEProblem, t, data, priors; kwargs...)

Run Bayesian parameter inference for a discretely observed stochastic differential
equation with Turing.jl, using the Euler-Maruyama pseudo-likelihood.

For `du = f(u, p, t) dt + G(u, p, t) dW`, each transition between consecutive
observations is approximated by one Euler-Maruyama step started at the earlier
observation:

```math
x_{i+1} \\mid x_i \\sim \\mathcal{N}\\left(x_i + f(x_i, p, t_i) \\Delta t_i,\\;
G(x_i, p, t_i) G(x_i, p, t_i)^\\top \\Delta t_i + \\operatorname{diag}(\\sigma^2)\\right),
```

where `xᵢ = data[:, i]` and `Δtᵢ = t[i + 1] - t[i]`. The density is evaluated in closed
form from `prob.f` and `prob.g`. The SDE is never solved, so no solver, `dt`, or
`StochasticDiffEq` is needed, and the log-density is a deterministic function of the
parameters that gradient-based samplers such as NUTS can target.

The approximation error grows with the spacing of the observations. It is accurate when
`Δtᵢ` is small relative to the time scales of the drift and diffusion, and it biases the
posterior when the data are sparse in time.

# Arguments

- `prob`: an `SDEProblem`. Only its drift, diffusion, and `noise_rate_prototype` are
  used; `u0` only sets the shape and array type of the state (a number or a vector),
  and `tspan` is ignored. The drift and diffusion receive each observation as a state
  built with `similar(prob.u0, ...)`, so labeled array types keep their structure and
  immutable static vectors arrive as their mutable counterpart. In-place and
  out-of-place problems, diagonal noise, and non-diagonal noise (through
  `noise_rate_prototype`) are supported. Custom `noise` processes, mass matrices, and
  split or dynamical SDE functions are rejected.
- `t`: finite, strictly increasing observation times.
- `data`: observations, with `data[:, i]` the full state observed at `t[i]`. A vector is
  accepted for a one-dimensional state. The first observation is conditioned on.
- `priors`: an iterable of priors, one per parameter. The sampled values are passed to
  the drift and diffusion as the parameter vector `p`; a structured `prob.p` is rebuilt
  from them through `SciMLStructures.Tunable`.

# Keywords

- `sigma`: standard deviation of an independent Gaussian term added to every transition,
  as a number or one value per state. The default `0` gives the plain Euler-Maruyama
  transition density. A positive value regularizes rank-deficient diffusions (fewer
  noise terms than states, or noise-free components) and crudely accounts for
  measurement error. It is not a state-space model: the previous observation is still
  treated as the exact state.
- `syms`: Turing variable names for the sampled parameters. The default creates one
  name per entry in `priors`.
- `progress`: whether Turing displays sampling progress.
- `sample_args`: named arguments controlling Turing's sampler, with defaults of
  `NUTS(0.65)`, `MCMCSerial()`, `1000` samples, and one chain.
- `sample_kwargs`: additional keyword arguments forwarded to `Turing.sample`.

# Returns

Returns the chain produced by `Turing.sample`, indexed using the `VarName` values in
`syms`, as for [`turing_inference`](@ref).

# Examples

```julia
drift(u, p, t) = p[1] .* (p[2] .- u)
diffusion(u, p, t) = [p[3]]
prob = SDEProblem(drift, diffusion, [0.0], (0.0, 1.0), [1.0, 0.0, 0.5])
priors = [Uniform(0, 5), Normal(0, 1), Uniform(0, 2)]
chain = sde_inference(prob, t, data, priors; syms = [:rate, :level, :noise])
mean(chain[@varname(rate)])
```
"""
function sde_inference(
        prob::SciMLBase.SDEProblem,
        t,
        data,
        priors;
        sigma = 0.0,
        syms = [Turing.@varname(theta[i]) for i in 1:length(priors)],
        progress = false,
        sample_args = NamedTuple(), # accept Turing.jl sample args
        sample_kwargs = Dict() # accept Turing.jl sample kwargs
    )
    observations = data isa AbstractVector ? reshape(data, 1, :) : data
    _check_sde_inference_inputs(prob, t, observations, sigma)
    param_vns = map(_as_varname, syms)
    # default args are updated with user supplied args
    sample_args = (;
        sampler = Turing.NUTS(0.65),
        parallel_type = MCMCSerial(),
        num_samples = 1000,
        n_chains = 1,
        sample_args...,
    )

    # Plain arrays (and unset parameters) receive the sampled vector directly; structured
    # containers are rebuilt from it, as in `turing_inference`.
    repack = if prob.p isa AbstractArray || !SciMLStructures.isscimlstructure(prob.p)
        identity
    else
        SciMLStructures.canonicalize(SciMLStructures.Tunable(), prob.p)[2]
    end

    Turing.@model function sde_infer(x, ::Type{T} = Float64) where {T <: Real}
        theta = Vector{T}(undef, length(priors))
        for i in 1:length(priors)
            # Same run-time varname handling as in `turing_inference`.
            param, __varinfo__ = tilde_assume!!(
                __model__.context, priors[i], param_vns[i], NoTemplate(), __varinfo__
            )
            theta[i] = param
        end
        Turing.@addlogprob! _em_loglikelihood(prob, repack(theta), t, x, sigma, T)
        return
    end false

    chn = sample(
        sde_infer(observations),
        sample_args...;
        progress = progress,
        sample_kwargs...
    )
    return chn
end
