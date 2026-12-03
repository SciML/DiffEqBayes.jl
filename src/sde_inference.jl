# Drift and diffusion of `prob` at the state `u`. `T` is the element type of the sampled
# parameters, so the in-place buffers can hold dual numbers.
function _sde_coefficients(prob::SciMLBase.SDEProblem, u, p, t, ::Type{T}) where {T}
    SciMLBase.isinplace(prob) || return prob.f(u, p, t), prob.g(u, p, t)
    prototype = prob.noise_rate_prototype
    drift = similar(u, T)
    diffusion = prototype === nothing ? similar(u, T) : zeros(T, size(prototype))
    prob.f(drift, u, p, t)
    prob.g(diffusion, u, p, t)
    return drift, diffusion
end

_em_widen_time(t::Integer) = signed(widen(t))
_em_widen_time(t::Rational) = widen(t)
_em_spacing(a, b) = float(b - a)
function _em_spacing(a::Union{Integer, Rational}, b::Union{Integer, Rational})
    return float(_em_widen_time(b) - _em_widen_time(a))
end

function _em_covariance(diffusion, dt, sigma)
    factor = vcat(sqrt(dt) .* transpose(diffusion), Diagonal(sigma))
    # Equilibrate the columns so the rank test is independent of state units.
    scales = map(LinearAlgebra.norm, eachcol(factor))
    invalid = findfirst(s -> !(isfinite(s) && s > 0), scales)
    invalid === nothing || throw(LinearAlgebra.PosDefException(invalid))

    R = LinearAlgebra.qr(factor ./ transpose(scales)).R
    pivots = LinearAlgebra.diag(R)
    # A diagonal regularizer with no zero entries guarantees full rank.
    tolerance = all(!iszero, sigma) ? 0 : size(factor, 1) * eps(eltype(factor))
    singular = findfirst(p -> !(abs(p) > tolerance), pivots)
    singular === nothing || throw(LinearAlgebra.PosDefException(singular))

    upper = sign.(pivots) .* R .* transpose(scales)
    return PDMat(LinearAlgebra.Cholesky(upper, 'U', 0))
end

# Distribution of observation `i + 1` given observation `i` under one Euler-Maruyama step:
# a Gaussian with mean `x + f Δt` and covariance `G Gᵀ Δt + Diagonal(sigma .^ 2)`.
function _em_transition(prob::SciMLBase.SDEProblem, p, t, data, i, sigma)
    x = data[:, i]
    dt = _em_spacing(t[i], t[i + 1])
    T = promote_type(eltype(p), float(eltype(data)))
    u = prob.u0 isa Number ? x[1] : x
    drift, diffusion = _sde_coefficients(prob, u, p, t[i], T)
    matrix_noise = diffusion isa AbstractMatrix
    S = float(promote_type(T, typeof(dt), eltype(drift), eltype(diffusion), eltype(sigma)))
    W = matrix_noise ? promote_type(S, Float64) : S
    spacing = W(dt)
    mean = W.(x) .+ W.(drift) .* spacing
    regularizer = W.(sigma) .+ zeros(W, length(x))
    covariance = if matrix_noise
        _em_covariance(W.(diffusion), spacing, regularizer)
    else
        Diagonal(abs2.(W.(diffusion)) .* spacing .+ abs2.(regularizer))
    end
    return MvNormal(mean, covariance)
end

function _check_sde_inference_inputs(prob::SciMLBase.SDEProblem, t, data)
    plain = prob.u0 isa Union{Number, AbstractVector} &&
        prob.f isa SciMLBase.SDEFunction && prob.f.mass_matrix == LinearAlgebra.I &&
        prob.noise === nothing
    if !plain
        message = "`sde_inference` needs a plain `SDEProblem` with a scalar or vector " *
            "state driven by Wiener noise: mass matrices, split or dynamical " *
            "functions, and custom `noise` processes are not supported."
        throw(ArgumentError(message))
    elseif size(data) != (length(prob.u0), length(t))
        expected = (length(prob.u0), length(t))
        throw(DimensionMismatch("`data` must have size $expected, got $(size(data))."))
    elseif !all(i -> t[i] < t[i + 1] && 0 < _em_spacing(t[i], t[i + 1]) < Inf, 1:(length(t) - 1))
        throw(ArgumentError("The observation times `t` must be strictly increasing with finite spacing."))
    end
    return nothing
end

"""
    sde_inference(prob::SDEProblem, t, data, priors; kwargs...)

Run Bayesian parameter inference for a discretely observed stochastic differential
equation with Turing.jl, using the Euler-Maruyama pseudo-likelihood.

For `du = f(u, p, t) dt + G(u, p, t) dW`, each transition between consecutive
observations is modeled as one Euler-Maruyama step started at the earlier observation:

```math
x_{i+1} \\mid x_i \\sim \\mathcal{N}\\left(x_i + f(x_i, p, t_i) \\Delta t_i,\\;
G(x_i, p, t_i) G(x_i, p, t_i)^\\top \\Delta t_i + \\operatorname{diag}(\\sigma^2)\\right),
```

where `xᵢ = data[:, i]` and `Δtᵢ = t[i + 1] - t[i]`. Each transition is an observed
`MvNormal` in the Turing model, built from one evaluation of `prob.f` and `prob.g`. The
SDE is never simulated, so no solver is needed and the log-density is a deterministic
function of the parameters that NUTS can target.

The approximation is accurate when `Δtᵢ` is small relative to the time scales of the
drift and diffusion. It biases the posterior when the data are sparse in time.

# Arguments

- `prob`: an `SDEProblem` with a scalar or vector state, in-place or out-of-place, with
  diagonal noise or non-diagonal noise (through `noise_rate_prototype`). Only its drift
  and diffusion are used: `u0` sets the shape of the state and `tspan` is ignored. Mass
  matrices, split or dynamical functions, and custom `noise` processes are rejected.
- `t`: strictly increasing observation times.
- `data`: observations, with `data[:, i]` the full state observed at `t[i]`. A vector is
  accepted for a scalar state. The first observation is conditioned on.
- `priors`: an iterable of priors, one per parameter. The sampled values are passed to
  the drift and diffusion as the parameter vector `p`.

# Keywords

- `sigma`: standard deviation of an independent Gaussian term added to every transition,
  as a number or one value per state. The default `0` gives the plain Euler-Maruyama
  transition. The covariance must be positive definite, so a diffusion with fewer noise
  terms than states, or with noise-free components, needs `sigma > 0`. This is a
  regularizer, not a measurement model: the previous observation is still treated as the
  exact state.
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
    _check_sde_inference_inputs(prob, t, observations)
    param_vns = map(_as_varname, syms)
    # default args are updated with user supplied args
    sample_args = (;
        sampler = Turing.NUTS(0.65),
        parallel_type = MCMCSerial(),
        num_samples = 1000,
        n_chains = 1,
        sample_args...,
    )

    Turing.@model function sde_infer(x, ::Type{T} = Float64) where {T <: Real}
        theta = Vector{T}(undef, length(priors))
        for i in 1:length(priors)
            # Same run-time varname handling as in `turing_inference`.
            param, __varinfo__ = tilde_assume!!(
                __model__.context, priors[i], param_vns[i], NoTemplate(), __varinfo__
            )
            theta[i] = param
        end
        for i in 1:(length(t) - 1)
            x[:, i + 1] ~ _em_transition(prob, theta, t, x, i, sigma)
        end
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
