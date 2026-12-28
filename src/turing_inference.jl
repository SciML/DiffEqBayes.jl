_as_varname(name::Symbol) = VarName{name}()
_as_varname(vn::VarName) = vn

_default_turing_likelihood(u, p, t, σ) = MvNormal(u, σ[1]^2 * Diagonal(ones(length(u))))

"""
    turing_inference(prob, alg, t, data, priors; kwargs...)

Run Bayesian parameter inference for a SciML problem with Turing.jl. The problem
`prob` is solved with `alg` at save times `t`, compared against `data`, and the
unknown parameters are sampled from `priors`.

# Arguments

- `prob`: an `AbstractSciMLProblem` to solve for each parameter draw.
- `alg`: the solver passed to `solve`.
- `t`: save times at which the solution is compared with `data`.
- `data`: observations corresponding to `t`.
- `priors`: an iterable of priors for the model parameters.

# Keywords

- `likelihood_dist_priors`: priors for the likelihood scale parameters. The default
  is `[InverseGamma(2, 3)]`.
- `likelihood`: callable returning the observation distribution from `(u, p, t, σ)`.
- `syms`: Turing variable names for the sampled parameters. The default creates one
  name per entry in `priors`.
- `sample_u0`: whether the initial condition is included in the sampled parameters.
- `progress`: whether Turing displays sampling progress.
- `solve_kwargs`: dictionary of keyword arguments forwarded to `solve`; `:save_idxs`
  defaults to `nothing`.
- `sample_args`: named arguments controlling Turing's sampler, with defaults of
  `NUTS(0.65)`, `MCMCSerial()`, `1000` samples, and one chain.
- `sample_kwargs`: additional keyword arguments forwarded to `Turing.sample`.
  If `:initial_params` is omitted, each chain starts from `Turing.InitFromPrior()`.

# Returns

Returns the chain produced by `Turing.sample`. With current Turing releases this is a
`FlexiChains.VNChain` of size `(num_samples, n_chains)` rather than the older
`MCMCChains.Chains`. Draws are indexed using the `VarName` values in `syms`.

# Examples

```julia
chain = turing_inference(prob, Tsit5(), t, data, priors; syms = [:a])
mean(chain[@varname(a)])
```
"""
function turing_inference(
        prob::SciMLBase.AbstractSciMLProblem,
        alg,
        t,
        data,
        priors;
        likelihood_dist_priors = [InverseGamma(2, 3)],
        likelihood = _default_turing_likelihood,
        syms = [Turing.@varname(theta[i]) for i in 1:length(priors)],
        sample_u0 = false,
        progress = false,
        solve_kwargs = Dict(), # accept SciML DiffEq solve kwargs
        sample_args = NamedTuple(), # accept Turing.jl sample args
        sample_kwargs = Dict() # accept Turing.jl sample kwargs
    )
    N = length(priors)
    param_vns = map(_as_varname, syms)
    # default args are updated with user supplied args
    solve_options = (; save_idxs = nothing, solve_kwargs...)
    save_idxs = solve_options.save_idxs
    nu = save_idxs === nothing ? length(prob.u0) : length(save_idxs)
    _saveat = t === nothing ? Float64[] : t
    sample_args = (;
        sampler = Turing.NUTS(0.65),
        parallel_type = MCMCSerial(),
        num_samples = 1000,
        n_chains = 1,
        sample_args...,
    )
    # NUTS defaults to InitFromUniform(-2, 2) in unconstrained space, which can
    # start ODE initial conditions where the chain sticks. Draw from the priors
    # unless the caller already set `initial_params`.
    sample_kwargs = copy(sample_kwargs)
    if !haskey(sample_kwargs, :initial_params)
        sample_kwargs[:initial_params] = fill(Turing.InitFromPrior(), sample_args.n_chains)
    end

    _p, repack,
        aliases = if SciMLStructures.isscimlstructure(prob.p)
        SciMLStructures.canonicalize(SciMLStructures.Tunable(), prob.p)
    else
        prob.p, identity, true
    end

    Turing.@model function infer(x, ::Type{T} = Float64) where {T <: Real}
        theta = Vector{T}(undef, length(priors))
        for i in 1:length(priors)
            # `~` cannot take a varname known only at run time, and DynamicPPL removed
            # `NamedDist` in 0.42.13, so call the tilde pipeline as `@model` would for a
            # bare-symbol left-hand side, then store the draw into `theta[i]` by hand.
            param, __varinfo__ = tilde_assume!!(
                __model__.context, priors[i], param_vns[i], NoTemplate(), __varinfo__
            )
            theta[i] = param
        end
        σ = Vector{T}(undef, length(likelihood_dist_priors))
        for i in 1:length(likelihood_dist_priors)
            σ[i] ~ likelihood_dist_priors[i]
        end
        u0 = convert.(T, sample_u0 ? theta[1:nu] : prob.u0)
        p = if sample_u0
            theta[(nu + 1):end]
        elseif likelihood === _default_turing_likelihood
            theta
        else
            # A solver callback can mutate p; custom likelihoods see the original draw.
            copy(theta)
        end
        if length(u0) < length(prob.u0)
            # assumes u is ordered such that the observed variables are in the beginning, consistent with ordered theta
            for i in length(u0):length(prob.u0)
                push!(u0, convert(T, prob.u0[i]))
            end
        end
        sol = solve(
            prob, alg; u0 = u0, p = repack(p), saveat = _saveat,
            progress = progress, solve_options...
        )
        failure = size(sol, 2) < length(_saveat)

        if failure
            Turing.@addlogprob! -Inf
            return
        end
        if ndims(sol) == 1
            x ~ likelihood(Array(sol), theta, Inf, σ)
        else
            for i in 1:length(t)
                x[:, i] ~ likelihood(sol[:, i], theta, sol.t[i], σ)
            end
        end
        return
    end false

    # Instantiate a Model object.
    model = infer(data)
    chn = sample(
        model,
        sample_args...;
        progress = progress,
        sample_kwargs...
    )
    return chn
end
