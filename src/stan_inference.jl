"""
    StanResult(model, return_code, chains)

Result returned by [`stan_inference`](@ref) after a successful Stan run.

# Fields

- `model::M`: the `StanSample.SampleModel` used for sampling.
- `return_code::R`: the result returned by `StanSample.stan_sample`.
- `chains::C`: the samples returned by `StanSample.read_samples`, using the requested
  `output_format`.

The result displays the contents of `chains` when printed with the `text/plain` MIME type.

# Examples

```julia
result = StanResult(nothing, 0, (;))
result.chains
```
"""
struct StanResult{M, R, C}
    model::M
    return_code::R
    chains::C
end

function Base.show(io::IO, mime::MIME"text/plain", res::StanResult)
    return show(io, mime, res.chains)
end

"""
    StanODEData()

Marker used in the `vars` argument of [`stan_inference`](@ref) to include the simulated
ODE data in the likelihood tuple passed to the Stan model. Other entries in `vars` are
interpreted as prior distributions for likelihood parameters.

# Examples

```julia
using Distributions: Normal

vars = (StanODEData(), Normal(0, 1))
```
"""
struct StanODEData end

function generate_priors(n::Integer, priors)
    priors_string = ""
    if priors === nothing
        for i in 1:n
            priors_string = string(priors_string, "theta_$i ~ normal(0, 1)", " ; ")
        end
    else
        for i in 1:n
            priors_string = string(
                priors_string, "theta_$i ~ ", stan_string(priors[i]),
                ";"
            )
        end
    end
    return priors_string
end

function generate_theta(n::Integer, priors)
    theta = ""
    for i in 1:n
        upper_bound = ""
        lower_bound = ""
        if !isnothing(priors) && maximum(priors[i]) != Inf
            upper_bound = string("upper=", maximum(priors[i]))
        end
        if !isnothing(priors) && minimum(priors[i]) != -Inf
            lower_bound = string("lower=", minimum(priors[i]))
        end
        if lower_bound != "" && upper_bound != ""
            theta = string(
                theta, "real", "<$lower_bound", ",", "$upper_bound>",
                " theta_$i", ";"
            )
        elseif lower_bound != ""
            theta = string(theta, "real", "<$lower_bound", ">", " theta_$i", ";")
        elseif upper_bound != ""
            theta = string(theta, "real", "<", "$upper_bound>", " theta_$i", ";")
        else
            theta = string(theta, "real", " theta_$i", ";")
        end
    end
    return theta
end

"""
    stan_inference(prob, alg, t, data, priors = nothing; kwargs...)

Run Bayesian parameter inference for a SciML problem with StanSample.jl.

When `stanmodel` is omitted, `prob` is translated to Stan's ODE interface and a Stan
model is generated. The model is then sampled against `data` at the save times `t`.
When `stanmodel` is supplied, it is sampled directly and `diffeq_string` can be used
to provide the already-generated differential-equation function.

# Arguments

- `prob`: an `AbstractSciMLProblem` containing the initial condition, parameters, and
  time span used by the generated Stan model.
- `alg`: one of `:adams`, `:rk45`, or `:bdf` when a model is generated. These select
  Stan's corresponding ODE integrators.
- `t`: the time points at which observations are available.
- `data`: an array whose columns correspond to the entries of `t` and whose rows
  correspond to the components of the problem state.
- `priors`: an iterable of prior distributions for the model parameters, or `nothing`
  to use Stan's `normal(0, 1)` prior for every parameter.

# Keywords

- `stanmodel`: an existing `StanSample.SampleModel`, or `nothing` to generate one.
- `likelihood`: the likelihood distribution type or value understood by `stan_string`.
  The default is `Normal`.
- `vars`: a tuple describing the likelihood parameters. Use `StanODEData()` for the
  simulated data and distributions for additional likelihood hyperparameters.
- `sample_u0`: whether the selected initial-condition entries should be sampled as
  parameters. The default is `false`.
- `solve_kwargs`: a dictionary of Stan ODE options. Supported keys are `:save_idxs`,
  `:reltol`, `:abstol`, and `:maxiter`.
- `diffeq_string`: a pre-generated Stan differential-equation function, or `nothing`
  to generate it from `prob` with ModelingToolkit.
- `sample_kwargs`: a dictionary of Stan sampling options. Supported keys are
  `:num_samples`, `:num_warmups`, `:num_cpp_chains`, `:num_chains`, `:num_threads`,
  and `:delta`.
- `output_format`: the format passed to `StanSample.read_samples`. The default is
  `:dataframe`.
- `print_summary`: whether StanSample prints the sampling summary. The default is
  `true`.
- `tmpdir`: directory used for generated Stan files and build artifacts. The default
  is a new temporary directory.

# Returns

Returns a [`StanResult`](@ref) containing the model, Stan return code, and sampled
chains when sampling succeeds. If Stan reports a failure, the error object from the
Stan return code is returned instead.

# Throws

Throws an error if a generated model is requested with an unsupported `alg`.

# Examples

```julia
using DiffEqBayes

result = stan_inference(prob, :rk45, times, observations, priors;
    vars = (StanODEData(),))
result.chains
```
"""
function stan_inference(
        prob::SciMLBase.AbstractSciMLProblem,
        alg,
        # Positional arguments
        t,
        data,
        priors = nothing;
        stanmodel = nothing,
        # DiffEqBayes keyword arguments
        likelihood = Normal,
        vars = (StanODEData(), InverseGamma(3, 3)),
        sample_u0 = false,
        # Stan differential equation function keyword arguments
        solve_kwargs = Dict(),
        diffeq_string = nothing,
        # stan_sample keyword arguments
        sample_kwargs = Dict(),
        # read_samples arguments
        # `:dataframe` rather than `:mcmcchains`: StanSample only provides the
        # `:mcmcchains` format through its MCMCChains extension, and MCMCChains
        # is no longer in the dependency graph (Turing 0.45 uses FlexiChains, and
        # MCMCChains cannot be added — StanSample caps it <7 while the rest of the
        # stack requires >=7.6). The result is a DataFrame with one column per
        # Stan parameter (`theta_1`, `theta_2`, ...), all chains appended.
        output_format = :dataframe,
        # read_summary arguments
        print_summary = true,
        # pass in existing tmpdir
        tmpdir = mktempdir()
    )
    # update default stan diff eq function kw args
    solve_kwargs = merge(
        Dict(
            :save_idxs => nothing,
            :reltol => 1.0e-3,
            :abstol => 1.0e-6,
            :maxiter => Int(1.0e5)
        ),
        solve_kwargs
    )
    # update default stan sample kw args
    sample_kwargs = merge(
        Dict(
            :num_samples => 1000,
            :num_warmups => 1000,
            :num_cpp_chains => 1,
            :num_chains => 1,
            :num_threads => 1,
            :delta => 0.8
        ),
        sample_kwargs
    )

    # make kw arg from dicts available as old vars
    save_idxs = solve_kwargs[:save_idxs]
    reltol = solve_kwargs[:reltol]
    abstol = solve_kwargs[:abstol]
    maxiter = solve_kwargs[:maxiter]

    num_samples = sample_kwargs[:num_samples]
    num_warmups = sample_kwargs[:num_warmups]
    num_cpp_chains = sample_kwargs[:num_cpp_chains]
    num_chains = sample_kwargs[:num_chains]
    num_threads = sample_kwargs[:num_threads]
    delta = sample_kwargs[:delta]

    save_idxs !== nothing && length(save_idxs) == 1 ? save_idxs = save_idxs[1] :
        save_idxs = save_idxs
    length_of_y = length(prob.u0)
    save_idxs = something(save_idxs, 1:length_of_y)

    length_of_params = length(vars)
    sys = isnothing(diffeq_string) ? ModelingToolkitBase.modelingtoolkitize(prob) : nothing
    if sys !== nothing
        length_of_parameter = length(ModelingToolkitBase.parameters(sys)) +
            sample_u0 * length(save_idxs)
    else
        length_of_parameter = length(prob.p) + sample_u0 * length(save_idxs)
    end

    if stanmodel === nothing
        if alg == :adams
            algorithm = "ode_adams_tol"
        elseif alg == :rk45
            algorithm = "ode_rk45_tol"
        elseif alg == :bdf
            algorithm = "ode_bdf_tol"
        else
            error("The choices for alg are :adams, :rk45, or :bdf")
        end

        hyper_params = ""
        tuple_hyper_params = ""
        setup_params = ""
        thetas = ""
        theta_names = ""
        theta_string = generate_theta(length_of_parameter, priors)

        for i in 1:length_of_parameter
            thetas = string(thetas, "real theta_$i", ";")
            theta_names = string(theta_names, "theta_$i", ",")
        end
        for i in 1:length_of_params
            if isa(vars[i], StanODEData)
                tuple_hyper_params = string(tuple_hyper_params, "u_hat[t,$save_idxs]", ",")
            else
                dist = stan_string(vars[i])
                hyper_params = string(hyper_params, "sigma$(i - 1) ~ $dist;")
                tuple_hyper_params = string(tuple_hyper_params, "sigma$(i - 1)", ",")
                setup_params = string(
                    setup_params,
                    "row_vector<lower=0>[$(length(save_idxs))] sigma$(i - 1);"
                )
            end
        end

        tuple_hyper_params = tuple_hyper_params[1:(length(tuple_hyper_params) - 1)]
        priors_string = string(generate_priors(length_of_parameter, priors))
        stan_likelihood = stan_string(likelihood)

        if sample_u0
            nu = length(save_idxs)
            dv_names_ind = findfirst("$nu", theta_names)[1]
            param_theta = rstrip(theta_names[(dv_names_ind + 2):end], ',')
            if nu < length(prob.u0)
                u0 = ""
                for u_ in prob.u0[(nu + 1):length(prob.u0)]
                    u0 = u0 * string(u_)
                end
                integral_string = "u_hat = $algorithm(sho, [$(theta_names[1:dv_names_ind]),$u0]', t0, ts, $reltol, $abstol, $maxiter, [$param_theta]');"
            else
                integral_string = "u_hat = $algorithm(sho, [$(theta_names[1:dv_names_ind])]', t0, ts, $reltol, $abstol, $maxiter, [$param_theta]');"
            end
        else
            integral_string = "u_hat = $algorithm(sho, u0, t0, ts, $reltol, $abstol, $maxiter, [$(rstrip(theta_names, ','))]');"
        end

        binsearch_string = """
            int bin_search(real x, int min_val, int max_val){
                int range = (max_val - min_val + 1) / 2;
                int mid_pt = min_val + range;
                int out;
                while (range > 0) {
                    if (x == mid_pt) {
                        out = mid_pt;
                        range = 0;
                    } else {
                        range = (range + 1) / 2;
                        mid_pt = x > mid_pt ? mid_pt + range: mid_pt - range;
                    }
            }
            return out;
        }
        """

        if isnothing(diffeq_string)
            diffeq_string = Symbolics.build_function(
                [eq.rhs for eq in ModelingToolkitBase.equations(sys)],
                ModelingToolkitBase.unknowns(sys),
                ModelingToolkitBase.parameters(sys),
                only(ModelingToolkitBase.independent_variables(sys));
                expression = Val{true},
                fname = :sho,
                target = Symbolics.StanTarget()
            )
        end

        parameter_estimation_model = "
            functions {
                $(diffeq_string)
            }
            data {
                vector[$(length_of_y)] u0;
                int<lower=1> T;
                array[T,$(length(save_idxs))] real internal_var___u;
                real t0;
                array[T] real ts;
            }
            parameters {
                $(setup_params)
                $(theta_string)
            }
            model{
                array[T] vector[$length_of_y] u_hat;
                $hyper_params
                $priors_string
                $integral_string
                for (t in 1:T){
                    internal_var___u[t,:] ~ $stan_likelihood($tuple_hyper_params);
                }
            }
        "

        stanmodel = SampleModel(
            "parameter_estimation_model",
            parameter_estimation_model,
            tmpdir
        )
    end

    data = Dict(
        "u0" => prob.u0, "T" => length(t),
        "internal_var___u" => view(data, :, 1:length(t)),
        "t0" => prob.tspan[1], "ts" => t
    )

    @time rc = stan_sample(
        stanmodel; data, num_threads, num_cpp_chains,
        num_samples, num_warmups, num_chains, delta
    )

    if success(rc)
        return StanResult(stanmodel, rc, read_samples(stanmodel, output_format))
    else
        rc.err
    end
end
