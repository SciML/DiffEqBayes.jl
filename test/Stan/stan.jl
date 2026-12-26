using DiffEqBayes, OrdinaryDiffEq, ParameterizedFunctions,
    RecursiveArrayTools, Distributions, Test

println("One parameter case")
f1 = @ode_def begin
    dx = a * x - x * y
    dy = -3y + x * y
end a
u0 = [1.0, 1.0]
tspan = (0.0, 10.0)
p = [1.5]
prob1 = ODEProblem(f1, u0, tspan, p)
sol = solve(prob1, Tsit5())
t = collect(range(1, stop = 10, length = 50))
randomized = VectorOfArray([(sol(t[i]) + 0.01randn(2)) for i in 1:length(t)])
data = convert(Array, randomized)
priors = [truncated(Normal(1.5, 0.1), 1.0, 1.8)]

sample_kwargs = Dict(:num_samples => 300, :num_warmups => 500)
solve_kwargs = Dict(:save_idxs => [1])
alg = :rk45

bayesian_result = stan_inference(
    prob1, alg, t, data, priors; sample_kwargs, likelihood = Normal
)

@test mean(bayesian_result.chains.theta_1) ≈ 1.5 atol = 3.0e-1

# The compiled Stan model supplies the dynamics when sampling again.
data_problem = ODEProblem(
    (u, p, t) -> error("The existing Stan model should supply the dynamics"), u0, tspan, p
)
bayesian_result2 = stan_inference(
    data_problem, alg, t, data, priors;
    stanmodel = bayesian_result.model, sample_kwargs, likelihood = Normal
)

@test bayesian_result2.model === bayesian_result.model
@test mean(bayesian_result2.chains.theta_1) ≈ 1.5 atol = 3.0e-1

priors = [
    truncated(Normal(1.0, 0.01), 0.5, 2.0),
    truncated(Normal(1.0, 0.01), 0.5, 2.0),
    truncated(Normal(1.5, 0.01), 1.0, 2.0),
]
bayesian_result = stan_inference(
    prob1, alg, t, data, priors; sample_kwargs, likelihood = Normal, sample_u0 = true
)

@test mean(bayesian_result.chains.theta_1) ≈ 1.0 atol = 3.0e-1
@test mean(bayesian_result.chains.theta_2) ≈ 1.0 atol = 3.0e-1
@test mean(bayesian_result.chains.theta_3) ≈ 1.5 atol = 3.0e-1

sol = solve(prob1, Tsit5(), save_idxs = [1])
randomized = VectorOfArray([(sol(t[i]) + 0.01 * randn(1)) for i in 1:length(t)])
data = convert(Array, randomized)
priors = [truncated(Normal(1.5, 0.1), 0.5, 2)]
bayesian_result = stan_inference(
    prob1, alg, t, data, priors; solve_kwargs, sample_kwargs, likelihood = Normal
)

@test mean(bayesian_result.chains.theta_1) ≈ 1.5 atol = 3.0e-1

priors = [truncated(Normal(1.0, 0.01), 0.5, 2), truncated(Normal(1.5, 0.01), 0.5, 2)]
bayesian_result = stan_inference(
    prob1, alg, t, data, priors; solve_kwargs, sample_kwargs,
    likelihood = Normal, sample_u0 = true
)

@test mean(bayesian_result.chains.theta_1) ≈ 1.0 atol = 3.0e-1
@test mean(bayesian_result.chains.theta_2) ≈ 1.5 atol = 3.0e-1

println("Four parameter case")
f1 = @ode_def begin
    dx = a * x - b * x * y
    dy = -c * y + d * x * y
end a b c d
u0 = [1.0, 1.0]
tspan = (0.0, 10.0)
p = [1.5, 1.0, 3.0, 1.0]
prob1 = ODEProblem(f1, u0, tspan, p)
sol = solve(prob1, Tsit5())
t = collect(range(1, stop = 10, length = 50))
randomized = VectorOfArray([(sol(t[i]) + 0.01randn(2)) for i in 1:length(t)])
data = convert(Array, randomized)
priors = [
    truncated(Normal(1.5, 0.01), 0.5, 2), truncated(Normal(1.0, 0.01), 0.5, 1.5),
    truncated(Normal(3.0, 0.01), 0.5, 4), truncated(Normal(1.0, 0.01), 0.5, 2),
]

bayesian_result = stan_inference(
    prob1, alg, t, data, priors; sample_kwargs = Dict(
        :num_samples => 100,
        :num_warmups => 500
    ),
    vars = (DiffEqBayes.StanODEData(), InverseGamma(4, 1))
)
@test mean(bayesian_result.chains.theta_1) ≈ 1.5 atol = 1.0e-1
@test mean(bayesian_result.chains.theta_2) ≈ 1.0 atol = 1.0e-1
@test mean(bayesian_result.chains.theta_3) ≈ 3.0 atol = 1.0e-1
@test mean(bayesian_result.chains.theta_4) ≈ 1.0 atol = 1.0e-1

@testset "Supplied Stan differential equation" begin
    prob = ODEProblem(
        (u, p, t) -> error("The supplied Stan function should provide the dynamics"),
        [1.0], (0.0, 1.0), [1.0]
    )
    diffeq_string = """
    vector sho(real t, vector y, vector theta) {
        return theta[1] * y;
    }
    """
    times = [0.5, 1.0]
    data = reshape(exp.(times), 1, :)
    samples = 30
    result = stan_inference(
        prob, :rk45, times, data; diffeq_string,
        sample_kwargs = Dict(:num_samples => samples, :num_warmups => 60)
    )
    @test result isa StanResult
    @test size(result.chains, 1) == samples
end
