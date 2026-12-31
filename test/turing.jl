using DiffEqBayes, OrdinaryDiffEq, ParameterizedFunctions, RecursiveArrayTools
using Test, Distributions, SteadyStateDiffEq, Random
using SciMLBase: SteadyStateProblem
using Turing, ADTypes

println("One parameter case")
f1 = @ode_def begin
    dx = a * x - x * y
    dy = -3y + x * y
end a
u0 = [1.0, 1.0]
tspan = (0.0, 10.0)
prob1 = ODEProblem(f1, u0, tspan, [1.5])
sol = solve(prob1, Tsit5())
t = collect(range(1, stop = 10, length = 10))
randomized = VectorOfArray([(sol(t[i]) + 0.01randn(2)) for i in 1:length(t)])
data = convert(Array, randomized)
priors = [Normal(1.5, 0.01)]

bayesian_result = turing_inference(
    prob1, Tsit5(), t, data, priors; syms = [:a], sample_args = (num_samples = 500,)
)

@show bayesian_result

@test mean(bayesian_result[@varname(a)]) ≈ 1.5 atol = 3.0e-1

bayesian_result = turing_inference(
    prob1, Rosenbrock23(autodiff = AutoFiniteDiff()), t, data, priors;
    syms = [:a], sample_args = (num_samples = 500,)
)

bayesian_result = turing_inference(
    prob1, Rosenbrock23(), t, data, priors; syms = [:a],
    sample_args = (num_samples = 500,)
)

# --- test Multithreaded sampling
println("Multithreaded case")
result_threaded = turing_inference(
    prob1, Tsit5(), t, data, priors;
    syms = [:a], sample_args = (
        parallel_type = MCMCThreads(), num_samples = 500, n_chains = 2,
    )
)

@test size(result_threaded, 2) == 2
@test mean(result_threaded[@varname(a)]) ≈ 1.5 atol = 3.0e-1
# ---

priors = [Normal(1.0, 0.01), Normal(1.0, 0.01), Normal(1.5, 0.01)]
bayesian_result = turing_inference(
    prob1, Tsit5(), t, data, priors;
    sample_u0 = true, syms = [:u1, :u2, :a], sample_args = (num_samples = 500,)
)

@test mean(bayesian_result[@varname(a)]) ≈ 1.5 atol = 3.0e-1
@test mean(bayesian_result[@varname(u1)]) ≈ 1.0 atol = 3.0e-1
@test mean(bayesian_result[@varname(u2)]) ≈ 1.0 atol = 3.0e-1

sol = solve(prob1, Tsit5(); save_idxs = [1])
randomized = VectorOfArray([(sol(t[i]) + 0.01 * randn(1)) for i in 1:length(t)])
data = convert(Array, randomized)
priors = [Normal(1.5, 0.01)]
bayesian_result = turing_inference(
    prob1, Tsit5(), t, data, priors;
    syms = [:a], solve_kwargs = Dict(:save_idxs => [1]), sample_args = (num_samples = 500,)
)

@test mean(bayesian_result[@varname(a)]) ≈ 1.5 atol = 3.0e-1

priors = [Normal(1.0, 0.01), Normal(1.5, 0.01)]
bayesian_result = turing_inference(
    prob1, Tsit5(), t, data, priors;
    sample_u0 = true,
    syms = [:u1, :a], solve_kwargs = Dict(:save_idxs => [1]), sample_args = (num_samples = 500,)
)

@test mean(bayesian_result[@varname(a)]) ≈ 1.5 atol = 3.0e-1
@test mean(bayesian_result[@varname(u1)]) ≈ 1.0 atol = 3.0e-1

println("Four parameter case")
f2 = @ode_def begin
    dx = a * x - b * x * y
    dy = -c * y + d * x * y
end a b c d
u0 = [1.0, 1.0]
tspan = (0.0, 10.0)
p = [1.5, 1.0, 3.0, 1.0]
prob2 = ODEProblem(f2, u0, tspan, p)
sol = solve(prob2, Tsit5())
t = collect(range(1, stop = 10, length = 10))
randomized = VectorOfArray([(sol(t[i]) + 0.01randn(2)) for i in 1:length(t)])
data = convert(Array, randomized)
priors = [
    truncated(Normal(1.5, 0.01), 0, 2), truncated(Normal(1.0, 0.01), 0, 1.5),
    truncated(Normal(3.0, 0.01), 0, 4), truncated(Normal(1.0, 0.01), 0, 2),
]

bayesian_result = turing_inference(
    prob2, Tsit5(), t, data, priors;
    syms = [:a, :b, :c, :d], sample_args = (num_samples = 500,)
)

@show bayesian_result

@test mean(bayesian_result[@varname(a)]) ≈ 1.5 atol = 3.0e-1
@test mean(bayesian_result[@varname(b)]) ≈ 1.0 atol = 3.0e-1
@test mean(bayesian_result[@varname(c)]) ≈ 3.0 atol = 3.0e-1
@test mean(bayesian_result[@varname(d)]) ≈ 1.0 atol = 3.0e-1

println("Steady state problem")
function f(du, u, p, t)
    α = p[1]
    du[1] = 2 - α * u[1]
    return du[2] = u[1] - 4u[2]
end

p = [2.0]
u0 = zeros(2)
s_prob = SteadyStateProblem(f, u0, p)
s_sol = solve(s_prob, SSRootfind())
s_sol = solve(s_prob, DynamicSS(Tsit5()), abstol = 1.0e-4, reltol = 1.0e-3)

# true data is 1.00, 0.25
data = [1.05, 0.23]
priors = [truncated(Normal(2.0, 0.2), 0, 3)]
bayesian_result = turing_inference(
    s_prob, DynamicSS(Tsit5()),
    nothing, data, priors;
    syms = [:α],
    solve_kwargs = Dict(:abstol => 1.0e-4, :reltol => 1.0e-3, :maxiters => 1.0e6),
    sample_args = (num_samples = 500,)
)

@test mean(bayesian_result[@varname(α)]) ≈ 2.0 atol = 3.0e-1

println("Seeded sample_u0 regression")
# Seeds 9 and 43 trap the default NUTS start on 32-bit and 64-bit Julia.
let
    for seed in (9, 43)
        Random.seed!(seed)
        u0_reg = [1.0, 1.0]
        tspan_reg = (0.0, 10.0)
        prob_reg = ODEProblem(f1, u0_reg, tspan_reg, [1.5])
        sol_reg = solve(prob_reg, Tsit5())
        t_reg = collect(range(1, stop = 10, length = 10))
        randomized_reg = VectorOfArray(
            [(sol_reg(t_reg[i]) + 0.01randn(2)) for i in 1:length(t_reg)]
        )
        data_reg = convert(Array, randomized_reg)
        priors_reg = [Normal(1.0, 0.01), Normal(1.0, 0.01), Normal(1.5, 0.01)]
        result_reg = turing_inference(
            prob_reg, Tsit5(), t_reg, data_reg, priors_reg;
            sample_u0 = true, syms = [:u1, :u2, :a], sample_args = (num_samples = 500,)
        )
        @test mean(result_reg[@varname(a)]) ≈ 1.5 atol = 3.0e-1
        @test mean(result_reg[@varname(u1)]) ≈ 1.0 atol = 3.0e-1
        @test mean(result_reg[@varname(u2)]) ≈ 1.0 atol = 3.0e-1
    end
end
