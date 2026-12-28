using DiffEqBayes
using Distributions: MvNormal, Normal
using OrdinaryDiffEq: Tsit5
using SciMLBase: DiscreteCallback, ODEProblem, solve
using Test
using Turing

@testset "public Bayesian inference interface" begin
    problem = ODEProblem((du, u, p, t) -> (du[1] = p[1]), [0.0], (0.0, 1.0), [0.0])
    times = [0.5, 1.0]
    observations = zeros(1, length(times))
    solution = solve(problem, Tsit5(); saveat = times)
    @test size(solution, 2) == length(times)
    chain = turing_inference(
        problem, Tsit5(), times, observations, [Normal(0, 1)];
        syms = [:rate], sample_args = (sampler = Turing.MH(), num_samples = 2)
    )

    @test size(chain, 1) > 0
    @test StanODEData() isa StanODEData
    result = StanResult(:model, 0, (;))
    @test result.model === :model
    @test result.return_code === 0
    @test result.chains === (;)
end

@testset "Custom Turing likelihood sees the original parameter draw" begin
    problem = ODEProblem((du, u, p, t) -> (du[1] = p[1]), [0.0], (0.0, 1.0), [0.0])
    times = [0.5, 1.0]
    observations = zeros(1, length(times))
    called = Ref(false)
    callback = DiscreteCallback(
        (u, t, integrator) -> t == 0.5,
        integrator -> begin
            called[] = true
            integrator.p[1] = 10
        end;
        save_positions = (false, false)
    )
    draws = Float64[]
    likelihood = (u, p, t, σ) -> begin
        push!(draws, p[1])
        return MvNormal(u, [σ[1]^2;;])
    end
    turing_inference(
        problem, Tsit5(), times, observations, [Normal(0, 1)];
        likelihood, solve_kwargs = Dict(:callback => callback, :tstops => [0.5]),
        sample_args = (sampler = Turing.MH(), num_samples = 2)
    )
    @test called[]
    @test !isempty(draws) && all(!=(10), draws)
end
