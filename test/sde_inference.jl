using DiffEqBayes
using DiffEqBayes: _em_loglikelihood, _em_transition_logpdf
using Distributions, ForwardDiff, LinearAlgebra, Random
using SciMLBase: SDEFunction, SDEProblem, SplitSDEProblem
using Test
using Turing

# Minimal vector type standing in for labeled state arrays such as ComponentArrays.
struct LabeledState{T} <: AbstractVector{T}
    values::Vector{T}
end
Base.size(x::LabeledState) = size(x.values)
Base.IndexStyle(::Type{<:LabeledState}) = IndexLinear()
Base.getindex(x::LabeledState, i::Int) = x.values[i]
Base.setindex!(x::LabeledState, value, i::Int) = (x.values[i] = value)
function Base.similar(::LabeledState, ::Type{T}, dims::Tuple{Int}) where {T}
    return LabeledState(Vector{T}(undef, dims))
end

# Observation container whose column slices are `LabeledState`s, not plain `Vector`s.
struct LabeledObservations{T} <: AbstractMatrix{T}
    values::Matrix{T}
end
Base.size(x::LabeledObservations) = size(x.values)
Base.getindex(x::LabeledObservations, i::Int, j::Int) = x.values[i, j]
function Base.similar(::LabeledObservations, ::Type{T}, dims::Tuple{Int}) where {T}
    return LabeledState(Vector{T}(undef, dims))
end

# Central finite differences, used as an AD-independent gradient reference.
function central_gradient(f, x; h = 1.0e-6)
    return map(eachindex(x)) do j
        step = zeros(length(x))
        step[j] = h
        return (f(x .+ step) - f(x .- step)) / (2h)
    end
end

@testset "Scalar SDE with state-dependent diagonal noise" begin
    drift!(du, u, p, t) = (du[1] = p[1] * (p[2] - u[1]))
    diffusion!(du, u, p, t) = (du[1] = p[3] * sqrt(abs(u[1]) + 1))
    drift(u, p, t) = [p[1] * (p[2] - u[1])]
    diffusion(u, p, t) = [p[3] * sqrt(abs(u[1]) + 1)]
    scalar_drift(u, p, t) = p[1] * (p[2] - u)
    scalar_diffusion(u, p, t) = p[3] * sqrt(abs(u) + 1)

    t = [0.0, 0.1, 0.3, 0.6]
    data = [0.5 0.7 0.4 0.9]
    p = [1.2, 0.8, 0.6]
    inplace_prob = SDEProblem(drift!, diffusion!, [0.5], (0.0, 0.6), p)
    outofplace_prob = SDEProblem(drift, diffusion, [0.5], (0.0, 0.6), p)
    scalar_prob = SDEProblem(scalar_drift, scalar_diffusion, 0.5, (0.0, 0.6), p)

    # Independent evaluation of the Euler-Maruyama transition densities.
    function reference(p, sigma)
        return sum(1:(length(t) - 1)) do i
            dt = t[i + 1] - t[i]
            x = data[1, i]
            mean_next = x + p[1] * (p[2] - x) * dt
            variance = abs2(p[3]) * (abs(x) + 1) * dt + abs2(sigma)
            return logpdf(Normal(mean_next, sqrt(variance)), data[1, i + 1])
        end
    end

    # Reference values computed separately with SciPy.
    @test reference(p, 0.0) ≈ -0.399584716884109
    @test reference(p, 0.2) ≈ -0.6362096808210967

    for prob in (inplace_prob, outofplace_prob, scalar_prob), sigma in (0.0, 0.2)
        @test _em_loglikelihood(prob, p, t, data, sigma) ≈ reference(p, sigma)
        # Repeated evaluations target one fixed density: nothing is simulated.
        @test _em_loglikelihood(prob, p, t, data, sigma) ==
            _em_loglikelihood(prob, p, t, data, sigma)
        loglikelihood = q -> _em_loglikelihood(prob, q, t, data, sigma)
        @test ForwardDiff.gradient(loglikelihood, p) ≈
            central_gradient(loglikelihood, p) rtol = 1.0e-6
    end

    # The diffusion parameter enters the likelihood.
    @test _em_loglikelihood(inplace_prob, [1.2, 0.8, 0.3], t, data, 0.0) ≈
        -1.611026461852265

    # A noise-free component has no transition density unless `sigma` regularizes it.
    @test _em_loglikelihood(inplace_prob, [1.2, 0.8, 0.0], t, data, 0.0) == -Inf
    @test isfinite(_em_loglikelihood(inplace_prob, [1.2, 0.8, 0.0], t, data, 0.2))

    # Large but representable scales must not overflow: neither the diffusion nor
    # `sigma` may be squared before scaling, and integer `sigma` must not wrap.
    @test _em_transition_logpdf([0.0], [0.0], [0.0], [1.0e154], 1.0, 0.0) ≈
        logpdf(Normal(0, 1.0e154), 0)
    @test _em_transition_logpdf([0.0], [0.0], [0.0], [1.0e155], 1.0e-20, 0.0) ≈
        logpdf(Normal(0, 1.0e145), 0)
    @test _em_transition_logpdf([0.0], [0.0], [0.0], [0.0], 1.0, Int64(10)^10) ≈
        logpdf(Normal(0, 1.0e10), 0)
end

@testset "Non-diagonal noise uses the full transition covariance" begin
    # Two states driven by one shared Wiener process: perfectly correlated increments.
    no_drift!(du, u, p, t) = fill!(du, 0)
    shared_noise!(du, u, p, t) = fill!(du, p[1])
    shared_prob = SDEProblem(
        no_drift!, shared_noise!, zeros(2), (0.0, 1.0), [1.0];
        noise_rate_prototype = zeros(2, 1)
    )
    shared_data = [0.0 1.0; 0.0 -1.0]
    shared = _em_loglikelihood(shared_prob, [1.0], [0.0, 1.0], shared_data, 0.1)
    @test shared ≈ logpdf(MvNormal(zeros(2), [1.01 1.0; 1.0 1.01]), [1.0, -1.0])
    @test shared ≈ -99.88435933445069
    # Treating the two components as independently driven would give about -2.84.
    @test shared < -50

    # Two states and three Wiener processes; `noise!` writes only the nonzero entries.
    function drift!(du, u, p, t)
        du[1] = -p[1] * u[1]
        du[2] = u[1] - u[2]
        return nothing
    end
    function noise!(du, u, p, t)
        du[1, 1] = p[2]
        du[1, 3] = p[3] * u[2]
        du[2, 2] = p[4]
        du[2, 3] = p[3]
        return nothing
    end
    drift(u, p, t) = [-p[1] * u[1], u[1] - u[2]]
    noise(u, p, t) = [p[2] 0 p[3] * u[2]; 0 p[4] p[3]]

    t = [0.0, 0.2, 0.5, 0.6]
    data = [1.0 1.3 0.8 1.1; 0.5 0.2 0.6 0.4]
    p = [0.7, 0.4, 0.3, 0.5]
    inplace_prob = SDEProblem(
        drift!, noise!, [1.0, 0.5], (0.0, 0.6), p; noise_rate_prototype = zeros(2, 3)
    )
    outofplace_prob = SDEProblem(
        drift, noise, [1.0, 0.5], (0.0, 0.6), p; noise_rate_prototype = zeros(2, 3)
    )

    function reference(p, sigma)
        return sum(1:(length(t) - 1)) do i
            dt = t[i + 1] - t[i]
            u = data[:, i]
            G = noise(u, p, t[i])
            covariance = Matrix(Symmetric(G * G' * dt + Diagonal(abs2.(sigma))))
            mean_next = u + drift(u, p, t[i]) * dt
            return logpdf(MvNormal(mean_next, covariance), data[:, i + 1])
        end
    end

    # Reference values computed separately with SciPy.
    @test reference(p, [0.0, 0.0]) ≈ -6.2130645449992175
    @test reference(p, [0.1, 0.2]) ≈ -3.7725678551841892

    for prob in (inplace_prob, outofplace_prob)
        @test _em_loglikelihood(prob, p, t, data, 0.0) ≈ reference(p, [0.0, 0.0])
        @test _em_loglikelihood(prob, p, t, data, [0.1, 0.2]) ≈ reference(p, [0.1, 0.2])
        loglikelihood = q -> _em_loglikelihood(prob, q, t, data, [0.1, 0.2])
        @test ForwardDiff.gradient(loglikelihood, p) ≈
            central_gradient(loglikelihood, p) rtol = 1.0e-6
    end
end

@testset "Rank-deficient diffusion has no transition density" begin
    # Both states are driven by the first Wiener process only, so `G Gᵀ` has rank one
    # even though rounding makes it look positive definite.
    G = [3.0 0.0; 0.3 0.0]
    @test _em_transition_logpdf(zeros(2), zeros(2), zeros(2), G, 1.0, 0.0) == -Inf
    regularized = Matrix(Symmetric(G * G' + Diagonal(fill(abs2(0.1), 2))))
    @test _em_transition_logpdf(zeros(2), zeros(2), zeros(2), G, 1.0, 0.1) ≈
        logpdf(MvNormal(zeros(2), regularized), zeros(2))
end

@testset "Rank detection does not depend on the scale of the states" begin
    # Full-rank covariance whose states differ by seven orders of magnitude.
    G = [1.0e6 0.0; 0.0 0.1]
    sigma = [0.0, 0.01]
    y = [0.5, 0.1]
    reference = logpdf(Normal(0, 1.0e6), y[1]) + logpdf(Normal(0, hypot(0.1, 0.01)), y[2])
    @test reference ≈ -13.850827201756779
    for dt in (1.0, 1.0f0)
        @test _em_transition_logpdf(y, zeros(2), zeros(2), G, dt, sigma) ≈ reference
        # The diagonal representation of the same model agrees.
        @test _em_transition_logpdf(y, zeros(2), zeros(2), [1.0e6, 0.1], dt, sigma) ≈
            reference
    end
end

@testset "A positive sigma always gives a density" begin
    # Two states sharing one Wiener process, in single precision. `sigma` makes the
    # covariance positive definite even though its condition number is about 2e14.
    G = Float32[1000 0; 1000 0]
    origin = zeros(Float32, 2)
    reference = -(2 * log(2π) + log(2.0e6 + 1.0e-8) + log(1.0e-8)) / 2
    @test _em_transition_logpdf(origin, origin, origin, G, 1.0f0, 1.0f-4) ≈
        reference atol = 1.0e-3
    @test _em_transition_logpdf(origin, origin, origin, G, 1.0f0, 0.0f0) == -Inf

    # The density must not depend on how the same covariance is split over the Wiener
    # processes, also for a nonzero residual along the weakly regularized direction.
    # References computed separately in exact decimal arithmetic.
    rotated = Float32[800 600; 800 600]
    y = Float32[0, 1.0e-4]
    for noise in (G, rotated)
        @test _em_transition_logpdf(y, origin, origin, noise, 1.0f0, 1.0f-4) ≈
            -0.13186553843315105 atol = 1.0e-6
        @test _em_transition_logpdf(y, origin, origin, noise, 1.0f0, Float32[0, 1.0e-4]) ≈
            -0.03529194815317464 atol = 1.0e-6
        @test _em_transition_logpdf(y, origin, origin, noise, 1.0f0, 0.0f0) == -Inf
    end
end

@testset "Integer observations and times do not wrap or lose precision" begin
    # Unsigned sensor counts: 99 - 100 must not wrap around.
    reference = logpdf(Normal(100, 1), 99)
    @test _em_transition_logpdf(UInt16[99], UInt16[100], [0.0], [1.0], 1.0, 0.0) ≈
        reference
    @test _em_transition_logpdf(
        UInt16[99], UInt16[100], [0.0], fill(1.0, 1, 1), 1.0, 0.0
    ) ≈ reference
    still!(du, u, p, t) = fill!(du, 0)
    unit_noise!(du, u, p, t) = fill!(du, 1)
    prob = SDEProblem(still!, unit_noise!, [0.0], (0.0, 1.0), [1.0])
    @test _em_loglikelihood(prob, [1.0], [0, 1], UInt16[100 99], 0.0) ≈ reference

    # Integer timestamps far from zero keep their exact spacing.
    epoch = 1_700_000_000_000_000_000
    data = [0.0 10.0]
    for spacing in (100, 200)
        @test DiffEqBayes._em_spacing([epoch, epoch + spacing], 1) == spacing
        @test _em_loglikelihood(prob, [1.0], [epoch, epoch + spacing], data, 0.0) ≈
            _em_loglikelihood(prob, [1.0], [0, spacing], data, 0.0)
        @test DiffEqBayes._check_sde_inference_inputs(
            prob, [epoch, epoch + spacing], data, 0.0
        ) === nothing
    end

    # Rational timestamps with different denominators: the fixed-width cross product
    # overflows unless the operands are widened first.
    ticks = [60 + 1 // Int64(10)^9, 60 + 2 // Int64(999_999_937)]
    exact_spacing = Float64(big(ticks[2]) - big(ticks[1]))
    @test exact_spacing ≈ 1.000000126000008e-9
    @test DiffEqBayes._em_spacing(ticks, 1) ≈ exact_spacing
    @test DiffEqBayes._check_sde_inference_inputs(prob, ticks, [0.0 0.0], 0.0) === nothing
    @test _em_loglikelihood(prob, [1.0], ticks, [0.0 0.0], 0.0) ≈
        logpdf(Normal(0, sqrt(exact_spacing)), 0)
end

@testset "Diffusion shape must match the states" begin
    # Two states, but the diffusion callback returns a single row.
    short_noise(u, p, t) = fill(p[1], 1, 1)
    short_prob = SDEProblem(
        (u, p, t) -> zero(u), short_noise, zeros(2), (0.0, 1.0), [1.0];
        noise_rate_prototype = zeros(2, 1)
    )
    data = [0.0 0.1; 0.0 0.2]
    @test_throws DimensionMismatch _em_loglikelihood(
        short_prob, [1.0], [0.0, 1.0], data, 0.1
    )
    @test_throws DimensionMismatch _em_transition_logpdf(
        [0.1, 0.2], zeros(2), zeros(2), fill(1.0, 1, 1), 1.0, 0.1
    )
    @test_throws DimensionMismatch _em_transition_logpdf(
        [0.1, 0.2], zeros(2), zeros(2), [1.0], 1.0, 0.1
    )

    # A matrix-valued diffusion needs a `noise_rate_prototype`.
    unannounced_prob = SDEProblem(
        (u, p, t) -> zero(u), (u, p, t) -> fill(p[1], 2, 1), zeros(2), (0.0, 1.0), [1.0]
    )
    @test_throws DimensionMismatch _em_loglikelihood(
        unannounced_prob, [1.0], [0.0, 1.0], data, 0.1
    )
end

@testset "State array types are preserved for the callbacks" begin
    function typed_drift!(du::LabeledState, u::LabeledState, p, t)
        du[1] = -p[1] * u.values[1]
        du[2] = u.values[1] - u.values[2]
        return nothing
    end
    function typed_diffusion!(du::LabeledState, u::LabeledState, p, t)
        du[1] = p[2]
        du[2] = p[2] * u.values[1]
        return nothing
    end
    typed_drift(u::LabeledState, p, t) = [-p[1] * u.values[1], u.values[1] - u.values[2]]
    typed_diffusion(u::LabeledState, p, t) = [p[2], p[2] * u.values[1]]

    # The first observation differs from `u0`, so the callbacks must see the data.
    u0 = LabeledState([0.0, 0.0])
    t = [0.0, 0.5]
    data = [1.0 0.8; 0.5 0.7]
    p = [0.7, 0.4]
    inplace_prob = SDEProblem(typed_drift!, typed_diffusion!, u0, (0.0, 0.5), p)
    outofplace_prob = SDEProblem(typed_drift, typed_diffusion, u0, (0.0, 0.5), p)

    function reference(p)
        x = data[:, 1]
        dt = t[2] - t[1]
        mean_next = x + [-p[1] * x[1], x[1] - x[2]] * dt
        deviation = [p[2], p[2] * x[1]] * sqrt(dt)
        return sum(logpdf.(Normal.(mean_next, deviation), data[:, 2]))
    end

    for prob in (inplace_prob, outofplace_prob)
        @test _em_loglikelihood(prob, p, t, data, 0.0) ≈ reference(p)
        loglikelihood = q -> _em_loglikelihood(prob, q, t, data, 0.0)
        @test ForwardDiff.gradient(loglikelihood, p) ≈
            central_gradient(loglikelihood, p) rtol = 1.0e-6
    end

    # The state type follows `u0`, not the observation container: callbacks written for
    # `Vector` keep working when the columns of `data` slice to another type.
    function vector_drift!(du::Vector, u::Vector, p, t)
        du[1] = -p[1] * u[1]
        du[2] = u[1] - u[2]
        return nothing
    end
    function vector_diffusion!(du::Vector, u::Vector, p, t)
        du[1] = p[2]
        du[2] = p[2] * u[1]
        return nothing
    end
    vector_drift(u::Vector, p, t) = [-p[1] * u[1], u[1] - u[2]]
    vector_diffusion(u::Vector, p, t) = [p[2], p[2] * u[1]]
    labeled_data = LabeledObservations(data)
    @test labeled_data[:, 1] isa LabeledState
    vector_inplace = SDEProblem(vector_drift!, vector_diffusion!, zeros(2), (0.0, 0.5), p)
    vector_outofplace = SDEProblem(vector_drift, vector_diffusion, zeros(2), (0.0, 0.5), p)
    for prob in (vector_inplace, vector_outofplace)
        @test _em_loglikelihood(prob, p, t, data, 0.0) ≈ reference(p)
        @test _em_loglikelihood(prob, p, t, labeled_data, 0.0) ≈ reference(p)
    end
end

@testset "Invalid inputs are rejected before sampling" begin
    drift!(du, u, p, t) = (du .= -p[1] .* u)
    diffusion!(du, u, p, t) = fill!(du, p[2])
    prob = SDEProblem(drift!, diffusion!, zeros(2), (0.0, 1.0), [1.0, 0.5])
    priors = [Uniform(0, 5), Uniform(0, 2)]
    t = [0.0, 0.5, 1.0]
    data = [0.0 0.1 0.2; 0.0 -0.1 0.3]

    @test_throws ArgumentError sde_inference(prob, [0.0, 0.5, 0.5], data, priors)
    @test_throws ArgumentError sde_inference(prob, [0.0, 0.5, Inf], data, priors)
    # Finite endpoints whose spacing overflows.
    @test_throws ArgumentError sde_inference(
        prob, [-floatmax(Float64), floatmax(Float64)], data[:, 1:2], priors
    )
    # Decreasing integer times whose fixed-width difference would wrap to a positive
    # value, while an ordinary increasing integer grid stays valid.
    @test_throws ArgumentError sde_inference(
        prob, [typemax(Int), typemin(Int)], data[:, 1:2], priors
    )
    @test DiffEqBayes._check_sde_inference_inputs(prob, [0, 1, 2], data, 0.0) === nothing
    @test_throws ArgumentError sde_inference(prob, [0.0], data[:, 1:1], priors)
    @test_throws DimensionMismatch sde_inference(prob, t, data[:, 1:2], priors)
    @test_throws DimensionMismatch sde_inference(prob, t, data[1:1, :], priors)
    @test_throws ArgumentError sde_inference(prob, t, data, priors; sigma = -0.1)
    @test_throws DimensionMismatch sde_inference(prob, t, data, priors; sigma = [0.1])

    matrix_prob = SDEProblem(drift!, diffusion!, zeros(2, 1), (0.0, 1.0), [1.0, 0.5])
    @test_throws ArgumentError sde_inference(matrix_prob, t, data, priors)

    # A mass matrix changes the transition density and is not supported.
    mass_prob = SDEProblem(
        SDEFunction(drift!, diffusion!; mass_matrix = [2.0 0.0; 0.0 1.0]),
        zeros(2), (0.0, 1.0), [1.0, 0.5]
    )
    @test_throws ArgumentError sde_inference(mass_prob, t, data, priors)

    # Split SDEs evaluate the drift through a cache owned by the problem.
    split_prob = SplitSDEProblem(
        drift!, drift!, diffusion!, zeros(2), (0.0, 1.0), [1.0, 0.5]
    )
    @test_throws ArgumentError sde_inference(split_prob, t, data, priors)

    # Fewer Wiener processes than states makes the covariance singular without `sigma`.
    shared_prob = SDEProblem(
        drift!, diffusion!, zeros(2), (0.0, 1.0), [1.0, 0.5];
        noise_rate_prototype = zeros(2, 1)
    )
    @test_throws ArgumentError sde_inference(shared_prob, t, data, priors)
end

@testset "Sampling through the exported interface" begin
    # Out-of-place scalar problem with observations passed as a vector.
    scalar_prob = SDEProblem(
        (u, p, t) -> p[1] * (p[2] - u), (u, p, t) -> p[3], 0.0, (0.0, 1.0),
        [1.0, 0.0, 0.5]
    )
    chain = sde_inference(
        scalar_prob, [0.0, 0.5, 1.0], [0.0, 0.2, 0.1],
        [Uniform(0, 5), Normal(0, 1), Uniform(0.05, 2)];
        syms = [:rate, :level, :noise],
        sample_args = (sampler = Turing.MH(), num_samples = 2)
    )
    @test size(chain, 1) == 2
    @test size(chain, 2) == 1
    @test length(chain[@varname(rate)]) == 2
    @test length(chain[@varname(level)]) == 2
    @test length(chain[@varname(noise)]) == 2

    # Ornstein-Uhlenbeck process simulated from its exact transition density, so the
    # data do not depend on the discretization being tested.
    rate, level, noise = 1.0, 2.0, 0.5
    dt = 0.1
    t = collect(0.0:dt:99.9)
    rng = Random.Xoshiro(2026)
    data = Matrix{Float64}(undef, 1, length(t))
    data[1, 1] = level
    decay = exp(-rate * dt)
    stationary_step = noise * sqrt((1 - abs2(decay)) / (2 * rate))
    for i in 1:(length(t) - 1)
        data[1, i + 1] = level + (data[1, i] - level) * decay +
            stationary_step * randn(rng)
    end

    drift!(du, u, p, t) = (du[1] = p[1] * (p[2] - u[1]))
    diffusion!(du, u, p, t) = (du[1] = p[3])
    prob = SDEProblem(drift!, diffusion!, [level], (0.0, 99.9), [rate, level, noise])
    priors = [Uniform(0, 5), Normal(0, 5), Uniform(0.05, 2)]

    Random.seed!(1234)
    chain = sde_inference(
        prob, t, data, priors;
        syms = [:rate, :level, :noise], sample_args = (num_samples = 500,)
    )
    @test mean(chain[@varname(rate)]) ≈ rate atol = 0.6
    @test mean(chain[@varname(level)]) ≈ level atol = 0.3
    # The diffusion parameter is identified by the data, not left at its prior mean.
    @test mean(chain[@varname(noise)]) ≈ noise atol = 0.1
end
