using Pkg
Pkg.activate(@__DIR__)

using CSV
using DataFrames
using Distributions
using LinearAlgebra
using MatrixLM
using Random
using RCall
using Statistics

const GIBBS_ROOT = joinpath(@__DIR__, "gibbs_src")
const RESULTS_ROOT = joinpath(@__DIR__, "results")


const DEFAULT_REPETITIONS = 100
length(ARGS) <= 1 || error("Pass one positive integer repetition count.")
const N_REPETITIONS = isempty(ARGS) ? DEFAULT_REPETITIONS : parse(Int, only(ARGS))
N_REPETITIONS > 0 || error("Repetitions must be positive.")
const suffix = N_REPETITIONS == DEFAULT_REPETITIONS ? "" : "_R$(N_REPETITIONS)"
const NM_GRID = [
    (id = 1, n = 50, m = 300),
    (id = 3, n = 100, m = 300),
    (id = 5, n = 200, m = 300),
    (id = 7, n = 400, m = 300),
    (id = 9, n = 700, m = 300),
    (id = 11, n = 1000, m = 300),
]
const HETEROGENEITY_REGIMES = [
    (id = 1, name = "low", tau_v = 0.06f0, tau_w = 0.04f0),
    (id = 2, name = "moderate", tau_v = 0.12f0, tau_w = 0.08f0),
    (id = 3, name = "high", tau_v = 0.24f0, tau_w = 0.16f0),
]
const CORRUPTION_LEVELS = [0.0, 0.10, 0.25, 0.40, 0.60, 0.80, 1.0]
const SPLIT_FRACTION = 0.70
const SEED_BASE = 1

SIMULATION_SETTINGS = (
    p = 10, H = 4, prop_sub = [0.55, 0.25, 0.15, 0.05],
    theta0_scale = 0.2f0, sigma_y = 1.0f0, T = Float32,
)
BAYES_SETTINGS = (
    mu0 = 0.0, s0 = 1.0, halfcauchy_scale = 1.0,
    n_iter = 2000, burnin = 100, thin = 1,
)

# Primary and supplementary observation-summary methods.
const ACTIVE_VARIANTS = [
    (method = "limma", se_type = "moderated"),
    (method = "MatrixLM", se_type = "shrunk"),
]


include(joinpath(GIBBS_ROOT, "construct_sim_matrices.jl"))
include(joinpath(GIBBS_ROOT, "train_test_split.jl"))
include(joinpath(GIBBS_ROOT, "gibbs_sampler.jl"))
include(joinpath(GIBBS_ROOT, "fit_all_covariates.jl"))
include(joinpath(GIBBS_ROOT, "fit_limma.jl"))
include(joinpath(GIBBS_ROOT, "fit_matrixlm.jl"))


function fit_observation_summary(X, Y, variant)
    fit = variant.method == "limma" ? fit_limma(X, Y) :
        fit_matrixlm(X, Y, Matrix{Float64}(I, size(Y, 2), size(Y, 2));
                     shrink_variance = true, se_from_variance = false)
    return (; variant..., coefficients = fit.coefficients,
            standard_errors = fit.standard_errors)
end


function corrupt_subclass_labels(subclass_true::Vector{Int}, H::Int;
                                 fraction::Float64, seed::Int)
    @assert 0.0 <= fraction <= 1.0
    @assert all(h -> any(==(h), subclass_true), 1:H)
    rng = MersenneTwister(seed)
    subclass_corrupt = copy(subclass_true)
    n_corrupt = round(Int, fraction * length(subclass_true))
    selected = randperm(rng, length(subclass_true))[1:n_corrupt]
    for j in selected
        old_label = subclass_true[j]
        draw = rand(rng, 1:(H - 1))
        subclass_corrupt[j] = draw >= old_label ? draw + 1 : draw
    end
    realized_fraction = count(subclass_corrupt .!= subclass_true) /
                        length(subclass_true)
    @assert count(subclass_corrupt .!= subclass_true) == n_corrupt
    @assert all(h -> any(==(h), subclass_corrupt), 1:H)
    return (; labels = subclass_corrupt, realized_fraction, n_corrupt)
end



function simulation_seeds(regime_id::Int, sample_size_id::Int, repetition::Int)
    sim_seed = SEED_BASE + 10_000_000 * regime_id +
               1_000_000 * sample_size_id + 10_000 * repetition
    return (sim_seed = sim_seed, split_seed = sim_seed + 777,
            bayes_seed0 = sim_seed + 2000)
end

function run_one_corruption_rep(; nm, regime, repetition)
    seeds = simulation_seeds(regime.id, nm.id, repetition)
    sim = simulate_bilinear_identity_1level(
        n = nm.n, m = nm.m, p = SIMULATION_SETTINGS.p, H = SIMULATION_SETTINGS.H,
        prop_sub = SIMULATION_SETTINGS.prop_sub,
        theta0_scale = SIMULATION_SETTINGS.theta0_scale,
        tau_v = regime.tau_v, tau_w = regime.tau_w,
        sigma_y = SIMULATION_SETTINGS.sigma_y, T = SIMULATION_SETTINGS.T,
        seed = seeds.sim_seed,
    )
    split = train_test_split_rows(
        sim.Y, sim.X; train_frac = SPLIT_FRACTION, seed = seeds.split_seed,
    )
    B_true = Float64.(sim.B_true)
    rows = NamedTuple[]

    for variant in ACTIVE_VARIANTS
        observed = fit_observation_summary(split.X_train, split.Y_train, variant)
        B_baseline = Float64.(observed.coefficients)
        mse_baseline = mean(abs2, B_baseline .- B_true)
        global_labels = fill(1, nm.m)
        B_global, _, _ = fit_bayes_all_covariates_one(
            observed.coefficients, observed.standard_errors,
            global_labels, 1;
            mu0 = BAYES_SETTINGS.mu0, s0 = BAYES_SETTINGS.s0,
            halfcauchy_scale = BAYES_SETTINGS.halfcauchy_scale,
            n_iter = BAYES_SETTINGS.n_iter, burnin = BAYES_SETTINGS.burnin,
            thin = BAYES_SETTINGS.thin, seed0 = seeds.bayes_seed0,
            keep_results = false,
        )
        mse_global = mean(abs2, Float64.(B_global) .- B_true)

        for (corruption_id, fraction) in enumerate(CORRUPTION_LEVELS)
            corrupted = corrupt_subclass_labels(
                sim.subclass_of_met, sim.H; fraction = fraction,
                seed = seeds.sim_seed + 100_100 + corruption_id,
            )
            B_bayes, _, _ = fit_bayes_all_covariates_one(
                observed.coefficients, observed.standard_errors,
                corrupted.labels, sim.H;
                mu0 = BAYES_SETTINGS.mu0, s0 = BAYES_SETTINGS.s0,
                halfcauchy_scale = BAYES_SETTINGS.halfcauchy_scale,
                n_iter = BAYES_SETTINGS.n_iter, burnin = BAYES_SETTINGS.burnin,
                thin = BAYES_SETTINGS.thin, seed0 = seeds.bayes_seed0,
                keep_results = false,
            )
            mse_bayes = mean(abs2, Float64.(B_bayes) .- B_true)
            push!(rows, (
                method = variant.method, se_type = variant.se_type,
                variant = "$(variant.method) $(variant.se_type) SE",
                requested_corruption = fraction,
                realized_corruption = corrupted.realized_fraction,
                n_corrupt = corrupted.n_corrupt,
                coef_mse_baseline = mse_baseline,
                coef_mse_bayes = mse_bayes, coef_mse_global = mse_global,
                ratio_coef_mse = mse_baseline / mse_bayes,
                ratio_coef_mse_global = mse_baseline / mse_global,
            ))
        end
    end
    return rows
end

function run_corruption_grid()
    rows = NamedTuple[]
    total = length(HETEROGENEITY_REGIMES) * length(NM_GRID) * N_REPETITIONS
    position = 0
    for regime in HETEROGENEITY_REGIMES, nm in NM_GRID
        println("Starting regime=$(regime.name), n=$(nm.n), repetitions=$N_REPETITIONS")
        for repetition in 1:N_REPETITIONS
            position += 1
            replicate_rows = run_one_corruption_rep(; nm, regime, repetition)
            for row in replicate_rows
                push!(rows, merge(
                    (heterogeneity = regime.name, n = nm.n, m = nm.m,
                     rep = repetition), row,
                ))
            end
            if repetition == 1 || repetition % 10 == 0 || repetition == N_REPETITIONS
                println("  Completed $repetition / $N_REPETITIONS [$position/$total]")
            end
        end
    end
    return DataFrame(rows)
end

corruption_results = run_corruption_grid()
corruption_summary = combine(
    groupby(corruption_results,
            [:method, :se_type, :variant, :heterogeneity, :n, :m,
             :requested_corruption]),
    :realized_corruption => mean => :mean_realized_corruption,
    :coef_mse_baseline => mean => :mean_mse_baseline,
    :coef_mse_bayes => mean => :mean_mse_bayes,
    :coef_mse_global => mean => :mean_mse_global,
    nrow => :n_repetitions,
)
corruption_summary.ratio_of_mean_mses =
    corruption_summary.mean_mse_baseline ./ corruption_summary.mean_mse_bayes
corruption_summary.ratio_of_mean_mses_global =
    corruption_summary.mean_mse_baseline ./ corruption_summary.mean_mse_global
heterogeneity_order = Dict("low" => 1, "moderate" => 2, "high" => 3)
sort!(corruption_summary, [:variant, :n, :heterogeneity, :requested_corruption],
      by = x -> x isa String && haskey(heterogeneity_order, x) ?
          heterogeneity_order[x] : x)
corruption_summary


table_dir = joinpath(RESULTS_ROOT, "tables")
mkpath(table_dir)
CSV.write(joinpath(table_dir, "simulation_label_corruption_all_reps$(suffix).csv"), corruption_results)
CSV.write(joinpath(table_dir, "simulation_label_corruption_summary$(suffix).csv"), corruption_summary)
println("Simulation Complete")
