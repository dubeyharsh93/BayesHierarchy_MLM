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


const DEFAULT_REPETITIONS = 1000
length(ARGS) <= 1 || error("Pass one positive integer repetition count.")
const N_REPETITIONS = isempty(ARGS) ? DEFAULT_REPETITIONS : parse(Int, only(ARGS))
N_REPETITIONS > 0 || error("Repetitions must be positive.")
const suffix = N_REPETITIONS == DEFAULT_REPETITIONS ? "" : "_R$(N_REPETITIONS)"
const NM_GRID = [
    (id = 1, n = 50, m = 300), (id = 2, n = 75, m = 300),
    (id = 3, n = 100, m = 300), (id = 4, n = 150, m = 300),
    (id = 5, n = 200, m = 300), (id = 6, n = 300, m = 300),
    (id = 7, n = 400, m = 300), (id = 8, n = 550, m = 300),
    (id = 9, n = 700, m = 300), (id = 10, n = 850, m = 300),
    (id = 11, n = 1000, m = 300),
]
const HETEROGENEITY_REGIMES = [
    (id = 1, name = "low", tau_v = 0.06f0, tau_w = 0.04f0),
    (id = 2, name = "moderate", tau_v = 0.12f0, tau_w = 0.08f0),
    (id = 3, name = "high", tau_v = 0.24f0, tau_w = 0.16f0),
]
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


include(joinpath(GIBBS_ROOT, "construct_sim_matrices.jl"))
include(joinpath(GIBBS_ROOT, "train_test_split.jl"))
include(joinpath(GIBBS_ROOT, "gibbs_sampler.jl"))
include(joinpath(GIBBS_ROOT, "fit_all_covariates.jl"))
include(joinpath(GIBBS_ROOT, "fit_limma.jl"))
include(joinpath(GIBBS_ROOT, "fit_matrixlm.jl"))


function subclass_average(B_metabolite, Z_sub)
    subclass_sizes = vec(sum(Z_sub; dims = 1))
    @assert all(>(0), subclass_sizes)
    return B_metabolite * Z_sub * Diagonal(1.0 ./ subclass_sizes)
end

function simulation_seeds(regime_id::Int, sample_size_id::Int, repetition::Int)
    sim_seed = SEED_BASE + 10_000_000 * regime_id +
               1_000_000 * sample_size_id + 10_000 * repetition
    return (sim_seed = sim_seed, split_seed = sim_seed + 777,
            bayes_matrixlm_seed0 = sim_seed + 2000,
            bayes_limma_seed0 = sim_seed + 4000)
end

function run_one_subclass_rep(; nm, regime, repetition)
    seeds = simulation_seeds(regime.id, nm.id, repetition)
    sim = simulate_bilinear_identity_1level(
        n = nm.n, m = nm.m, p = SIMULATION_SETTINGS.p, H = SIMULATION_SETTINGS.H,
        prop_sub = SIMULATION_SETTINGS.prop_sub,
        theta0_scale = SIMULATION_SETTINGS.theta0_scale,
        tau_v = regime.tau_v, tau_w = regime.tau_w,
        sigma_y = SIMULATION_SETTINGS.sigma_y, T = SIMULATION_SETTINGS.T,
        seed = seeds.sim_seed,
    )
    @assert size(sim.Z_sub) == (nm.m, SIMULATION_SETTINGS.H)
    @assert all(vec(sum(sim.Z_sub; dims = 2)) .== 1)

    split = train_test_split_rows(
        sim.Y, sim.X; train_frac = SPLIT_FRACTION, seed = seeds.split_seed,
    )
    metabolite_fit = fit_matrixlm(
        split.X_train, split.Y_train, sim.Z; shrink_variance = true,
    )
    subclass_fit = fit_matrixlm(split.X_train, split.Y_train, sim.Z_sub)
    limma_fit = fit_limma(split.X_train, split.Y_train)

    _, _, Beta_bayes_matrixlm, SE_beta_bayes_matrixlm, _ =
        fit_bayes_all_covariates_one(
        metabolite_fit.coefficients, metabolite_fit.standard_errors,
        sim.subclass_of_met, sim.H;
        mu0 = BAYES_SETTINGS.mu0, s0 = BAYES_SETTINGS.s0,
        halfcauchy_scale = BAYES_SETTINGS.halfcauchy_scale,
        n_iter = BAYES_SETTINGS.n_iter, burnin = BAYES_SETTINGS.burnin,
        thin = BAYES_SETTINGS.thin, seed0 = seeds.bayes_matrixlm_seed0,
        keep_results = false, return_subclass_summaries = true,
    )

    _, _, Beta_bayes_limma, SE_beta_bayes_limma, _ =
        fit_bayes_all_covariates_one(
        limma_fit.coefficients, limma_fit.standard_errors,
        sim.subclass_of_met, sim.H;
        mu0 = BAYES_SETTINGS.mu0, s0 = BAYES_SETTINGS.s0,
        halfcauchy_scale = BAYES_SETTINGS.halfcauchy_scale,
        n_iter = BAYES_SETTINGS.n_iter, burnin = BAYES_SETTINGS.burnin,
        thin = BAYES_SETTINGS.thin, seed0 = seeds.bayes_limma_seed0,
        keep_results = false, return_subclass_summaries = true,
    )

    Beta_true = permutedims(Float64.(sim.beta))
    Beta_matrixlm = subclass_fit.coefficients
    Beta_limma = subclass_average(limma_fit.coefficients, sim.Z_sub)
    @assert size(Beta_true) == size(Beta_matrixlm) == size(Beta_limma)
    @assert size(Beta_true) == size(Beta_bayes_matrixlm) == size(Beta_bayes_limma)
    mse_matrixlm = mean(abs2, Beta_matrixlm .- Beta_true)
    mse_limma = mean(abs2, Beta_limma .- Beta_true)
    mse_bayes_matrixlm = mean(abs2, Beta_bayes_matrixlm .- Beta_true)
    mse_bayes_limma = mean(abs2, Beta_bayes_limma .- Beta_true)
    metrics = (
        heterogeneity = regime.name, n = nm.n, m = nm.m, rep = repetition,
        subclass_mse_matrixlm = mse_matrixlm, subclass_mse_limma = mse_limma,
        subclass_mse_bayes_matrixlm = mse_bayes_matrixlm,
        subclass_mse_bayes_limma = mse_bayes_limma,
        ratio_matrixlm_bayes_matrixlm = mse_matrixlm / mse_bayes_matrixlm,
        ratio_limma_bayes_limma = mse_limma / mse_bayes_limma,
    )
    return (; metrics, Beta_true, Beta_matrixlm, Beta_limma,
            Beta_bayes_matrixlm, Beta_bayes_limma,
            SE_beta_bayes_matrixlm, SE_beta_bayes_limma)
end

function run_subclass_grid()
    rows = NamedTuple[]
    total = length(HETEROGENEITY_REGIMES) * length(NM_GRID) * N_REPETITIONS
    position = 0
    for regime in HETEROGENEITY_REGIMES, nm in NM_GRID
        println("Starting regime=$(regime.name), n=$(nm.n), repetitions=$N_REPETITIONS")
        for repetition in 1:N_REPETITIONS
            position += 1
            result = run_one_subclass_rep(; nm, regime, repetition)
            push!(rows, result.metrics)
            if repetition == 1 || repetition % 1000 == 0 || repetition == N_REPETITIONS
                println("  Completed $repetition / $N_REPETITIONS [$position/$total]")
            end
        end
    end
    return DataFrame(rows)
end

subclass_results = run_subclass_grid()
subclass_summary = combine(
    groupby(subclass_results, [:heterogeneity, :n, :m]),
    :subclass_mse_matrixlm => mean => :mean_mse_matrixlm,
    :subclass_mse_limma => mean => :mean_mse_limma,
    :subclass_mse_bayes_matrixlm => mean => :mean_mse_bayes_matrixlm,
    :subclass_mse_bayes_limma => mean => :mean_mse_bayes_limma,
    nrow => :n_repetitions,
)
subclass_summary.ratio_matrixlm_bayes_matrixlm =
    subclass_summary.mean_mse_matrixlm ./
    subclass_summary.mean_mse_bayes_matrixlm
subclass_summary.ratio_limma_bayes_limma =
    subclass_summary.mean_mse_limma ./ subclass_summary.mean_mse_bayes_limma
heterogeneity_order = Dict("low" => 1, "moderate" => 2, "high" => 3)
sort!(subclass_summary, [:heterogeneity, :n],
      by = x -> x isa String ? heterogeneity_order[x] : x)
subclass_summary


table_dir = joinpath(RESULTS_ROOT, "tables")
mkpath(table_dir)
CSV.write(joinpath(table_dir, "simulation_subclass_all_reps$(suffix).csv"), subclass_results)
CSV.write(joinpath(table_dir, "simulation_subclass_summary$(suffix).csv"), subclass_summary)
println("Simulation Complete")
