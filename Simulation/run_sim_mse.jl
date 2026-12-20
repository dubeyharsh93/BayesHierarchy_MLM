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
    (n = 50, m = 300), (n = 75, m = 300), (n = 100, m = 300),
    (n = 150, m = 300), (n = 200, m = 300), (n = 300, m = 300),
    (n = 400, m = 300), (n = 550, m = 300), (n = 700, m = 300),
    (n = 850, m = 300), (n = 1000, m = 300),
]
const HETEROGENEITY_REGIMES = [
    (id = 1, name = "low", tau_v = 0.06f0, tau_w = 0.04f0),
    (id = 2, name = "moderate", tau_v = 0.12f0, tau_w = 0.08f0),
    (id = 3, name = "high", tau_v = 0.24f0, tau_w = 0.16f0),
]
const SPLIT_FRACTION = 0.70
const SEED_BASE = 1


include(joinpath(GIBBS_ROOT, "construct_sim_matrices.jl"))
include(joinpath(GIBBS_ROOT, "train_test_split.jl"))
include(joinpath(GIBBS_ROOT, "gibbs_sampler.jl"))
include(joinpath(GIBBS_ROOT, "fit_all_covariates.jl"))
include(joinpath(GIBBS_ROOT, "fit_limma.jl"))
include(joinpath(GIBBS_ROOT, "fit_matrixlm.jl"))


SIMULATION_SETTINGS = (
    p = 10, H = 4, prop_sub = [0.55, 0.25, 0.15, 0.05],
    theta0_scale = 0.2f0, sigma_y = 1.0f0, T = Float32,
)
BAYES_SETTINGS = (
    mu0 = 0.0, s0 = 1.0, halfcauchy_scale = 1.0,
    n_iter = 2000, burnin = 100, thin = 1,
)


function fit_all_observation_summaries(X, Y)
    matrixlm_shrunk = fit_matrixlm(X, Y, Matrix{Float64}(I, size(Y, 2), size(Y, 2)); shrink_variance = true, se_from_variance = false)
    limma_fit = fit_limma(X, Y)


    return [
        (method = "limma", se_type = "moderated",
         coefficients = limma_fit.coefficients,
         standard_errors = limma_fit.standard_errors,
         lambda_correlation = missing, lambda_variance = missing),
        (method = "MatrixLM", se_type = "shrunk",
         coefficients = matrixlm_shrunk.coefficients,
         standard_errors = matrixlm_shrunk.standard_errors,
         lambda_correlation = Float64(matrixlm_shrunk.shrinkage_factor.correlation),
         lambda_variance = Float64(matrixlm_shrunk.shrinkage_factor.variance)),
    ]
end

function test_mse(Y_test::AbstractMatrix{<:Real},
                  X_test::AbstractMatrix{<:Real},
                  B::AbstractMatrix{<:Real})
    return mean(abs2, Y_test .- X_test * B)
end

function global_subclass_labels(m::Int)
    @assert m > 0
    return fill(1, m)
end

function simulation_seeds(regime_id::Int, sample_size_id::Int, repetition::Int)
    sim_seed = SEED_BASE + 10_000_000 * regime_id +
               1_000_000 * sample_size_id + 10_000 * repetition
    return (
        sim_seed = sim_seed,
        split_seed = sim_seed + 777,
        bayes_seed0 = sim_seed + 2000,
    )
end

function run_one_simulation_rep(; n, m, regime, seeds)
    sim = simulate_bilinear_identity_1level(
        n = n, m = m, p = SIMULATION_SETTINGS.p, H = SIMULATION_SETTINGS.H,
        prop_sub = SIMULATION_SETTINGS.prop_sub,
        theta0_scale = SIMULATION_SETTINGS.theta0_scale,
        tau_v = regime.tau_v, tau_w = regime.tau_w,
        sigma_y = SIMULATION_SETTINGS.sigma_y, T = SIMULATION_SETTINGS.T,
        seed = seeds.sim_seed,
    )
    split = train_test_split_rows(
        sim.Y, sim.X; train_frac = SPLIT_FRACTION, seed = seeds.split_seed,
    )
    observation_summaries = fit_all_observation_summaries(
        split.X_train, split.Y_train,
    )
    B_true = Float64.(sim.B_true)
    global_labels = global_subclass_labels(m)
    rows = NamedTuple[]

    for observed in observation_summaries
        B_bayes, _, _ = fit_bayes_all_covariates_one(
            observed.coefficients, observed.standard_errors,
            sim.subclass_of_met, sim.H;
            mu0 = BAYES_SETTINGS.mu0, s0 = BAYES_SETTINGS.s0,
            halfcauchy_scale = BAYES_SETTINGS.halfcauchy_scale,
            n_iter = BAYES_SETTINGS.n_iter, burnin = BAYES_SETTINGS.burnin,
            thin = BAYES_SETTINGS.thin, seed0 = seeds.bayes_seed0,
            keep_results = false,
        )
        B_global, _, _ = fit_bayes_all_covariates_one(
            observed.coefficients, observed.standard_errors,
            global_labels, 1;
            mu0 = BAYES_SETTINGS.mu0, s0 = BAYES_SETTINGS.s0,
            halfcauchy_scale = BAYES_SETTINGS.halfcauchy_scale,
            n_iter = BAYES_SETTINGS.n_iter, burnin = BAYES_SETTINGS.burnin,
            thin = BAYES_SETTINGS.thin, seed0 = seeds.bayes_seed0,
            keep_results = false,
        )
        B_baseline = Float64.(observed.coefficients)
        B_bayes = Float64.(B_bayes)
        B_global = Float64.(B_global)
        coef_mse_baseline = mean(abs2, B_baseline .- B_true)
        coef_mse_bayes = mean(abs2, B_bayes .- B_true)
        coef_mse_global = mean(abs2, B_global .- B_true)
        test_mse_baseline = test_mse(split.Y_test, split.X_test, B_baseline)
        test_mse_bayes = test_mse(split.Y_test, split.X_test, B_bayes)
        test_mse_global = test_mse(split.Y_test, split.X_test, B_global)
        push!(rows, (
            method = observed.method, se_type = observed.se_type,
            variant = "$(observed.method) $(observed.se_type) SE",
            coef_mse_baseline = coef_mse_baseline,
            coef_mse_bayes = coef_mse_bayes,
            coef_mse_global = coef_mse_global,
            ratio_coef_mse = coef_mse_baseline / coef_mse_bayes,
            ratio_coef_mse_global = coef_mse_baseline / coef_mse_global,
            test_mse_baseline = test_mse_baseline,
            test_mse_bayes = test_mse_bayes,
            test_mse_global = test_mse_global,
            ratio_test_mse = test_mse_baseline / test_mse_bayes,
            ratio_test_mse_global = test_mse_baseline / test_mse_global,
            lambda_correlation = observed.lambda_correlation,
            lambda_variance = observed.lambda_variance,
        ))
    end
    return rows
end

function run_simulation_grid()
    rows = NamedTuple[]
    total = length(HETEROGENEITY_REGIMES) * length(NM_GRID) * N_REPETITIONS
    position = 0
    for regime in HETEROGENEITY_REGIMES, (sample_size_id, nm) in enumerate(NM_GRID)
        println("Starting regime=$(regime.name), n=$(nm.n), m=$(nm.m), repetitions=$N_REPETITIONS")
        for repetition in 1:N_REPETITIONS
            position += 1
            seeds = simulation_seeds(regime.id, sample_size_id, repetition)
            variant_results = run_one_simulation_rep(
                n = nm.n, m = nm.m, regime = regime, seeds = seeds,
            )
            for result in variant_results
                push!(rows, merge(
                    (heterogeneity = regime.name, n = nm.n, m = nm.m, rep = repetition),
                    result,
                ))
            end
            if repetition == 1 || repetition % 10 == 0 || repetition == N_REPETITIONS
                println("  Completed repetition $repetition / $N_REPETITIONS [$position/$total]")
            end
        end
    end
    return DataFrame(rows)
end

simulation_results = run_simulation_grid()



simulation_summary = combine(
    groupby(simulation_results, [:method, :se_type, :variant, :heterogeneity, :n, :m]),
    :coef_mse_baseline => mean => :CoefMSE_baseline,
    :coef_mse_bayes => mean => :CoefMSE_Bayes,
    :coef_mse_global => mean => :CoefMSE_Global,
    :test_mse_baseline => mean => :TestMSE_baseline,
    :test_mse_bayes => mean => :TestMSE_Bayes,
    :test_mse_global => mean => :TestMSE_Global,
    :lambda_correlation =>
        (x -> all(ismissing, x) ? missing : mean(skipmissing(x))) =>
        :mean_lambda_correlation,
    :lambda_variance =>
        (x -> all(ismissing, x) ? missing : mean(skipmissing(x))) =>
        :mean_lambda_variance,
    nrow => :n_repetitions,
)
simulation_summary.ratio_coef_mse_mean =
    simulation_summary.CoefMSE_baseline ./ simulation_summary.CoefMSE_Bayes
simulation_summary.ratio_coef_mse_global =
    simulation_summary.CoefMSE_baseline ./ simulation_summary.CoefMSE_Global
simulation_summary.ratio_coef_mse_global_vs_subclass =
    simulation_summary.CoefMSE_Global ./ simulation_summary.CoefMSE_Bayes
simulation_summary.ratio_test_mse_mean =
    simulation_summary.TestMSE_baseline ./ simulation_summary.TestMSE_Bayes
simulation_summary.ratio_test_mse_global =
    simulation_summary.TestMSE_baseline ./ simulation_summary.TestMSE_Global
simulation_summary.ratio_test_mse_global_vs_subclass =
    simulation_summary.TestMSE_Global ./ simulation_summary.TestMSE_Bayes
heterogeneity_order = Dict("low" => 1, "moderate" => 2, "high" => 3)
variant_order = Dict(
    "limma moderated SE" => 1,
    "MatrixLM shrunk SE" => 2,
)
transform!(simulation_summary,
    :variant => ByRow(x -> variant_order[x]) => :_variant_order,
    :heterogeneity => ByRow(x -> heterogeneity_order[x]) => :_heterogeneity_order,
)
sort!(simulation_summary, [:_variant_order, :_heterogeneity_order, :n, :m])
select!(simulation_summary, Not([:_variant_order, :_heterogeneity_order]))
simulation_summary


table_dir = joinpath(RESULTS_ROOT, "tables")
mkpath(table_dir)
CSV.write(joinpath(table_dir, "simulation_primary_methods_all_reps$(suffix).csv"), simulation_results)
CSV.write(joinpath(table_dir, "simulation_primary_methods_summary$(suffix).csv"), simulation_summary)
println("Simulation Complete")
