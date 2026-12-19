############################################################
# subsampling_analysis.jl
#
# Purpose:
#   Fixed-reference SAMS comparisons and reference MSE summaries.
############################################################

using DataFrames
using LinearAlgebra
using Random
using Statistics

function make_fixed_reference_splits(
    n_subjects::Int;
    reference_fraction::Float64 = 0.50,
    repetitions::Int = 100,
    seed::Int = 2026
)
    @assert 0.0 < reference_fraction < 1.0
    @assert repetitions > 0
    n_reference = round(Int, reference_fraction * n_subjects)
    @assert 0 < n_reference < n_subjects
    rng = MersenneTwister(seed)
    splits = NamedTuple[]

    for repetition in 1:repetitions
        permutation = randperm(rng, n_subjects)
        push!(splits, (
            repetition = repetition,
            reference_idx = permutation[1:n_reference],
            training_pool_idx = permutation[(n_reference + 1):end],
        ))
    end
    return splits
end

function fit_bayes_pair(coefficients, standard_errors, subclass_of_met, H;
                        seed::Int, settings)
    common = (
        mu0 = settings.mu0, s0 = settings.s0,
        halfcauchy_scale = settings.halfcauchy_scale,
        n_iter = settings.n_iter, burnin = settings.burnin,
        thin = settings.thin, keep_results = false,
    )
    B_grouped, _, _ = fit_bayes_all_covariates_one(
        coefficients, standard_errors, subclass_of_met, H;
        common..., seed0 = seed,
    )
    B_global, _, _ = fit_bayes_all_covariates_one(
        coefficients, standard_errors, ones(Int, size(coefficients, 2)), 1;
        common..., seed0 = seed + 1_000_000,
    )
    return (; B_grouped, B_global)
end

function add_reference_mses!(rows, method, outer_rep, training_rep, n_train,
                             n_reference, coef_names, B_train, B_grouped,
                             B_global, B_reference)
    @assert size(B_train) == size(B_grouped) == size(B_global) == size(B_reference)
    for k in eachindex(coef_names)
        reference = @view B_reference[k, :]
        raw = @view B_train[k, :]
        grouped = @view B_grouped[k, :]
        global_fit = @view B_global[k, :]
        @assert all(isfinite, reference) && all(isfinite, raw)
        @assert all(isfinite, grouped) && all(isfinite, global_fit)
        mse_raw = mean(abs2, raw .- reference)
        mse_grouped = mean(abs2, grouped .- reference)
        mse_global = mean(abs2, global_fit .- reference)
        push!(rows, (
            method = method, outer_repetition = outer_rep,
            training_repetition = training_rep, n_train = n_train,
            n_reference = n_reference, covariate_index = k,
            covariate = coef_names[k], mse_raw = mse_raw,
            mse_grouped = mse_grouped, mse_global = mse_global,
            ratio_grouped = mse_raw / mse_grouped,
            ratio_global = mse_raw / mse_global,
            error_reduction_grouped = 100 * (1 - mse_grouped / mse_raw),
            error_reduction_global = 100 * (1 - mse_global / mse_raw),
        ))
    end
end

function run_fixed_reference_comparison(
    outer_splits, X, Y, coef_names, subclass_of_met, H;
    train_sizes, n_training_repetitions, training_seed,
    gibbs_seed, settings, shrink_variance::Bool
)
    rows = NamedTuple[]
    Z = Matrix{Float64}(I, size(Y, 2), size(Y, 2))
    @assert n_training_repetitions > 0
    for outer in outer_splits
        println("Outer reference split $(outer.repetition)/$(length(outer_splits))")
        ref_idx = outer.reference_idx
        X_ref, Y_ref = X[ref_idx, :], Y[ref_idx, :]
        limma_ref = fit_limma(X_ref, Y_ref).coefficients
        matrixlm_ref = fit_sams_matrixlm(
            X_ref, Y_ref, Z; shrink_variance = shrink_variance,
        ).coef

        rng = MersenneTwister(training_seed + outer.repetition)
        for n_train in train_sizes, training_rep in 1:n_training_repetitions
            # Fresh random draw per size; samples are not nested.
            train_idx = shuffle(rng, outer.training_pool_idx)[1:n_train]
            X_train, Y_train = X[train_idx, :], Y[train_idx, :]
            seed = gibbs_seed + 100_000 * outer.repetition +
                   1_000 * n_train + 10 * training_rep

            limma_train = fit_limma(X_train, Y_train)
            limma_bayes = fit_bayes_pair(
                limma_train.coefficients, limma_train.se_moderated,
                subclass_of_met, H; seed = seed, settings = settings,
            )
            add_reference_mses!(
                rows, "limma_moderated", outer.repetition, training_rep,
                n_train, length(ref_idx), coef_names,
                limma_train.coefficients, limma_bayes.B_grouped,
                limma_bayes.B_global, limma_ref,
            )

            matrixlm_train = fit_sams_matrixlm(
                X_train, Y_train, Z; shrink_variance = shrink_variance,
            )
            matrixlm_bayes = fit_bayes_pair(
                matrixlm_train.coef, matrixlm_train.se,
                subclass_of_met, H; seed = seed + 2_000_000,
                settings = settings,
            )
            add_reference_mses!(
                rows, "matrixlm_shrunk", outer.repetition, training_rep,
                n_train, length(ref_idx), coef_names,
                matrixlm_train.coef, matrixlm_bayes.B_grouped,
                matrixlm_bayes.B_global, matrixlm_ref,
            )
        end
    end
    return DataFrame(rows)
end

function summarize_reference_mses(repetition_metrics::DataFrame)
    summary = combine(
        groupby(repetition_metrics,
                [:method, :covariate_index, :covariate, :n_train, :n_reference]),
        :mse_raw => mean => :mean_mse_raw,
        :mse_grouped => mean => :mean_mse_grouped,
        :mse_global => mean => :mean_mse_global,
        nrow => :n_fits,
    )
    summary.ratio_grouped = summary.mean_mse_raw ./ summary.mean_mse_grouped
    summary.ratio_global = summary.mean_mse_raw ./ summary.mean_mse_global
    summary.error_reduction_grouped =
        100 .* (1 .- summary.mean_mse_grouped ./ summary.mean_mse_raw)
    summary.error_reduction_global =
        100 .* (1 .- summary.mean_mse_global ./ summary.mean_mse_raw)
    sort!(summary, [:method, :covariate_index, :n_train])
    return summary
end
