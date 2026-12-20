############################################################
# group_mean_analysis.jl
#
# Purpose:
#   Compare group means from metabolite superclasses with  
#   posterior beta means for the COPDgene data.
############################################################

using DataFrames
using LinearAlgebra
using Statistics

function group_average(B_metabolite::AbstractMatrix, Z_sub::AbstractMatrix)
    subclass_sizes = vec(sum(Z_sub; dims = 1))
    @assert all(>(0), subclass_sizes)
    return Matrix{Float64}(B_metabolite) * Matrix{Float64}(Z_sub) *
           Diagonal(1.0 ./ subclass_sizes)
end

function fit_group_references(obj, group, reference_idx)
    X_reference = obj.X[reference_idx, :]
    Y_reference = obj.Y[reference_idx, :]
    matrixlm_reference = fit_copdgene_matrixlm(
        X_reference, Y_reference, group.Z;
        shrink_variance = MATRIXLM_SHRINK_VARIANCE,
    ).coef
    limma_reference = group_average(
        fit_limma(X_reference, Y_reference).coefficients,
        group.Z,
    )
    return (; matrixlm_reference, limma_reference)
end

function run_one_group_training(train_idx, obj, group, references; gibbs_seed::Int)
    X_train = obj.X[train_idx, :]
    Y_train = obj.Y[train_idx, :]

    matrixlm_train = fit_copdgene_matrixlm(
        X_train, Y_train, obj.Z;
        shrink_variance = MATRIXLM_SHRINK_VARIANCE,
    )
    matrixlm_group_train = fit_copdgene_matrixlm(
        X_train, Y_train, group.Z;
        shrink_variance = MATRIXLM_SHRINK_VARIANCE,
    ).coef
    limma_train = fit_limma(X_train, Y_train)
    limma_group_train = group_average(limma_train.coefficients, group.Z)

    _, _, Beta_bayes_matrixlm, _, _ = fit_bayes_all_covariates_one(
        matrixlm_train.coef, matrixlm_train.se,
        group.labels, group.H;
        BAYES_SETTINGS..., seed0 = gibbs_seed, keep_results = false,
        return_subclass_summaries = true,
    )
    _, _, Beta_bayes_limma, _, _ = fit_bayes_all_covariates_one(
        limma_train.coefficients, limma_train.se_moderated,
        group.labels, group.H;
        BAYES_SETTINGS..., seed0 = gibbs_seed, keep_results = false,
        return_subclass_summaries = true,
    )

    rows = NamedTuple[]
    for covariate in COVARIATES_OF_INTEREST
        k = only(findall(==(covariate), obj.coef_names))
        for values in [
            (pipeline = "MatrixLM shrunk SE",
             baseline = vec(matrixlm_group_train[k, :]),
             reference = vec(references.matrixlm_reference[k, :]),
             bayes = vec(Beta_bayes_matrixlm[k, :])),
            (pipeline = "limma moderated SE",
             baseline = vec(limma_group_train[k, :]),
             reference = vec(references.limma_reference[k, :]),
             bayes = vec(Beta_bayes_limma[k, :])),
        ]
            push!(rows, (
                grouping = String(GROUPING), pipeline = values.pipeline,
                covariate = covariate,
                mse_baseline = mean(abs2, values.baseline .- values.reference),
                mse_bayes = mean(abs2, values.bayes .- values.reference),
            ))
        end
    end
    return rows
end
