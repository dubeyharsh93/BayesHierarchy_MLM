############################################################
# fit_matrixlm.jl
#
# Purpose:
#   Fit MatrixLM for COPDGene using X, Y, Z.
#
# Input:
#   X : individual-level predictor matrix
#   Y : metabolite response matrix
#   Z : metabolite feature matrix, identity for one-level model
#
# Output:
#   MatrixLM fit, coefficients, t-statistics, standard errors
############################################################

using MatrixLM
using LinearAlgebra
using Statistics

function fit_copdgene_matrixlm(X, Y, Z; shrink_variance::Bool = true)
    fit = mlm(
        RawData(Response(Y), Predictors(X, Z)),
        shrink_variance;
        addXIntercept = false,
        addZIntercept = false
    )

    coef = MatrixLM.coef(fit)
    tstat = MatrixLM.t_stat(fit)
    se = abs.(coef ./ tstat)
    @assert size(coef) == size(se)
    @assert all(isfinite, coef)
    @assert all(x -> isfinite(x) && x > 0, se)

    return (
        fit = fit,
        coef = coef,
        tstat = tstat,
        se = se
    )
end
