############################################################
# fit_limma.jl
#
# Purpose:
#   Fit limma and extract moderated standard errors for PANSTEATITIS.
############################################################

using RCall

R"""
if (!requireNamespace("limma", quietly = TRUE)) {
    stop("R package 'limma' is missing. See PANSTEATITISstudy/README.md for installation.")
}
"""

function fit_limma(X::AbstractMatrix{<:Real}, Y::AbstractMatrix{<:Real})
    @assert size(X, 1) == size(Y, 1) "X and Y must contain the same subjects"
    @assert size(X, 1) > size(X, 2) "The design needs positive residual degrees of freedom"

    X_r = Matrix{Float64}(X)
    Y_r = Matrix{Float64}(Y)
    @rput X_r Y_r

    R"""
    fit_raw <- limma::lmFit(t(Y_r), design = X_r)
    fit_eb <- limma::eBayes(fit_raw)
    coef_out <- t(fit_eb$coefficients)
    se_mod_out <- t(sweep(fit_eb$stdev.unscaled, 1, sqrt(fit_eb$s2.post), `*`))
    """

    coefficients = rcopy(Matrix{Float64}, R"coef_out")
    se_moderated = rcopy(Matrix{Float64}, R"se_mod_out")
    expected_shape = (size(X, 2), size(Y, 2))
    @assert size(coefficients) == expected_shape
    @assert size(se_moderated) == expected_shape
    @assert all(isfinite, coefficients)
    @assert all(x -> isfinite(x) && x > 0, se_moderated)

    return (; coefficients, se_moderated)
end
