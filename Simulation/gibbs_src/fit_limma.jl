using RCall

function fit_limma(X::AbstractMatrix{<:Real},
                   Y::AbstractMatrix{<:Real})
    @assert size(X, 1) == size(Y, 1) "X and Y must contain the same subjects"
    @assert size(X, 1) > size(X, 2) "The design needs positive residual degrees of freedom"

    X_r = Matrix{Float64}(X)
    Y_r = Matrix{Float64}(Y)
    @rput X_r Y_r
    R"""
    fit_raw <- limma::lmFit(t(Y_r), design = X_r)
    fit_eb <- limma::eBayes(fit_raw)
    coef_out <- t(fit_eb$coefficients)
    se_moderated_out <- t(fit_eb$stdev.unscaled * sqrt(fit_eb$s2.post))
    """

    coefficients = rcopy(Matrix{Float64}, R"coef_out")
    standard_errors = rcopy(Matrix{Float64}, R"se_moderated_out")
    @assert size(coefficients) == (size(X, 2), size(Y, 2))
    @assert size(standard_errors) == size(coefficients)
    @assert all(isfinite, coefficients)
    @assert all(x -> isfinite(x) && x > 0, standard_errors)
    return (; coefficients, standard_errors)
end
