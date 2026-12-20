using MatrixLM

function fit_matrixlm(X, Y, Z; shrink_variance::Bool = false, se_from_variance::Bool = true)
    data = RawData(Response(Y), Predictors(X, Z))
    fit = shrink_variance ?
        mlm(data, true; addXIntercept = false, addZIntercept = false) :
        mlm(data; addXIntercept = false, addZIntercept = false)
    coefficients = Matrix{Float64}(MatrixLM.coef(fit))
    standard_errors = se_from_variance ? sqrt.(Matrix{Float64}(fit.varB)) :
        abs.(coefficients ./ Matrix{Float64}(MatrixLM.t_stat(fit)))
    @assert all(x -> isfinite(x) && x > 0, standard_errors)
    return (; coefficients, standard_errors, shrinkage_factor = fit.lambda)
end
