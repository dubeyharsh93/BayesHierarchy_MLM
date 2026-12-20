############################################################
# make_plots.jl
#
# Purpose:
#   Plot metabolite and biological-group Reference MSE Ratios.
############################################################

using DataFrames
using Plots

function make_copdgene_reference_plot(
    summary_table::DataFrame, method::String, output_path::String;
    myfont::String = "Helvetica",
)
    labels = Dict("Age" => "Age", "BMI" => "BMI", "Sex: Female" => "Sex")
    colors = Dict("Age" => :dodgerblue3, "BMI" => :orangered3,
                  "Sex: Female" => :forestgreen)
    method_label = method == "limma_moderated" ? "limma" : "MatrixLM"
    d_method = subset(summary_table, :method => ByRow(==(method)))
    @assert !isempty(d_method)
    @assert length(unique(d_method.grouping)) == 1
    grouping_label = only(unique(d_method.grouping))

    default(
        guidefontsize = 11, tickfontsize = 9, legendfontsize = 9,
        linewidth = 2.5, markersize = 6, framestyle = :box,
        grid = false, dpi = 300,
    )
    p = plot(
        xlabel = "Training sample size",
        ylabel = "Reference MSE Ratio\n($method_label/Bayesian)",
        title = "COPDGene Reference MSE Ratio - $method_label",
        legend = :topright,
        size = (800, 500), margin = 7Plots.mm,
        guidefont = font(11, myfont), tickfont = font(9, myfont),
    )
    for covariate in ["Age", "BMI", "Sex: Female"]
        d = subset(d_method, :covariate => ByRow(==(covariate)))
        @assert !isempty(d)
        sort!(d, :n_train)
        plot!(p, d.n_train, d.ratio_grouped;
              color = colors[covariate], marker = :circle,
              label = "$(labels[covariate]) - $grouping_label")
        plot!(p, d.n_train, d.ratio_global;
              color = colors[covariate], linestyle = :dash, marker = :diamond,
              label = "$(labels[covariate]) - global")
    end
    hline!(p, [1.0]; color = :black, linestyle = :dash,
           linewidth = 1.5, label = "Equal performance")
    savefig(p, output_path)
    return p
end

function make_group_mean_reference_plot(
    summary_table::DataFrame,
    pipeline::String,
    method_label::String,
    output_path::String;
    myfont::String = "Helvetica",
)
    display_names = Dict("Age" => "Age", "BMI" => "BMI", "Sex: Female" => "Sex")
    plot_colors = Dict("Age" => :dodgerblue3, "BMI" => :orangered3,
                       "Sex: Female" => :forestgreen)
    table = subset(summary_table, :pipeline => ByRow(==(pipeline)))
    @assert !isempty(table) "No results for $pipeline"
    grouping = only(unique(table.grouping))
    group_label = grouping == "subclass" ? "Subclass" : "Superclass"

    default(
        titlefontsize = 12, guidefontsize = 11, tickfontsize = 9,
        legendfontsize = 9, linewidth = 2.5, markersize = 6,
        framestyle = :box, grid = false, dpi = 300,
    )
    p = plot(
        xlabel = "Training sample size",
        ylabel = "$group_label-mean Reference MSE Ratio\n($method_label/Bayesian)",
        title = "COPDGene $group_label-mean RMR - $method_label",
        legend = :topright,
        size = (800, 500), margin = 7Plots.mm,
        guidefont = font(11, myfont), tickfont = font(9, myfont),
    )
    for covariate in ["Age", "BMI", "Sex: Female"]
        rows = subset(table, :covariate => ByRow(==(covariate)))
        @assert !isempty(rows) "No results for $covariate in $pipeline"
        sort!(rows, :n_train)
        plot!(p, rows.n_train, rows.ratio_of_mean_mses;
              color = plot_colors[covariate], marker = :circle,
              label = display_names[covariate])
    end
    hline!(p, [1.0]; color = :black, linestyle = :dash,
           linewidth = 1.5, label = "Equal performance")
    xlims!(p, minimum(table.n_train) - 10, maximum(table.n_train) + 10)
    savefig(p, output_path)
    return p
end
