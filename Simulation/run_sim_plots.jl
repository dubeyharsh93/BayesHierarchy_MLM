using Pkg
Pkg.activate(@__DIR__)
using CSV
using DataFrames
using Plots
using LaTeXStrings

1 <= length(ARGS) <= 2 || error("Usage: run_sim_plots.jl metabolite|subclass|corruption [repetitions]")
experiment = ARGS[1]
experiment in ("metabolite", "subclass", "corruption") || error("Unknown experiment")
default_repetitions = experiment == "subclass" ? 1000 : 100
repetitions = length(ARGS) == 2 ? parse(Int, ARGS[2]) : default_repetitions
repetitions > 0 || error("Repetitions must be positive.")
suffix = repetitions == default_repetitions ? "" : "_R$(repetitions)"
const FIGURE_ROOT = joinpath(@__DIR__, "results", "figures")
figure_dir = FIGURE_ROOT
mkpath(FIGURE_ROOT)
table_dir = joinpath(@__DIR__, "results", "tables")

if experiment == "metabolite"
    simulation_summary = CSV.read(joinpath(table_dir, "simulation_primary_methods_summary$(suffix).csv"), DataFrame)

    regime_colors = Dict("low" => :dodgerblue, "moderate" => :orangered,
                         "high" => :forestgreen)

    variant_specs = [
        (variant = "limma moderated SE", slug = "limma_moderated",
         ratio_label = "limma / Bayesian"),
        (variant = "MatrixLM shrunk SE", slug = "matrixlm_shrunk",
         ratio_label = "MatrixLM / Bayesian"),
    ]

    function make_ratio_plot(table, ratio_column, global_ratio_column;
                             variant, panel_title, ylabel, show_legend)
        rows_for_variant = subset(table, :variant => ByRow(==(variant)))
        @assert !isempty(rows_for_variant) "No results found for $variant"

        p = plot(
            xlabel = "Sample size (n)",
            ylabel = ylabel,
            title = panel_title,
            legend = show_legend ? :topright : false,
            titlefontsize = 14,
            guidefontsize = 11,
            tickfontsize = 9,
            legendfontsize = 8,
            margin = 5Plots.mm,
            linewidth = 2,
            markersize = 4,
            framestyle = :box,
            grid = false,
            dpi = 300,
        )

        for regime in ["low", "moderate", "high"]
            rows = subset(rows_for_variant,
                          :heterogeneity => ByRow(==(regime)))
            isempty(rows) && continue
            sort!(rows, :n)
            color = regime_colors[regime]

            plot!(p, rows.n, rows[!, ratio_column];
                  marker = :circle, color = color,
                  markercolor = color, markerstrokecolor = color,
                  linestyle = :solid,
                  label = "$(uppercasefirst(regime)) - subclass")

            plot!(p, rows.n, rows[!, global_ratio_column];
                  marker = :diamond, color = color,
                  markercolor = color, markerstrokecolor = color,
                  linestyle = :dash,
                  label = "$(uppercasefirst(regime)) - global")
        end

        hline!(p, [1.0]; color = :black, linestyle = :dash,
               linewidth = 1.5, label = "Equal performance")
        return p
    end

    for spec in variant_specs
        method_label = spec.slug == "limma_moderated" ? "limma" : "MatrixLM"

        p_est = make_ratio_plot(
            simulation_summary, :ratio_coef_mse_mean, :ratio_coef_mse_global;
            variant = spec.variant,
            panel_title = "Estimation",
            ylabel = "Estimation MSE Ratio\n($(spec.ratio_label))",
            show_legend = true,
        )

        p_pred = make_ratio_plot(
            simulation_summary, :ratio_test_mse_mean, :ratio_test_mse_global;
            variant = spec.variant,
            panel_title = "Prediction",
            ylabel = "Prediction MSE Ratio\n($(spec.ratio_label))",
            show_legend = false,
        )

        combined = plot(
            p_est, p_pred;
            layout = (1, 2),
            size = (1010, 460),
            plot_title = "Simulation MSE Ratios - $method_label",
            plot_titlefontsize = 17,
        )

        output_path = joinpath(figure_dir, "sim_est_pred_ratio_$(spec.slug)$(suffix).pdf")
        savefig(combined, output_path)
        println("Plot generated at: ", output_path)
    end

elseif experiment == "subclass"
    subclass_summary = CSV.read(joinpath(table_dir, "simulation_subclass_summary$(suffix).csv"), DataFrame)
    heterogeneity_labels = Dict(
        "low" => L"\mathrm{Low}\ (\tau_{\mathrm{total}} = 0.072)",
        "moderate" => L"\mathrm{Moderate}\ (\tau_{\mathrm{total}} = 0.144)",
        "high" => L"\mathrm{High}\ (\tau_{\mathrm{total}} = 0.288)",
    )
    function make_subclass_ratio_plot(summary_table, ratio_column; title, ratio_label)
        p = plot(
        xlabel = "Sample size (n)",
        ylabel = "Subclass-mean MSE ratio\n($ratio_label)",
        title = title,
        legend = :topright, size = (650, 500), #size = (650, 500),
        margin = 5Plots.mm,
        linewidth = 2.5, markersize = 6, framestyle = :box, grid = false, dpi = 300,
        )
        for regime in ["low", "moderate", "high"]
            rows = subset(summary_table, :heterogeneity => ByRow(==(regime)))
            isempty(rows) && continue
            sort!(rows, :n)
            plot!(p, rows.n, rows[!, ratio_column]; marker = :circle,
                  label = heterogeneity_labels[regime])
        end
        hline!(p, [1.0]; color = :black, linestyle = :dash,
               linewidth = 1.5, label = "Equal performance")
        return p
    end

    ratio_plot_limma = make_subclass_ratio_plot(
        subclass_summary, :ratio_limma_bayes_limma;
        title = "Simulation Subclass-mean - limma",
        ratio_label = "limma / Bayesian",
    )
    ratio_plot_matrixlm = make_subclass_ratio_plot(
        subclass_summary, :ratio_matrixlm_bayes_matrixlm;
        title = "Simulation Subclass-mean - MatrixLM",
        ratio_label = "MatrixLM / Bayesian",
    )
    mkpath(FIGURE_ROOT)
    limma_path = joinpath(FIGURE_ROOT, "sim_subclass_est_ratio_limma_moderated$(suffix).pdf")
    savefig(ratio_plot_limma, limma_path)
    println("Plot generated at: ", limma_path)
    matrixlm_path = joinpath(FIGURE_ROOT, "sim_subclass_est_ratio_matrixlm_shrunk$(suffix).pdf")
    savefig(ratio_plot_matrixlm, matrixlm_path)
    println("Plot generated at: ", matrixlm_path)


elseif experiment == "corruption"
    corruption_summary = CSV.read(joinpath(table_dir, "simulation_label_corruption_summary$(suffix).csv"), DataFrame)
    mkpath(FIGURE_ROOT)

    regime_colors = Dict(
        "low" => :dodgerblue,
        "moderate" => :orangered,
        "high" => :forestgreen,
    )

    function make_corruption_plot(summary_table, variant)
        table = subset(summary_table, :variant => ByRow(==(variant)))
        @assert !isempty(table) "No rows found for $variant"

        method_label = first(table.method) == "limma" ? "limma" : "MatrixLM"
        sample_sizes = sort(unique(table.n))
        panels = Plots.Plot[]

        for (panel_index, n) in enumerate(sample_sizes)
            panel = plot(
                xlabel = panel_index == 4 || panel_index == 5 || panel_index == 6 ?
                    "Changed labels (%)" : "",
                ylabel = panel_index == 1 || panel_index == 4 ?
                    "Estimation MSE Ratio\n($method_label/Bayesian)" : "",
                title = "n = $n",
                legend = false,
                titlefontsize = 17,
                guidefontsize = 16,
                tickfontsize = 12,
                linewidth = 3,
                markersize = 7,
                framestyle = :box,
                grid = false,
                dpi = 300,
                xlims = (-3, 103),
                xticks = 0:20:100,
                left_margin = 10Plots.mm,
                bottom_margin = 9Plots.mm,
                right_margin = 5Plots.mm,
                top_margin = 5Plots.mm,
            )

            for regime in ["low", "moderate", "high"]
                rows = subset(
                    table,
                    :n => ByRow(==(n)),
                    :heterogeneity => ByRow(==(regime)),
                )
                isempty(rows) && continue
                sort!(rows, :mean_realized_corruption)

                plot!(
                    panel,
                    100 .* rows.mean_realized_corruption,
                    rows.ratio_of_mean_mses;
                    marker = :circle,
                    color = regime_colors[regime],
                    markercolor = regime_colors[regime],
                    markerstrokecolor = regime_colors[regime],
                    linestyle = :solid,
                    label = "",
                )
                plot!(
                    panel,
                    100 .* rows.mean_realized_corruption,
                    rows.ratio_of_mean_mses_global;
                    marker = :diamond,
                    color = regime_colors[regime],
                    markercolor = regime_colors[regime],
                    markerstrokecolor = regime_colors[regime],
                    linestyle = :dash,
                    label = "",
                )
            end

            hline!(
                panel, [1.0];
                color = :black,
                linestyle = :dash,
                linewidth = 1.5,
                label = "",
            )
            push!(panels, panel)
        end

            legend_panel = plot(
            legend = :top,
            legend_columns = 2,
            legendfontsize = 14,
            framestyle = :none,
            showaxis = false,
            grid = false,
            xlims = (0, 1),
            ylims = (0, 1),
        )

        for regime in ["low", "moderate", "high"]
            color = regime_colors[regime]
            name = uppercasefirst(regime)

            plot!(legend_panel, [NaN], [NaN];
                  color,
                  markercolor = color,
                  markerstrokecolor = color,
                  marker = :circle, linestyle = :solid,
                  label = "$name - subclass")
            plot!(legend_panel, [NaN], [NaN];
                  color,
                  markercolor = color,
                  markerstrokecolor = color,
                  marker = :diamond, linestyle = :dash,
                  label = "$name - global")
        end

        plot!(legend_panel, [NaN], [NaN];
              color = :black, linestyle = :dash,
              label = "Equal performance")
        push!(panels, legend_panel)

        layout = @layout [a b c; d e f; g{0.22h}]
        return plot(
            panels...;
            layout,
            size = (1950, 1250),
            plot_title = "Simulation label corruption - $method_label",
            plot_titlefontsize = 26,
        )


    end

    corruption_plots = Dict{String, Plots.Plot}()
    for spec in [
        (variant = "limma moderated SE", slug = "limma_moderated"),
        (variant = "MatrixLM shrunk SE", slug = "matrixlm_shrunk"),
    ]
        p = make_corruption_plot(corruption_summary, spec.variant)
        corruption_plots[spec.variant] = p
        output_path = joinpath(FIGURE_ROOT, "sim_label_corruption_est_ratio_$(spec.slug)$(suffix).pdf")
        savefig(p, output_path)
        println("Plot generated at: ", output_path)
    end
end
