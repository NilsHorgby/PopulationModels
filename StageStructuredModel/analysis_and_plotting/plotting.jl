using Distributions
using DataFrames
using LambdaFn
using JLD2
using CSV
using Plots
using StatsBase
using Measures
using LaTeXStrings


include("../analysis_and_plotting/PlottingBackend.jl")
using .PlottingBackend

cd("/home/gadus/programing-projects/julia-projects/ComplexModel")
dir = "results/dominance_seasonally_varying/"

files = readdir(dir) |> @λ filter((@λ endswith.(_, r"jld2")), _)
fig_file_type = "png"
vp = 0.5


fitted_params = let
    df = CSV.read(
        "/home/gadus/programing-projects/julia-projects/ComplexModel/results/fitted_data/fitted_binom_allele_freqs_all_clines.csv",
        DataFrame,
    )

    df.dh = df.has - df.haw
    df.h_bar = (df.has .+ df.haw) ./ 2

    groupby(df, [:s, :T, :h_bar, :dh]) |> @λ combine(
        _,
        :Centre => mean,
        :Width_adjusted => mean => :Width_mean,
        :crab_side_frequency => mean => :crab_end_frequency,
    ) |> @λ filter((row->row.s == 0.2), _)
end
fitted_params.crab_end_frequency .= NaN

#note that the "let" keyword creates a local scope and is used to avoid errors and generally make it clear where each variable is used
let
    stage = "adults"
    type = "freq"
    vsa = 2
    s = 0.2

    mask =
        PlottingBackend.match_args_from_filename.(files) |>
        @λ hcat(_...) |> x->(x[4, :] + x[5, :]) ./ 2 |> @λ (x -> x in [-0.5, 0.25, 1.0]).(_)
    #=
        p1 = PlottingBackend.plot_grid_of_clines_and_confs(
            dir, files[mask], stage, type, s, 0.5, vsa;
            title="",
            label1=(stage == "s2s3" ? "Summer Stage 2" : "Summer"),
            label2=(stage == "s2s3" ? "Winter Stage 3" : "Winter"),
            xlabel="Spatial Position",
            ylabel_mean="A",
            ylabel_conf="B",
            #yticks_mean = :auto,
            xlims=(140.5, 160.5),
            xticks=(140.5:5:160.5, collect(140.5:5:160.5) .- 150.5),
            ylims_mean=:const,
            ylims_conf=(0, 0.235),
            yticks_conf=[0, 0.1, 0.2],
            n_ticks_conf=3,
            size=(1400, 1000),
            legend_pos=(1, 1),
            line_width=2
        )
        p2 = PlottingBackend.plot_grid_of_clines_and_confs(
            dir, files[mask], stage, type, s, 0.5, vsa;
            title="",
            label1=(stage == "s2s3" ? "Summer Stage 2" : "Summer"),
            label2=(stage == "s2s3" ? "Winter Stage 3" : "Winter"),
            xlabel="Spatial Position",
            ylabel_mean="A",
            ylabel_conf="B",
            #yticks_mean = :auto,
            xlims=(1, 300),
            xticks=(0.5:50:300.5, collect(0.5:50:300.5) .- 150.5),
            ylims_mean=:const,
            ylims_conf=(0, 0.235),
            yticks_conf=[0, 0.1, 0.2],
            n_ticks_conf=3,
            size=(1400, 1000),
            legend_pos=(1, 1),
            add_points=false,
            line_width=2
        )
    =#
    p3 = PlottingBackend.plot_grid_of_clines(
        dir,
        files[mask],
        stage,
        type,
        s,
        0.5,
        vsa;
        fitted_params = fitted_params,
        label1 = (stage == "s2s3" ? "Summer Stage 2" : "Summer"),
        label2 = (stage == "s2s3" ? "Winter Stage 3" : "Winter"),
        xlabel = "Spatial Position",
        ylabel = "Allele Frequency",
        ylims = (0, 1.02),
        yticks = 0:0.25:1,
        xlims = (140.5, 160.5),
        xticks = (140.5:5:160.5, collect(140.5:5:160.5) .- 150.5),
        legendfontsize = 8,
        legend_pos_within_subplots = (0.1, 0.91),
        line_width = 2,
        invert = false,
        do_width_shading = false,
    )


    p4 = PlottingBackend.plot_grid_of_clines(
        dir,
        files[mask],
        stage,
        type,
        s,
        0.5,
        vsa;
        fitted_params = fitted_params,
        label1 = (stage == "s2s3" ? "Summer Stage 2" : "Summer"),
        label2 = (stage == "s2s3" ? "Winter Stage 3" : "Winter"),
        xlabel = "Spatial Position",
        ylabel = "Allele Frequency",
        ylims = (0, 1.02),
        yticks = 0:0.25:1,
        xlims = (1, 300),
        xticks = (0.5:50:300.5, collect(0.5:50:300.5) .- 150.5),
        legendfontsize = 8,
        legend_pos_within_subplots = (0.1, 0.91),
        line_width = 2,
        add_points = false,
        plot_center = false,
        do_width_shading = false,
        invert = false,
        dpi = 600,
    )
    p4 = plot(p4, dpi = 1000)

    #savefig(p1, "figures/whole_clines/clines_and_confs_$(type=="freq" ? "allele_freqs" : "pop_sizes")_stage_$(stage)_s_$(s)_vp_$(vp)_vsa_$(vsa).$fig_file_type")
    #savefig(p2, "figures/whole_clines/clines_and_confs_zoomed_out_$(type=="freq" ? "allele_freqs" : "pop_sizes")_stage_$(stage)_s_$(s)_vp_$(vp)_vsa_$(vsa).$fig_file_type")
    savefig(
        p3,
        "figures/whole_clines/clines_$(type=="freq" ? "allele_freqs" : "pop_sizes")_stage_$(stage)_s_$(s)_vp_$(vp)_vsa_$(vsa).$fig_file_type",
    )
    savefig(
        p4,
        "figures/whole_clines/clines_zoomed_out_$(type=="freq" ? "allele_freqs" : "pop_sizes")_stage_$(stage)_s_$(s)_vp_$(vp)_vsa_$(vsa)_highres.$fig_file_type",
    )
end

let
    stage = "adults"
    type = "pop"
    s = 0.2
    vsa = 2

    mask =
        PlottingBackend.match_args_from_filename.(files) |>
        @λ hcat(_...) |> x->(x[4, :] + x[5, :]) ./ 2 |> @λ (x -> x in [-0.5, 0.25, 1.0]).(_)

    p3 = PlottingBackend.plot_grid_of_clines(
        dir,
        files[mask],
        stage,
        type,
        s,
        0.5,
        vsa;
        fitted_params = fitted_params,
        label1 = (stage == "s2s3" ? "Summer Stage 2" : "Summer"),
        label2 = (stage == "s2s3" ? "Winter Stage 3" : "Winter"),
        xlabel = "Spatial Position",
        ylabel = "Allele Frequency",
        ylims = (60, 202),
        yticks = 50:25:200,
        xlims = (140.5, 160.5),
        xticks = (140.5:5:160.5, collect(140.5:5:160.5) .- 150.5),
        legendfontsize = 8,
        legend_pos_within_subplots = (0.1, 0.21),
        line_width = 2,
        do_width_shading = false,
        invert = false,
    )

    p4 = PlottingBackend.plot_grid_of_clines(
        dir,
        files[mask],
        stage,
        type,
        s,
        0.5,
        vsa;
        label1 = (stage == "s2s3" ? "Summer Stage 2" : "Summer"),
        label2 = (stage == "s2s3" ? "Winter Stage 3" : "Winter"),
        xlabel = "Spatial Position",
        ylabel = "Allele Frequency",
        ylims = (60, 210),
        yticks = 50:25:200,
        xlims = (1, 300),
        xticks = (0.5:50:300.5, collect(0.5:50:300.5) .- 150.5),
        legendfontsize = 8,
        legend_pos_within_subplots = (0.1, 0.17),
        line_width = 2,
        add_points = false,
        plot_center = false,
        do_width_shading = false,
        invert = false,
    )


    savefig(
        p3,
        "figures/whole_clines/clines_$(type=="freq" ? "allele_freqs" : "pop_sizes")_stage_$(stage)_s_$(s)_vp_$(vp)_vsa_$(vsa).$fig_file_type",
    )
    savefig(
        p4,
        "figures/whole_clines/clines_zoomed_out_$(type=="freq" ? "allele_freqs" : "pop_sizes")_stage_$(stage)_s_$(s)_vp_$(vp)_vsa_$(vsa).$fig_file_type",
    )
end


let
    stage = "adults"
    type = "freq"
    vsa = 2
    s = 0.2

    mask =
        PlottingBackend.match_args_from_filename.(files) |>
        @λ hcat(_...) |> x->(x[4, :] + x[5, :]) ./ 2 |> @λ (x -> x in [-1.0, 0.0, 1.0]).(_)

    p3 = PlottingBackend.plot_grid_of_clines(
        dir,
        files[mask],
        stage,
        type,
        s,
        0.5,
        vsa;
        fitted_params = fitted_params,
        label1 = (stage == "s2s3" ? "Summer Stage 2" : "Summer"),
        label2 = (stage == "s2s3" ? "Winter Stage 3" : "Winter"),
        xlabel = "Spatial Position",
        ylabel = "Allele Frequency",
        ylims = (0, 1.02),
        yticks = 0:0.25:1,
        xlims = (140.5, 160.5),
        xticks = (140.5:5:160.5, collect(140.5:5:160.5) .- 150.5),
        legendfontsize = 8,
        legend_pos_within_subplots = (0.1, 0.91),
        line_width = 2,
        invert = false,
    )

    p4 = PlottingBackend.plot_grid_of_clines(
        dir,
        files[mask],
        stage,
        type,
        s,
        0.5,
        vsa;
        fitted_params = fitted_params,
        label1 = (stage == "s2s3" ? "Summer Stage 2" : "Summer"),
        label2 = (stage == "s2s3" ? "Winter Stage 3" : "Winter"),
        xlabel = "Spatial Position",
        ylabel = "Allele Frequency",
        ylims = (0, 1.02),
        yticks = 0:0.25:1,
        xlims = (1, 300),
        xticks = (0.5:50:300.5, collect(0.5:50:300.5) .- 150.5),
        legendfontsize = 8,
        legend_pos_within_subplots = (0.1, 0.91),
        line_width = 2,
        add_points = false,
        plot_center = false,
        do_width_shading = false,
        invert = false,
    )

    savefig(
        p3,
        "figures/whole_clines/clines_alt_$(type=="freq" ? "allele_freqs" : "pop_sizes")_stage_$(stage)_s_$(s)_vp_$(vp)_vsa_$(vsa).$fig_file_type",
    )
    savefig(
        p4,
        "figures/whole_clines/clines_alt_zoomed_out_$(type=="freq" ? "allele_freqs" : "pop_sizes")_stage_$(stage)_s_$(s)_vp_$(vp)_vsa_$(vsa).$fig_file_type",
    )
end
let
    stage = "adults"
    type = "pop"
    s = 0.2
    vsa = 2

    mask =
        PlottingBackend.match_args_from_filename.(files) |>
        @λ hcat(_...) |> x->(x[4, :] + x[5, :]) ./ 2 |> @λ (x -> x in [-1.0, 0.0, 1.0]).(_)

    p3 = PlottingBackend.plot_grid_of_clines(
        dir,
        files[mask],
        stage,
        type,
        s,
        0.5,
        vsa;
        fitted_params = fitted_params,
        label1 = (stage == "s2s3" ? "Summer Stage 2" : "Summer"),
        label2 = (stage == "s2s3" ? "Winter Stage 3" : "Winter"),
        xlabel = "Spatial Position",
        ylabel = "Allele Frequency",
        ylims = (60, 202),
        yticks = 50:25:200,
        xlims = (140.5, 160.5),
        xticks = (140.5:5:160.5, collect(140.5:5:160.5) .- 150.5),
        legendfontsize = 8,
        legend_pos_within_subplots = (0.1, 0.21),
        line_width = 2,
        do_width_shading = false,
        invert = false,
    )

    p4 = PlottingBackend.plot_grid_of_clines(
        dir,
        files[mask],
        stage,
        type,
        s,
        0.5,
        vsa;
        fitted_params = fitted_params,
        label1 = (stage == "s2s3" ? "Summer Stage 2" : "Summer"),
        label2 = (stage == "s2s3" ? "Winter Stage 3" : "Winter"),
        xlabel = "Spatial Position",
        ylabel = "Allele Frequency",
        ylims = (60, 210),
        yticks = 50:25:200,
        xlims = (1, 300),
        xticks = (0.5:50:300.5, collect(0.5:50:300.5) .- 150.5),
        legendfontsize = 8,
        legend_pos_within_subplots = (0.1, 0.17),
        line_width = 2,
        add_points = false,
        plot_center = false,
        do_width_shading = false,
        invert = false,
    )

    savefig(
        p3,
        "figures/whole_clines/clines_alt_$(type=="freq" ? "allele_freqs" : "pop_sizes")_stage_$(stage)_s_$(s)_vp_$(vp)_vsa_$(vsa).$fig_file_type",
    )
    savefig(
        p4,
        "figures/whole_clines/clines_alt_zoomed_out_$(type=="freq" ? "allele_freqs" : "pop_sizes")_stage_$(stage)_s_$(s)_vp_$(vp)_vsa_$(vsa).$fig_file_type",
    )
end
