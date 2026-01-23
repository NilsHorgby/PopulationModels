include("PlottingBackendFitted.jl")
using .Backend
using CSV,DataFrames, HypothesisTests, Plots, Measures, LambdaFn
using LaTeXStrings
cd("results/fitted_data/")
plot_file_type = "png" # the type of file to save the plots as
#note that the "let" keyword creates a local scope and is used to avoid errors and generally make it clear where each variable is used
#=
let
    dfs = [
        CSV.read("fitted_binom_sparse_sampling_2_df_all_clines.csv", DataFrame),
        CSV.read("fitted_binom_sparse_sampling_5_df_all_clines.csv", DataFrame),
        CSV.read("fitted_binom_sparse_sampling_10_df_all_clines.csv", DataFrame),
        CSV.read("fitted_binom_sparse_sampling_20_df_all_clines.csv", DataFrame),
        CSV.read("fitted_binom_allele_freqs_all_clines.csv", DataFrame)
    ]
    for df in dfs
        df.Centre = df.Centre .- 150.5
    end
    
    file_suffixes = [
        "binom_sampling_2",
        "binom_sampling_5",
        "binom_sampling_10",
        "binom_sampling_20",
        "binom_sampling_all"
    ]

    for (df, file_suffix) in zip(dfs, file_suffixes)
        Backend.plot_binom_fitted_data(df, file_suffix, [0.,2.,4.], [-.5, .25, 1.])
    end
    for (df, file_suffix) in zip(dfs, file_suffixes)
        Backend.plot_binom_fitted_data(df, file_suffix*"alt", [0.,2.,4.], [-1., 0., 1.])
    end
    for (df, file_suffix) in zip(dfs, file_suffixes)
        Backend.plot_binom_fitted_data(df, file_suffix*"all", :all, :all)
    end
end
=#
let
    df = CSV.read("fitted_binom_allele_freqs_all_clines.csv", DataFrame)
    df.dh = abs.(df.has .- df.haw)
    df.h_bar = (df.has .+ df.haw) ./ 2
    sig_df = Backend.test_seasonal_diffs(
        df, :Centre; test = HypothesisTests.OneSampleTTest
    )
    gdf_winter = groupby(df, :T)[1] |> @λ sort(_, [:dh, :h_bar])
    gdf_summer = groupby(df, :T)[2] |> @λ sort(_, [:dh, :h_bar])
    gdf_winter.Centre_diff = gdf_summer.Centre .- gdf_winter.Centre
    gdf_winter.Width_adjusted_diff = gdf_summer.Width_adjusted .- gdf_winter.Width_adjusted
    diff_df = gdf_winter[!,[:dh, :h_bar, :Centre_diff, :Width_adjusted_diff]]

    function f(dh)
        sub_df = diff_df |> @λ filter((row -> row.dh == dh), _)
        h_bars = reverse(unique(sub_df.h_bar))
        ordinal_h_bar = (x -> Dict(
            h_bars[i] => i for i in eachindex(unique(sub_df.h_bar))
            )[x]
        ).(sub_df.h_bar)
        bp = boxplot(
            ordinal_h_bar, 
            sub_df.Centre_diff,
            xticks = (1:5, unique(sub_df.h_bar)),
            label = ""
        )
        xlims_ = xlims()
        bp = plot([-1,6], [0,0], 
            xlims = xlims(bp), 
            label = "",
            line = (2, :dash),
            color = :black)
        boxplot!(
            ordinal_h_bar, 
            sub_df.Centre_diff,
            xticks = (1:5, h_bars),
            label = "",
            color = :Bisque,
            xlabel = (dh == 4 ? L"\bar{h}" : ""),
            ylabel = (dh == 2 ? "Change in Centre" : "")
        )
        for (i,h_bar ) in enumerate(h_bars)
            sig = filter((row -> (row.h_bar == h_bar) && (row.dh == dh)), sig_df).p[1]
            println(sig)
            if sig < 0.01
                annotate!(i, 0.7, "**")
            elseif sig < 0.05
                annotate!(i, 0.7, "*")
            end
        end
        plot!(twinx(), 
            yticks = Vector{Float64}(), 
            ylabel = L"Δh = %$dh", 
            ylabelfontsize = 25)
        
        bp
    end


    p = plot([f(dh) for dh in [0.,2.,4.]]..., 
        ylims = (-.7, .8),
        layout = (3,1), 
        size = (1000sqrt(2), 1000),
        xlabelfontsize = 30, 
        ylabelfontsize = 20,
        right_margin = 10mm,
        left_margin = 10mm) 
    dir = "figures/binom_fitted_data/box_plots/"
    savefig(
        joinpath(dir, "change_in_center.$plot_file_type")
    )
    p
end

let
    df = CSV.read("fitted_binom_allele_freqs_all_clines.csv", DataFrame)
    df.dh = abs.(df.has .- df.haw)
    df.h_bar = (df.has .+ df.haw) ./ 2
    sig_df = Backend.test_seasonal_diffs(
        df, :Width_adjusted; test = HypothesisTests.OneSampleTTest
    )
    gdf_winter = groupby(df, :T)[1] |> @λ sort(_, [:dh, :h_bar])
    gdf_summer = groupby(df, :T)[2] |> @λ sort(_, [:dh, :h_bar])
    gdf_winter.Centre_diff = gdf_summer.Centre .- gdf_winter.Centre
    gdf_winter.Width_adjusted_diff = gdf_summer.Width_adjusted .- gdf_winter.Width_adjusted
    diff_df = gdf_winter[!,[:dh, :h_bar, :Centre_diff, :Width_adjusted_diff]]

    function f(dh)
        sub_df = diff_df |> @λ filter((row -> row.dh == dh), _)

        ordinal_h_bar = (x -> Dict(
            reverse(unique(sub_df.h_bar))[i] => i for i in eachindex(unique(sub_df.h_bar)) 
            )[x]
        ).(sub_df.h_bar)
        bp = boxplot(
            ordinal_h_bar, 
            sub_df.Width_adjusted_diff,
            xticks = (1:5, unique(sub_df.h_bar)),
            label = ""
        )
        xlims_ = xlims()
        bp = plot([-1,6], [0,0], 
            xlims = xlims(bp), 
            label = "",
            line = (2, :dash),
            color = :black)
        boxplot!(
            ordinal_h_bar, 
            sub_df.Width_adjusted_diff,
            xticks = (1:5, reverse(unique(sub_df.h_bar))),
            label = "",
            color = :Bisque,
            xlabel = (dh == 4 ? L"\bar{h}" : ""),
            ylabel = (dh == 2 ? "Change in Width" : "")
        )
        for (i,h_bar ) in enumerate(reverse(unique(sub_df.h_bar)))
            sig = filter((row -> (row.h_bar == h_bar) && (row.dh == dh)), sig_df).p[1]
            println(sig)
            if sig < 0.01
                annotate!(i, 2.05, "**")
            elseif sig < 0.05
                annotate!(i, 2.05, "*")
            end
        end
        plot!(twinx(), 
            yticks = Vector{Float64}(), 
            ylabel = L"Δh = %$dh", 
            ylabelfontsize = 25)
        
        bp
    end

    p = plot([f(dh) for dh in [0.,2.,4.]]..., 
        ylims = (-.7, 2),
        layout = (3,1), 
        size = (1000sqrt(2), 1000),
        xlabelfontsize = 30, 
        ylabelfontsize = 20,
        right_margin = 10mm,
        left_margin = 10mm) 
    dir = "figures/binom_fitted_data/box_plots/"
    savefig(
        p,
        joinpath(dir, "change_in_width.$plot_file_type")
    )
    p
end

let
    dir = "figures/binom_fitted_data/box_plots/"
    for group_func in [:mean, :diff], 
        (h_bar_subset, dh_subset) in [([-.5, 0.25, 1.], [0., 2., 4.]), ([-1, 0., 1.], [0., 2., 4.])]
        Backend.plot_compare_samplings(
            .2, :Width_adjusted, group_func, h_bar_subset, dh_subset; 
            ylabel = ((group_func == :mean) ? "Mean Width Between Seasons" : "Change in Width Between Seasons"),
            ylabelfontsize = 20,
            xlabelfontsize = 15
        )

        savefig(joinpath(
            dir,
            "$(group_func)_width_between_seasons_s_.2_all_sampling_densities$(h_bar_subset == [-1., 0., 1.] ? "_alt" : "").$plot_file_type"
        ))

    end

    for group_func in [:mean, :diff], 
        (h_bar_subset, dh_subset) in [([-.5, 0.25, 1.], [0., 2., 4.]), ([-1, 0., 1.], [0., 2., 4.])]
        Backend.plot_compare_samplings(
            .2, :Centre, group_func, h_bar_subset, dh_subset; 
            ylabel = ((group_func == :mean) ? "Mean Centre Between Seasons" : "Change in Centre Between Seasons"),
            ylabelfontsize = 20,
            xlabelfontsize = 15
        )
        savefig(
            joinpath(
                dir,
                "$(group_func)_centre_between_seasons_s_.2_all_sampling_densities$(h_bar_subset == [-1., 0., 1.] ? "_alt" : "").$plot_file_type"
            )
        )

    end
    for group_func in [:mean, :diff], 
        (h_bar_subset, dh_subset) in [([-.5, 0.25, 1.], [0., 2., 4.]), ([-1, 0., 1.], [0., 2., 4.])]
        Backend.plot_compare_samplings(
            .2, :crab_side_frequency, group_func, h_bar_subset, dh_subset; 
            ylabel = ((group_func == :mean) ? "Mean Left Side Freq.\nBetween Seasons" : "Change in Left Side Freq.\n Between Seasons"),
            ylabelfontsize = 20,
            xlabelfontsize = 15,
        )
        savefig(
            joinpath(
                dir,
                "$(group_func)_crab_freq_between_seasons_s_.2_all_sampling_densities$(h_bar_subset == [-1., 0., 1.] ? "_alt" : "").$plot_file_type"
            )
        )

    end
end

let 
    df = CSV.read("fitted_binom_allele_freqs_all_clines.csv", DataFrame)
    df.dh = abs.(df.has .- df.haw)
    df.h_bar = (df.has .+ df.haw) ./ 2
    sig_df = Backend.test_seasonal_diffs(
        df, :Width_adjusted; test = HypothesisTests.OneSampleTTest
    )
    dir = "figures/binom_fitted_data/statistics/"
    CSV.write(
        joinpath(dir, "significance_df_seasonal_diffrences_width_s_0.2_all_params.csv"), 
        sig_df
    )

    p1 = let df = df[df.dh .== 0., :]
        p = Backend.plot_boxplots(
            df, :Width_adjusted; 
            col_label = "",#"Cline Width",
            sig_df = sig_df,
            sig_line_height = 12,
            sig_text_height = 12.5
        )
        plot!(twinx(), yticks = Vector{Float64}(), ylabel = L"Δh = 0")
        xticks!(p, .5:4.5, repeat([""], length(.5:4.5)))
    end

    p2 = let df = df[df.dh .== 2., :]
        p = Backend.plot_boxplots(
            df, :Width_adjusted; 
            col_label = "Cline Width (est.)",
            sig_df = sig_df,
            do_legend = false,
            sig_line_height = 12,
            sig_text_height = 12.5
        )
        plot!(twinx(), yticks = Vector{Float64}(), ylabel = L"Δh = 2")
        title!(p, "")
        xticks!(p, .5:4.5, repeat([""], length(.5:4.5)))
    end


    p3 = let df = df[df.dh .== 4., :]
        p = Backend.plot_boxplots(
            df, :Width_adjusted; 
            col_label = "",# "Cline Width",
            sig_df = sig_df,
            do_legend = false,
            sig_line_height = 12,
            sig_text_height = 12.5
        )
        plot!(twinx(), yticks = Vector{Float64}(), ylabel = L"Δh = 4")
        title!(p, "")
        xticks!(p, .5:4.5, string.(unique(df.h_bar)))
        xlabel!(L"\bar{h}")
    end

    
    p = plot(p1,p2,p3; 
        layout = (3,1), 
        size = (1000sqrt(2),1000), 
        xtickfontsize = 15, 
        ytickfontsize = 15, 
        ylabelfontsize = 25,
        xlabelfontsize = 25,
        legendfontsize = 15,
        titlefontsize = 15,
        left_margin = 10mm,
        right_margin = 10mm,
        xrotation = 0,
        grid = true)
  
    ylims!(0, 12)
    dir =  "figures/binom_fitted_data/box_plots/"
    file = "box_plot_widths_s_0.2_test_OneSampleTTest_all_params.$plot_file_type"
    savefig(
        p,
        joinpath(dir, file)
    )
    p
end

let 
    df = CSV.read("fitted_binom_allele_freqs_all_clines.csv", DataFrame)
    df.dh = abs.(df.has .- df.haw)
    df.h_bar = (df.has .+ df.haw) ./ 2
    df.Centre = df.Centre .- 150.5
    sig_df = Backend.test_seasonal_diffs(
        df, :Centre; test = HypothesisTests.OneSampleTTest
    )
    dir = "figures/binom_fitted_data/statistics/"
    CSV.write(
        joinpath(dir, "significance_df_seasonal_diffrences_centre_s_0.2_all_params.csv"), 
        sig_df
    )
    sig_line_height = .8
    sig_text_height = 1.
    p1 = let df = df[df.dh .== 0., :]
        p = Backend.plot_boxplots(
            df, :Centre; 
            col_label = "",#"Cline Centre",
            sig_df = sig_df,
            legend = :bottomleft,
            sig_line_height = sig_line_height,
            sig_text_height = sig_text_height
        )
        yticks!(-3:1)
        plot!(twinx(), yticks = Vector{Float64}(), ylabel = L"Δh = 0")
        xticks!(p, .5:4.5, repeat([""], length(.5:4.5)))
    end

    p2 = let df = df[df.dh .== 2., :]
        p = Backend.plot_boxplots(
            df, :Centre; 
            col_label = "Cline Centre (est.)",
            sig_df = sig_df,
            do_legend = false,
            sig_line_height = sig_line_height,
            sig_text_height = sig_text_height
        )
        yticks!(-3:1)
        plot!(twinx(), yticks = Vector{Float64}(), ylabel = L"Δh = 2")
        title!(p, "")
        xticks!(p, .5:4.5, repeat([""], length(.5:4.5)))
    end


    p3 = let df = df[df.dh .== 4., :]
        p = Backend.plot_boxplots(
            df, :Centre; 
            col_label = "",#"Cline Centre",
            sig_df = sig_df,
            do_legend = false,
            sig_line_height = sig_line_height,
            sig_text_height = sig_text_height
        )
        yticks!(-3:1)
        plot!(twinx(), yticks = Vector{Float64}(), ylabel = L"Δh = 4")
        xticks!(p, .5:4.5, string.(unique(df.h_bar)))
        xlabel!(L"\bar{h}")
    end



    p = plot(p1,p2,p3; 
        layout = (3,1), 
        size = (1000sqrt(2),1000), 
        xtickfontsize = 15, 
        ytickfontsize = 15, 
        ylabelfontsize = 25,
        xlabelfontsize = 25,
        titlefontsize = 15,
        legendfontsize = 15,
        left_margin = 10mm,
        right_margin = 15mm,
        xrotation = 0,
        grid = true)
   
    ylims!(-2.5, 1.)
    dir =  "figures/binom_fitted_data/box_plots/"
    file = "box_plot_centers_s_0.2_test_OneSampleTTest_all_params.$plot_file_type"
    savefig(
        joinpath(dir, file)
    )
    file = "box_plot_centers_s_0.2_test_OneSampleTTest_all_params.pdf"
    savefig(
        joinpath(dir, file)
    )
    p
end

let 
    df = CSV.read("fitted_binom_allele_freqs_all_clines.csv", DataFrame)
    df.dh = abs.(df.has .- df.haw)
    df.h_bar = (df.has .+ df.haw) ./ 2
    sig_df = Backend.test_seasonal_diffs(
        df, :crab_side_frequency; test = HypothesisTests.OneSampleTTest
    )
    dir = "figures/binom_fitted_data/statistics/"
    CSV.write(
        joinpath(dir, "significance_df_seasonal_diffrences_crab_freq_s_0.2_all_params.csv"), 
        sig_df
    )

    p1 = let df = df[df.dh .== 0., :]
        p = Backend.plot_boxplots(
            df, :crab_side_frequency; 
            sig_line_height = .65,
            sig_text_height = .68,
            col_label = "", #"Left Side Frequency",
            sig_df = sig_df
        )
        yticks!(0:0.1:0.6)
        plot!(twinx(), yticks = Vector{Float64}(), ylabel = L"Δh = 0")
        xticks!(p, .5:4.5, repeat([""], length(.5:4.5)))
    end

    p2 = let df = df[df.dh .== 2., :]
        p = Backend.plot_boxplots(
            df, :crab_side_frequency; 
            sig_line_height = .65,
            sig_text_height = .68,
            col_label = "Left Side Frequency (est.)",
            sig_df = sig_df,
            do_legend = false
        )
        yticks!(0:0.1:0.6)
        plot!(twinx(), yticks = Vector{Float64}(), ylabel = L"Δh = 2")
        title!(p, "")
        xticks!(p, .5:4.5, repeat([""], length(.5:4.5)))
    end


    p3 = let df = df[df.dh .== 4., :]
        p = Backend.plot_boxplots(
            df, :crab_side_frequency; 
            sig_line_height = .65,
            sig_text_height = .68,
            col_label = "", #"Left Side Frequency",
            sig_df = sig_df,
            do_legend = false
        )
        yticks!(0:0.1:0.6)
        plot!(twinx(), yticks = Vector{Float64}(), ylabel = L"Δh = 4")
        title!(p, "")
        xticks!(p, .5:4.5, string.(unique(df.h_bar)))
        xlabel!(L"\bar{h}")
    end


    plot(p1,p2,p3; 
        layout = (3,1), 
        size = (1000sqrt(2),1000), 
        xtickfontsize = 15, 
        ytickfontsize = 15, 
        ylabelfontsize = 25,
        xlabelfontsize = 25,
        titlefontsize = 15,
        legendfontsize = 15,
        left_margin = 10mm,
        right_margin = 10mm,
        legend = :topleft,
        xrotation = 0,
        grid = true)
    
    ylims!(0, .7)
    dir =  "figures/binom_fitted_data/box_plots/"
    file = "box_plot_crab_freq_s_0.2_test_OneSampleTTest_all_params.$plot_file_type"
    savefig(
        joinpath(dir, file)
    )
    file = "box_plot_crab_freq_s_0.2_test_OneSampleTTest_all_params.pdf"
    savefig(
        joinpath(dir, file)
    )
end

