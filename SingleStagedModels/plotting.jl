using JLD2, CSV, DataFrames, StatsBase, Optim, Plots, LambdaFn, Distributions, LinearAlgebra, ForwardDiff, StatsPlots, LaTeXStrings, HypothesisTests, Measures
#currently plots whole clines, fits cline parameters and plots these
include("../fitting_scripts/BinomFittingBackend.jl")
using .Backend

filetype = "png" #choose a file type to save the figures as
const_color, var_color = palette(:default)[3:4] #choose the two primary colors of the plots

#load the results from running the Single Staged Model that have s = 0.2
genotype_counts_Const, genotype_counts_poisson = let 
    dir =  "results/"

    files = readdir(dir) |> 
        @λ filter((@λ .~(isnothing.(match.(r"genotype_counts_s_0.2", _)))), _)

    load_object.(dir .*files)
end

#check that the population size for the model where the population size is suppoposed to be constant is constant
@assert reduce(==, genotype_counts_Const[:][1])


#functions that calculate the population sizes and allele frequencies of the final time step
calc_population_size(arr) = sum(eachslice(arr[:, end, :,:], dims = 3))
calc_allele_freqs(arr) = (arr[:, end, :, 3] .+ .5arr[:, end, :, 2]) ./ calc_population_size(arr)

allele_freqs_Const = calc_allele_freqs(genotype_counts_Const)
allele_freqs_poisson = calc_allele_freqs(genotype_counts_poisson)
population_sizes_poisson = calc_population_size(genotype_counts_poisson)

#plot population sizes across the cline
let
    lower = population_sizes_poisson |> 
        eachcol |> 
        @λ percentile.(_, 2.5)

    upper = population_sizes_poisson |> 
        eachcol |> 
        @λ percentile.(_, 97.5)
    mean_pop = population_sizes_poisson |> 
        eachrow |> 
        mean
    p = plot(
        collect(1:300) .- 150.5, mean_pop, 
        ribbon = (mean_pop .- lower, upper .- mean_pop), 
        label = "Population Size",
        xlabel = "Spatial Position",
        ylabel = "Population Size", 
        line = 1.5,
        color = var_color
    )
    plot!(
        [-200, 200], [200, 200],
        xlims = (-150, 150),
        line = (1.5, :dash),
        color = :black,
        label = "Carrying Capacity")
    savefig("figures/pop_sizes_single_stage_s_.2.$filetype")
    p
end
#plot allele frequencies across the cline in the two single staged population models
let 
    lower_const = allele_freqs_Const |> 
        eachcol |> 
        @λ percentile.(_, 2.5)

    upper_const = allele_freqs_Const |> 
        eachcol |> 
        @λ percentile.(_, 97.5)
    mean_freq_const = allele_freqs_Const |> 
        eachrow |> 
        mean

    p = plot(
        collect(1:300) .- 150.5, mean_freq_const, 
        ribbon = (mean_freq_const .- lower_const, upper_const .- mean_freq_const), 
        label = "Constant Population",
        color = const_color,
        line = (2, :solid)
    )

    lower_var = allele_freqs_poisson |> 
        eachcol |> 
        @λ percentile.(_, 2.5)

    upper_var = allele_freqs_poisson |> 
        eachcol |> 
        @λ percentile.(_, 97.5)
    mean_freq_var = allele_freqs_poisson |> 
        eachrow |> 
        mean

    plot!(
        p, (1:300) .- 150.5, mean_freq_var, 
        ribbon = (mean_freq_var .- lower_var, upper_var .- mean_freq_var), 
        ylabel = "Allele Frequency", 
        xlabel = "Spatial Position",
        label = "Variable Population",
        color = var_color,
    )
    plot!(
        p, (1:300) .- 150.5, mean_freq_const, 
        label = "",
        color = const_color,
        line = (2, :solid)
    )
    plot!(
        p, (1:300) .- 150.5, mean_freq_var, 
        label = "",
        color = var_color,
        line = (2, :solid)
    )

    savefig("figures/var_vs_const_pop_cline_s_.2.$filetype")
    xlims!(p, -10,10)
    savefig("figures/var_vs_const_pop_cline_s_.2_zoomed_out.$filetype")
    p
end

allele_freqs_const, allele_freqs_poisson, population_sizes_poisson = let 
    dir =  "results/"

    files = readdir(dir) |> 
        @λ filter((@λ .~(isnothing.(match.(r"genotype_counts", _)))), _)

    genotype_counts_const = files |>  
                                @λ filter((@λ endswith(_, r"ConstPop.jld2")),_) |> 
                                @λ load_object.(dir.*_)

    genotype_counts_poisson = files |>  
                                @λ filter((@λ endswith(_, r"Poisson.jld2")),_) |> 
                                @λ load_object.(dir.*_)

    calc_allele_freqs.(genotype_counts_const), calc_allele_freqs.(genotype_counts_poisson), calc_population_size.(genotype_counts_poisson)
end

let 
    sig_line_height = 6.2
    sig_text_height = 6.4
    df_fitted_const = let
        dir ="results/"
        file = "fitted_binom_const.csv"
        df = CSV.read(dir * file, DataFrame)  
        df[df.s .== 0.2, :]
    end

    df_fitted_poisson = let 
        dir ="results/"
        file = "fitted_binom_poisson.csv"
        df = CSV.read(dir * file, DataFrame)  
        df[df.s .== 0.2, :]
    end

    p = boxplot(
        ["Constant Population" "Variable Population"],
        [df_fitted_const.Width_adjusted df_fitted_poisson.Width_adjusted],
        label = "",
        ylabel = "Estimated Width",
        thickness_scaling = 1.5,
        labelfontsize = 7,
        tickfontsize = 7,
        legendfontsize = 6,
        color = palette(:default)[3:end]',
        bottom_margin = -1.5mm,
        left_margin = -1.5mm,
    )
    savefig(dir * "width_between_const_and_poisson.$filetype")
    plot!(
        [0,4],
        [sqrt(3/.2),sqrt(3/.2)],
        color = :black,
        line = (2, :dash),
        xlims = xlims() .+ (-.2, .2),
        label = "Width - Analytical"
    ) 
    
    display(p)
    dir ="figures/"
    savefig(dir * "width_between_const_and_poisson_with_exp_line.$filetype")
    
    width_pq_const = 3sum(eachcol(allele_freqs_const[2] .* (1 .- allele_freqs_const[2])))

    width_pq_poisson = 3sum(eachcol(allele_freqs_poisson[2] .* (1 .- allele_freqs_poisson[2])))
    
    vals = vcat(width_pq_const, width_pq_poisson, df_fitted_const.Width_adjusted, df_fitted_poisson.Width_adjusted)
    labels = vcat(repeat(["Constant Population"], 100), repeat(["Variable Population"], 100), repeat(["Constant Population"], 100), repeat(["Variable Population"], 100))
    groups = vcat(repeat([L"\frac{3}{4}w_{pq}"], 200),repeat([L"w_{MLE}"], 200))
    #=
    p = plot(
        [0,4],
        [sqrt(3/.2),sqrt(3/.2)],
        color = :black,
        line = (2, :dash),
        label = "Width - Analytical",
        legend = (0.12,.8)
    )
    =#
    p = groupedboxplot(
        groups, 
        vals, 
        groups = labels, 
        ylabel = "Estimated Width",
        thickness_scaling = 1.5,
        labelfontsize = 7,
        tickfontsize = 7,
        legendfontsize = 6,
        color = palette(:default)[3:end]',
        bottom_margin = -1.5mm,
        left_margin = -1.5mm,
        legend = (.12,.8)
    )
    ylims_ = ylims()
    p_pq = UnequalVarianceTTest(width_pq_const, width_pq_poisson) |> pvalue
    p_max =  UnequalVarianceTTest(df_fitted_const.Width_adjusted, df_fitted_poisson.Width_adjusted) |> pvalue

    if p_pq < 0.05
        plot!(
            [.3, .7], [sig_line_height, sig_line_height],
            line = (1, :dashdot),
            color = :black,
            label = ""
        )
        annotate!(
            p, 
            .5, 
            sig_text_height, 
            (p_pq < 0.01 ?  text("**", 7) : text("*", 7))
        )
    end
    if p_max < 0.05
        plot!(
            [1.3, 1.7], [sig_line_height, sig_line_height],
            line = (1, :dashdot),
            color = :black,
            label = ""
        )
        annotate!(
            p,
            1.5, 
            sig_text_height, 
            (p_max < 0.01 ?  text("**", 7) : text("*", 7))
        )
    end
    @show p_pq 
    @show p_max
    ylims_ = (ylims_[1], ylims_[2] + .5)
    xlims!(0, 2)
    ylims!(ylims_...)
    dir ="figures/"
    savefig(dir*"fitted_vs_pq_widths.$filetype")
    p
end

df_fitted_const = let
    dir ="results/"
    file = "fitted_binom_const.csv"
    CSV.read(dir * file, DataFrame)  
end

df_fitted_poisson = let 
    dir ="results/"
    file = "fitted_binom_poisson.csv"
    CSV.read(dir * file, DataFrame)  
end

let p = groupedboxplot(
        vcat(df_fitted_const.s, df_fitted_poisson.s),
        vcat(df_fitted_const.Centre .- 150.5, df_fitted_poisson.Centre .- 150.5),
        group = vcat(repeat(["Constant Population"], 300),repeat(["Variable Population"], 300)), 
        xticks = [0.1, 0.2, 0.3],
        #legendtitle = "Population",
        xlabel = "Selection Coeffient",
        ylabel = "Estimated Centre",
        thickness_scaling = 1.5,
        labelfontsize = 7,
        tickfontsize = 5,
        legendfontsize = 6,
        color = palette(:default)[3:end]',
        bottom_margin = -1.5mm,
        left_margin = -1.5mm
    )
    p_values_between = [
        HypothesisTests.UnequalVarianceTTest(x.Centre,y.Centre) |> pvalue 
        for (x,y) in zip(groupby(df_fitted_const, :s), groupby(df_fitted_poisson, :s))
    ]
    println("The results of t-test between the models are: $p_values_between")
    p_values_const = [
        HypothesisTests.OneSampleTTest(x.Centre, 150.5) |> pvalue 
        for x in groupby(df_fitted_const, :s)
    ]
    println("The one sample t-test result of const pop model is: $p_values_const")
    p_values_var = [
        HypothesisTests.OneSampleTTest(x.Centre, 150.5) |> pvalue 
        for x in groupby(df_fitted_poisson, :s)
    ]
    println("The one sample t-test result of var pop model is: $p_values_var")
    dir ="figures/"
    file = "s_vs_centre_vs_const_or_var_pop.$filetype"
    savefig(p, dir*file)
    p
end
let p = groupedboxplot(
        vcat(df_fitted_const.s, df_fitted_poisson.s),
        vcat(df_fitted_const.Width_adjusted, df_fitted_poisson.Width_adjusted),
        group = vcat(repeat(["Constant Population"], 300),repeat(["Variable Population"], 300)), 
        xticks = [0.1, 0.2, 0.3],
        #legendtitle = "Population",
        xlabel = "Selection Coeffient",
        ylabel = "Estimated Width",
        thickness_scaling = 1.5,
        labelfontsize = 7,
        tickfontsize = 5,
        legendfontsize = 6,
        color = palette(:default)[3:end]',
        bottom_margin = -1.5mm,
        left_margin = -1.5mm
    )
    p_values = [
        HypothesisTests.UnequalVarianceTTest(x.Width_adjusted,y.Width_adjusted) |> pvalue 
        for (x,y) in zip(groupby(df_fitted_const, :s), groupby(df_fitted_poisson, :s))
    ]

    #plot!(
    #    p, 
    #    [0,0.15, 0.15, 0.25, 0.25, 0.35], 
    #    [sqrt(3/.1),sqrt(3/.1), sqrt(3/.2),sqrt(3/.2),sqrt(3/.3),sqrt(3/.3)],
    #    xlims = xlims(),
    #    color = :black,
    #    line = (1,:dash),
    #    label = "Width - Analytical"
    #)
    p_values = [
            HypothesisTests.UnequalVarianceTTest(x.Width_adjusted, y.Width_adjusted) |> pvalue 
            for (x,y) in zip(groupby(df_fitted_const, :s), groupby(df_fitted_poisson, :s))
        ]

    if p_values[1] < 0.05
        plot!(
            [0.08,0.12], [9, 9],
            color = :black,
            line = (1, :dash),
            label = "" 
        )
        annotate!(0.1 , 9.2, (p_values[1] < 0.01 ?  text("**", 7) : text("*", 7)),
                  fontsize = 1)
    end
    if p_values[2] < 0.05
        plot!(
            [0.18,0.22], [6.5, 6.5],
            color = :black,
            line = (1, :dash),
            label = "" 
        )
        annotate!(0.2 , 6.7, (p_values[2] < 0.01 ?  text("**", 7) : text("*", 7)))
    end
    if p_values[3] < 0.05
        plot!(
            [0.28,0.32], [5.15, 5.15],
            color = :black,
            line = (1, :dash),
            label = "" 
        )
        annotate!(0.3 , 5.35, (p_values[3] < 0.01 ?  text("**", 7) : text("*", 7)))
    end
    ylims!(ylims()[1], 9.5)
    dir ="figures/"
    file = "s_vs_width_vs_const_or_var_pop.$filetype"
    savefig(p, dir*file)
    p
end

let
    w_pq_const = vcat((x -> sum(eachcol(3 .* x .* (1 .- x)))).(allele_freqs_const)...)
    w_pq_poisson = vcat((x -> sum(eachcol(3 .* x .* (1 .- x)))).(allele_freqs_poisson)...)
    #this is a very stupid way of setting the xlims to the right value, but it works
    xlims_ = xlims(groupedboxplot(
        vcat(df_fitted_const.s, df_fitted_poisson.s, df_fitted_const.s,  df_fitted_poisson.s),
        vcat(df_fitted_const.Width_adjusted, df_fitted_poisson.Width_adjusted, w_pq_const, w_pq_poisson),
        group = vcat(repeat(["Const. Pop." *L"\ w_{MLE}"], 300),repeat(["Var. Pop." *L"\ w_{MLE}"], 300), repeat(["Const. Pop."* L"\ \frac{3}{4}w_{pq}"], 300),repeat(["Var. Pop."* L"\ \frac{3}{4}w_{pq}"], 300)), 
        xticks = [0.1, 0.2, 0.3],
        xlabel = "Selection Coeffient",
        ylabel = "Estimated Width",
        color = palette(:default)[5:end]',
        thickness_scaling = 1.5,
        labelfontsize = 7,
        tickfontsize = 5,
        legendfontsize = 6,
        left_margin = -1.5mm,
        bottom_margin = -1mm
    ))
    p = plot()
    plot!(p, [0,0.15, 0.15, 0.25, 0.25, 0.35], 
        [sqrt(3/.1),sqrt(3/.1), sqrt(3/.2),sqrt(3/.2),sqrt(3/.3),sqrt(3/.3)],
        color = :black,
        line = (1,:dash),
        label = "Width - Analytical")
    groupedboxplot!(
        vcat(df_fitted_const.s, df_fitted_poisson.s, df_fitted_const.s,  df_fitted_poisson.s),
        vcat(df_fitted_const.Width_adjusted, df_fitted_poisson.Width_adjusted, w_pq_const, w_pq_poisson),
        group = vcat(repeat(["Const. Pop." *L"\ w_{MLE}"], 300),repeat(["Var. Pop." *L"\ w_{MLE}"], 300), repeat(["Const. Pop."* L"\ \frac{3}{4}w_{pq}"], 300),repeat(["Var. Pop."* L"\ \frac{3}{4}w_{pq}"], 300)), 
        xticks = [0.1, 0.2, 0.3],
        xlabel = "Selection Coeffient",
        ylabel = "Estimated Width",
        color = palette(:default)[5:end]',
        thickness_scaling = 1.5,
        labelfontsize = 7,
        tickfontsize = 5,
        legendfontsize = 6,
        left_margin = -1.5mm,
        bottom_margin = -1mm,
        xlims = xlims_
    )


    dir ="figures/"
    file = "s_vs_width_vs_const_or_var_pop_vs_pq.$filetype"
    savefig(p,dir*file )
    p
end