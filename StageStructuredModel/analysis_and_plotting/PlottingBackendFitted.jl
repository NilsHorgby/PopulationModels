

cd("/home/gadus/programing-projects/julia-projects/ComplexModel/")

module Backend

include("../../ClineModels.jl")
using .ClineModels
using JLD2, Plots, StatsPlots, StatsBase, DataFrames, CSV, LambdaFn, Measures, LaTeXStrings, HypothesisTests
using RCall
using IterTools
using MLStyle: @match

function calculate_allele_frequency(positions::Vector{Float64}, row::DataFrameRow)::Vector{Float64}
    return @match row.Type begin
        "Linear"    => ClineModels.linear_cline.(positions, row.crab, row.wave, 1, 300)
        "Cline1"    => ClineModels.symmetric_cline(positions, row.Centre, row.Width, row.crab, row.wave, ClineModels.standard_cline_westram)
        "Cline3"    => ClineModels.symmetric_cline(positions, row.Centre, row.Width, row.crab, row.wave, ClineModels.standard_cline_westram)
        "Cline_bt1" => ClineModels.both_tail_cline(positions, row.Centre, row.Width, row.dl, row.tl,row.dr, row.tr, ClineModels.standard_cline_westram )
        "Cline_bt3" => ClineModels.both_tail_cline(positions, row.Centre, row.Width, row.dl, row.tl,row.dr, row.tr, ClineModels.standard_cline_westram )
        "Cline_lt1" => ClineModels.left_tail_cline(positions, row.Centre, row.Width, row.crab, row.wave, row.dl, row.tl, ClineModels.standard_cline_westram)
        "Cline_lt3" => ClineModels.left_tail_cline(positions, row.Centre, row.Width, row.crab, row.wave, row.dl, row.tl, ClineModels.standard_cline_westram)
        "Cline_rt1" => ClineModels.right_tail_cline(positions, row.Centre, row.Width, row.crab, row.wave, row.dr, row.tr, ClineModels.standard_cline_westram)
        "Cline_rt3" => ClineModels.right_tail_cline(positions, row.Centre, row.Width, row.crab, row.wave, row.dr, row.tr, ClineModels.standard_cline_westram)
        "Cline_as1" => ClineModels.asymmetric_cline(positions, row.Centre, row.Width_crab, row.Width_wave, row.crab, row.wave,ClineModels.standard_cline_westram)
        "Cline_as3" => ClineModels.asymmetric_cline(positions, row.Centre, row.Width_crab, row.Width_wave, row.crab, row.wave,ClineModels.standard_cline_westram)
    end
end

function read_fitted_data(file::AbstractString)::DataFrame
    df::DataFrame = CSV.read(file, DataFrame)
    for col in eachcol(df)
        replace!(col, "NA" => "NaN")
    end
    for col_name in names(df)
        try
            df[!,col_name] = parse.(Float64, df[!,col_name])
        catch e
            
        end
    end
    if "has" ∉ names(df)
        df.has = df.ha1
        df.haw = df.ha2
        select!(df, Not([:ha1, :ha2]))
    end
    df.Centre[df.Type .== "Linear"] .= 150.5

    df.Height = (df.wave .- df.crab)
    df.p_centre = [calculate_allele_frequency([df.Centre[i]], eachrow(df)[i])[1] for i in eachindex(eachrow(df))]
    df.Width_crab_adjusted = (df.p_centre .- df.crab) .* df.Width_crab
    df.Width_wave_adjusted = (df.wave .- df.p_centre) .* df.Width_wave

    function adjusted_width(row::DataFrameRow)::Float64
        if row.Type == "Linear"
            return row.Height * (row.wave - row.crab)/(300-1) 
        elseif (row.Type == "Cline_as3") || (row.Type == "Cline_as1")
            return (row.Width_crab_adjusted + row.Width_wave_adjusted)/2 
        else
            return row.Height * row.Width
        end
    end
    df.Width_adjusted = adjusted_width.(eachrow(df))
    df.dh = abs.(df.has .- df.haw)
    df.h_bar = (df.has .+ df.haw) ./ 2
    sort!(df, [:s,:h_bar])
    return df
end

function plot_qqnorm(sub_df::DataFrame, col::Union{String, Symbol};
                     xlims::Union{NTuple{2,Float64}, Symbol} = :const,
                     ylims::Union{NTuple{2,Float64}, Symbol} = :const)::Plots.Plot
    
    plots = []
    for (i,dh) in enumerate(unique(sub_df.dh)), 
        (j,h_bar) in enumerate(unique(sub_df.h_bar))
        
        slice_df = sub_df[(sub_df.dh .== dh) .&& (sub_df.h_bar .== h_bar),:]
        
        if ~isempty(slice_df[!,col])
            plot = qqnorm(slice_df[!,col],
                          title = (i == 1 ? L"\bar{h}" * " = " * L"%$h_bar" : ""),
                          titlefont = 20,
                          ylabel = (j == 1 ? "Theoretical Quantiles" : ""),
                          yguidefontsize = 15,
                          xguidefontsize = 15,
                          xlabel = (i == 3 ? "Observed Quantiles" : ""),
                          left_margin = (j == 1 ? 5mm : 0mm),
                          right_margin = (j == 3 ? 10mm : 0mm),
                          xlims = (xlims == :const ? :auto : xlims ),
                          ylims = (ylims == :const ? :auto : ylims ))
            if j == 3
                plot!(twinx(), yticks = Vector{Float64}(), ylabel = L"Δh = %$dh", yguidefontsize = 18)
            end
            push!(plots, plot)
        else
            push!(plots, plot())
        end

    end
    p = plot(plots...,size = (round(Int,1000*sqrt(2)), 1000))
    if xlims == :const
        lims = Plots.xlims.(plots)
        isempty(lims) && throw("meep $col")
        xmin = minimum((x -> x[1]).(lims))
        xmax = maximum((x -> x[2]).(lims))
        xlims!(p, (xmin,xmax))
    end
    if ylims == :const
        lims = Plots.ylims.(plots)
        ymin = minimum((x -> x[1]).(lims))
        ymax = maximum((x -> x[2]).(lims))
        ylims!(p, (ymin,ymax))
    end
    return p
end

function plot_hist(sub_df::DataFrame, col::Union{String, Symbol};
                   xlabel::AbstractString = "",
                   xlims::Union{NTuple{2,Number}, Symbol} = :const,
                   ylims::Union{NTuple{2,Number}, Symbol} = :const, 
                   bins::Union{Integer, Symbol, Tuple{Integer, Integer}, AbstractVector} = :auto)
    sub_df.dh = abs.(sub_df.has .- sub_df.haw)
    sub_df.h_bar = (sub_df.has .+ sub_df.haw) ./ 2
    
    plots = []
    for (i,dh) in enumerate(unique(sub_df.dh)), 
        (j,h_bar) in enumerate(unique(sub_df.h_bar))
        
        slice_df = sub_df[(sub_df.dh .== dh) .&& (sub_df.h_bar .== h_bar),:]
        
        if ~isempty(slice_df[!,col])
            plot = histogram(filter((x->~isnan(x)),slice_df[!,col]),
                             title = (i == 1 ? L"\bar{h}" * " = " * L"%$h_bar" : ""),
                             titlefont = 20,
                             ylabel = (j == 1 ? "Prob." : ""),
                             yguidefontsize = 15,
                             xguidefontsize = 15,
                             xlabel = (i == 3 ? xlabel : ""),
                             left_margin = (j == 1 ? 5mm : 0mm),
                             right_margin = (j == 3 ? 10mm : 0mm),
                             label = "",
                             xlims = (xlims == :const ? :auto : xlims),
                             ylims = (ylims == :const ? :auto : ylims), 
                             bins = bins,
                             normalize = true)
            if j == 3
                plot!(twinx(), yticks = Vector{Float64}(), ylabel = L"Δh = %$dh", yguidefontsize = 18)
            end
            push!(plots, plot)
        end
    end
    p = plot(plots...,size = (round(Int,1000*sqrt(2)), 1000))
    if xlims == :const
        lims = Plots.xlims.(plots)
        xmin = minimum((x -> x[1]).(lims))
        xmax = maximum((x -> x[2]).(lims))
        xlims!(p, (xmin,xmax))
    end
    if ylims == :const
        lims = Plots.ylims.(plots)
        ymin = minimum((x -> x[1]).(lims))
        ymax = maximum((x -> x[2]).(lims))
        ylims!(p, (ymin,ymax))
    end
    return p
end

function plot_stacked_histogram(sub_df::DataFrame, col::Union{String, Symbol}; 
                                label::Bool = true, 
                                legend_size::Number = 10, 
                                left_margin::Length{:mm, Float64} = 0mm,
                                right_margin::Length{:mm, Float64} = 0mm,
                                plot_second_y::Bool = false,
                                ylabel::AbstractString = "",
                                second_y_label::AbstractString = "",
                                xlabel::AbstractString = "",
                                title::AbstractString = "",
                                bins::Union{Integer, Symbol, Tuple{Integer, Integer}, AbstractVector} = :auto,
                                ylims::Union{Symbol, NTuple{2,Number}} = :auto,
                                colors::Dict =  Dict(unique(df.Type)[i] => palette(:default)[i] for i in eachindex(unique(df.Type))))::Plots.Plot
    p = plot(legendfontsize=legend_size,
             left_margin = left_margin,
             right_margin = right_margin,
             ylabel = ylabel,
             xlabel = xlabel,
             title = title,
             yguidefontsize = 15,
             xguidefontsize = 15,
             titlefont = 20,
             ylims = ylims)
    if plot_second_y
        plot!(twinx(), yticks = Vector{Float64}(), ylabel = second_y_label, yguidefontsize = 18)
    end
    for (i,type) in enumerate(unique(sub_df.Type))
        mask = ((x,y) -> any(x .== y)).(sub_df.Type, [unique(sub_df.Type)[i:end]])
        slice = sub_df[!,col][mask]
        histogram!(p, slice, 
                   bins = bins,
                   label = (label ? type : ""),
                   color = colors[type])
    end
    return p
end


function plot_grid_of_stacked_hists(sub_df::DataFrame, col::Union{String, Symbol}; 
                                    xlabel::AbstractString = "" , 
                                    legend_size::Number = 15, 
                                    bins::Union{Integer, Symbol, Tuple{Integer, Integer}, AbstractVector} = :auto,
                                    ylims::Union{Symbol, NTuple{2, Number}} = :auto,
                                    colors::Dict = Dict(unique(df.Type)[i] => palette(:default)[i] for i in eachindex(unique(df.Type))))::Plots.Plot
    plots = []

    for (i,dh) in enumerate(unique(sub_df.dh)), 
        (j,h_bar) in enumerate(unique(sub_df.h_bar))
        
        slice_df = sub_df[(sub_df.dh .== dh) .&& (sub_df.h_bar .== h_bar),:]
        p = plot_stacked_histogram(slice_df, col; 
                                   label = ((i == 1) & (j == 3)),
                                   legend_size = legend_size, 
                                   left_margin = (j == 1 ? 5mm : 0mm),
                                   right_margin = (j == 3 ? 10mm : 0mm),
                                   plot_second_y = (j == 3),
                                   xlabel = (i == 3) ? xlabel : "",
                                   ylabel = (j == 1) ? "Count" : "",
                                   title = (i == 1) ? L"\bar{h}" * " = " * L"%$h_bar" : "", 
                                   second_y_label = L"Δh = %$dh",
                                   bins = bins,
                                   ylims = ylims,
                                   colors = colors)
        push!(plots,p)
    end
    return plot(plots..., size = (round(Int,1000*sqrt(2)), 1000))
end

function calculate_q_values(p_values::Vector{Float64})::Dict{Symbol, Union{Expr, Float64, Vector{Float64}}}
    #the p-values are passed to R, q-values are calculated and the result passed back to julia
    @rput p_values 

    R"""
    library(qvalue)
    p <- unlist(p_values)

    # proportion of null p-values

    #nullRatioS <- pi0est(p, lambda=seq(0., max(p), 0.05), smooth.log.pi0="TRUE")
    #nullRatioM <- pi0est(p,lambda=seq(0., max(p), 0.05), pi0.method="bootstrap")

    # check behavior of estimate over lambda
    # also, pi0est arguments can be passed to qvalue
    qobj = NA
    qobj = qvalue(p, lambda=seq(0., max(p[p < .9999]), length.out = 40), smooth.log.pi0=TRUE)#
    #hist(qobj)
    #plot(qobj)
    
    """
    @rget qobj #
    return qobj
end

function test_seasonal_diffs(sub_df::DataFrame, 
                             col::Union{String, Symbol};
                             test = HypothesisTests.MannWhitneyUTest)::DataFrame
    p_values = []
    dhs = []
    h_bars = []
    for (i,dh) in enumerate(unique(sub_df.dh)), 
        (j,h_bar) in enumerate(unique(sub_df.h_bar))
        slice_df = sub_df[(sub_df.dh .== dh) .&& (sub_df.h_bar .== h_bar),:]
        if ~isempty(slice_df)
            p = test(slice_df[slice_df.T .== "Winter",:][!,col],
                     slice_df[slice_df.T .== "Summer",:][!,col]) |> 
                                pvalue
            push!(p_values, p)
        else
            push!(p_values, NaN)
        end
        push!(dhs, dh)
        push!(h_bars, h_bar)
    end

    p_value_df = DataFrame(h_bar = h_bars, dh = dhs, p = p_values)
    
    non_nan_p_values::Vector{Float64} = p_values[.~isnan.(p_values)]
    qobj = calculate_q_values(non_nan_p_values)
    qvalues = qobj[:qvalues]
    p_value_df[!,"qvalues"] .= NaN
    p_value_df[.~isnan.(p_values),"qvalues"] .= qvalues
    return p_value_df
end

function test_seasonal_diffs(sub_df::DataFrame; test = HypothesisTests.MannWhitneyUTest)::DataFrame
    centre_df = test_seasonal_diffs(sub_df, "Centre"; test = test)
    width_df = test_seasonal_diffs(sub_df, "Width_adjusted"; test = test)
    return DataFrame(h_bar = centre_df.h_bar,
                     dh = centre_df.dh,
                     p_centre = centre_df.p,
                     q_centre = centre_df.qvalues,
                     p_width = width_df.p,
                     q_width = width_df.qvalues) |>
            @λ sort(_, :h_bar)
end

function test_diff_from_centre(sub_df::DataFrame)::DataFrame
    p_values_signed_rank = Vector{Float64}(undef,9)
    p_values_signtest    = Vector{Float64}(undef,9)
    conf_int_signed_rank = Vector{NTuple{2,Float64}}(undef,9)
    conf_int_signtest    = Vector{NTuple{2,Float64}}(undef,9)
    dhs    = Vector{Float64}(undef,9)
    h_bars = Vector{Float64}(undef,9)

    Threads.@threads for ((i,dh),(j,h_bar)) in collect(product(enumerate(unique(sub_df.dh)), 
                                                               enumerate(unique(sub_df.h_bar))))
        slice_df = sub_df[(sub_df.dh .== dh) .&& (sub_df.h_bar .== h_bar),:]
        if ~isempty(slice_df)
            test_signed_rank = SignedRankTest(slice_df[!,"Centre"] .- 150.5) 
            test_signtest = SignTest(slice_df[!,"Centre"] , 150.5)
            #print(confint(SignedRankTest(slice_df[!,"Centre"] .- 150.5)))
            p_values_signed_rank[i + 3(j-1)] =  pvalue(test_signed_rank)
            p_values_signtest[i + 3(j-1)] = pvalue(test_signtest)
            conf_int_signed_rank[i + 3(j-1)] = confint(test_signed_rank) .+ 150.5
            conf_int_signtest[i + 3(j-1)] = confint(test_signtest)
        else
            p_values_signed_rank[i + 3(j-1)] =  NaN
            p_values_signtest[i + 3(j-1)] = NaN
            conf_int_signed_rank[i + 3(j-1)] = (NaN,NaN)
            conf_int_signtest[i + 3(j-1)] = (NaN,NaN)
        end
        dhs[i + 3(j-1)] = dh
        h_bars[i + 3(j-1)] = h_bar 
    end

    q_values_signed_rank = fill(NaN, length(p_values_signed_rank))
    q_values_signtest = fill(NaN, length(p_values_signtest))

    q_values_signed_rank[.~isnan.(p_values_signed_rank)] .= calculate_q_values(p_values_signed_rank[.~isnan.(p_values_signed_rank)])[:qvalues]
    q_values_signtest[.~isnan.(p_values_signtest)] .= calculate_q_values(p_values_signtest[.~isnan.(p_values_signtest)])[:qvalues]
    return DataFrame(h_bar = h_bars,
                     dh = dhs,
                     p_values_signed_rank = p_values_signed_rank,
                     q_values_signed_rank = q_values_signed_rank,
                     conf_int_signed_rank = conf_int_signed_rank,
                     p_values_signtest = p_values_signtest,
                     q_values_signtest = q_values_signtest,
                     conf_int_signtest = conf_int_signtest) |>
            @λ sort(_, :h_bar)
end

function plot_boxplots(sub_df::DataFrame, col::Union{AbstractString,Symbol};
                       test = HypothesisTests.MannWhitneyUTest,
                       sig_line_height = maximum(sub_df[!,col]) + (maximum(sub_df[!,col]) - minimum(sub_df[!,col])) * 0.05,
                       sig_line_length = .4,
                       sig_text_height = maximum(sub_df[!,col]) + (maximum(sub_df[!,col]) - minimum(sub_df[!,col])) * 0.1,
                       col_label = col,
                       yticks = :auto,
                       use_qvalues = false,
                       sig_df = test_seasonal_diffs(sub_df, col; test = test),
                       do_legend = true,
                       do_title = false,
                       kw...)

    sort!(sub_df, [:h_bar,:dh], rev=[true, false])
    labels = (L"\bar{h} = " .* string.(sub_df.h_bar) .*
               "\n" .* L"Δh = " .* string.(sub_df.dh))
    sub_df.label = labels


    p = groupedboxplot(sub_df.label, 
                       sub_df[!,col], 
                       group = sub_df.T,
                       ylabel = "$col_label", 
                       title = (do_title ? "$col_label Between Seasons" : ""),
                       titlefont = 11,
                       xrotation = 60,
                       bottom_margin = 5mm,
                       top_margin = 5mm,
                       dpi = 300,
                       yticks = yticks,
                       color = reverse(palette(:default)[1:2])',
                       label = (do_legend ? ["Summer" "Winter"] : ""),
                       ;kw...)



    params = unique(zip(sub_df.h_bar, sub_df.dh))
    sub_sig_df = filter(
            (row -> ((row.h_bar, row.dh) in params) && ~isnan(row.qvalues)),
            sig_df
        )
    print(sub_sig_df)
    for i in eachindex(sub_sig_df.qvalues)
        if use_qvalues 
            q = sig_df.qvalues[(sig_df.h_bar .== params[i][1]) .&&
                               (sig_df.dh .== params[i][2] )][1]
        else
             q = sig_df.p[(sig_df.h_bar .== params[i][1]) .&&
                          (sig_df.dh .== params[i][2] )][1]
        end
        if q < .01
            plot!([i - .5 - sig_line_length/2,i - .5 + sig_line_length/2], [sig_line_height,sig_line_height], line = (1.5, :dash), c = :black, label = "")
            annotate!(p, i - .5, sig_text_height, text("**",  15))
        elseif q < .05
            plot!([i - .5 - sig_line_length/2,i - .5 + sig_line_length/2], [sig_line_height,sig_line_height], line = (1.5, :dash), c = :black, label = "")
            annotate!(p, i - .5, sig_text_height, text("*",  15))
        #elseif q < .1
        #    plot!([i - .5 - sig_line_length/2,i - .5 + sig_line_length/2], [sig_line_height,sig_line_height], c=:black, label = "")
        #    annotate!(p, i - .5, sig_text_height, text("*",  10))
        end
        
    end
    return p
end

function plot_scatter(sub_df, colx, coly;
                      xlabel = "",
                      ylabel = "",
                      right_margin = 10mm,
                      left_margin = 5mm)
    plots = []

    for (i,dh) in enumerate(unique(sub_df.dh)), 
        (j,h_bar) in enumerate(unique(sub_df.h_bar))
        slice_df = sub_df[(sub_df.dh .== dh) .&& (sub_df.h_bar .== h_bar),:]
        p = scatter(slice_df[!, colx], slice_df[!, coly],
            xlabel = (i == 3) ? xlabel : "",
            ylabel = (j == 1) ? ylabel : "",
            title = (i == 1) ? L"\bar{h}" * " = " * L"%$h_bar" : "", 
            titlefont = 20,
            left_margin =  (j == 1 ? left_margin : 0mm),
            right_margin = (j == 3 ? right_margin : 0mm),
            yguidefontsize = 15,
            xguidefontsize = 15,
            label = "")
        if j == 3
            plot!(twinx(), yticks = Vector{Float64}(), ylabel = L"Δh = %$dh", yguidefontsize = 18)
        end

        push!(plots, p)
    end

    min_ylim = ylims.(plots) |> @λ (x -> x[1]).(_) |> minimum
    max_ylim = ylims.(plots) |> @λ (x -> x[2]).(_) |> maximum
    min_xlim = xlims.(plots) |> @λ (x -> x[1]).(_) |> minimum
    max_xlim = xlims.(plots) |> @λ (x -> x[2]).(_) |> maximum

    return plot(plots..., size = (1000sqrt(2),1000), 
                ylims = (min_ylim, max_ylim),
                xlims = (min_xlim, max_xlim))
end


function calculate_sig_for_grid_of_boxplots(sub_df1::DataFrame, smeanub_df2::DataFrame, col::Union{String, Symbol})
    dhs = Float64[]
    h_bars = Float64[]
    ps_df1_df2 = Float64[]
    ps_df1_seasonal = Float64[]
    ps_df2_seasonal = Float64[]
    for (i,dh) in enumerate(unique(sub_df1.dh)), 
        (j,h_bar) in enumerate(unique(sub_df1.h_bar))
        push!(dhs, dh)
        push!(h_bars, h_bar)
                                                                 #.&& (.~isnan.(sub_df1[!, col])) .&& (.~isnan.(sub_df2[!, col]))
        slice_df1 = sub_df1[(sub_df1.dh .== dh) .&& (sub_df1.h_bar .== h_bar) ,:] 
        slice_df2 = sub_df2[(sub_df2.dh .== dh) .&& (sub_df2.h_bar .== h_bar) ,:]
        
        if ~isempty(slice_df1) && ~isempty(slice_df2)
            test_df1_df2 = SignedRankTest(slice_df1[!,col], slice_df2[!,col])
            test_df1_seasonal = SignedRankTest(slice_df1[!,col][slice_df1.T .== "Winter"],slice_df1[!,col][slice_df1.T .== "Summer"])
            test_df2_seasonal = SignedRankTest(slice_df2[!,col][slice_df2.T .== "Winter"],slice_df2[!,col][slice_df2.T .== "Summer"])
            push!(ps_df1_df2, pvalue(test_df1_df2))
            push!(ps_df1_seasonal, pvalue(test_df1_seasonal))
            push!(ps_df2_seasonal, pvalue(test_df2_seasonal))
        else
            push!(ps_df1_df2, NaN)
            push!(ps_df1_seasonal, NaN)
            push!(ps_df2_seasonal, NaN)
        end
    end
    type = vcat(repeat(["df1_df2"], length(ps_df1_df2)),
                repeat(["df1_seasonal"], length(ps_df1_seasonal)),
                repeat(["df2_seasonal"], length(ps_df2_seasonal)))
    
    p_values = vcat(ps_df1_df2, ps_df1_seasonal, ps_df2_seasonal)
    q_values = repeat([NaN], length(p_values))
   
    q_values[.~isnan.(p_values)] .= calculate_q_values(p_values[.~isnan.(p_values)])[:qvalues]
    significance_df = DataFrame(type = type, 
                                dh = repeat(dhs, 3), 
                                h_bar = repeat(h_bars, 3),
                                p_value = p_values, 
                                q_value = q_values)
    
    return significance_df
end

function plot_boxplot(slice_df1, slice_df2, i, dh, j, h_bar, col; 
                      ylabel = "", 
                      top_margin = 0mm, 
                      plot_second_y = false, 
                      second_y_label = "")

    if isempty(slice_df1) || isempty(slice_df2)
        return plot()

    end

    sampling = vcat(repeat(["full"], length(slice_df1[:,1])), repeat(["sparse"], length(slice_df2[:,1])))
    values = vcat(slice_df1[!,col], slice_df2[!,col])
    season = vcat(slice_df1.T, slice_df2.T)
    p = groupedboxplot(sampling,
                        values, 
                        group = season,
                        title = (i == 1 ? L"\bar{h}" * " = " * L"%$h_bar" : ""),
                        titlefont = 20,
                        ylabel = (j == 1 ? ylabel : ""),
                        xtickfontsize = 15,
                        yguidefontsize = 15,
                        xguidefontsize = 15,
                        left_margin = (j == 1 ? 5mm : 0mm),
                        right_margin = (j == 3 ? 10mm : 0mm),
                        top_margin = top_margin,
                        label = (i == j == 1 ? ["Summer" "Winter"] : ""))
    if plot_second_y
        plot!(twinx(), yticks = Vector{Float64}(), ylabel = second_y_label, yguidefontsize = 18)
    end
    i != 3 && xticks!(Float64[], String[])
    return p
end

function grid_of_boxplots(s::Float64, col::Union{AbstractString, Symbol};
                          ylabel::Union{AbstractString, Symbol} = col,
                          sig_1_lineheight = :auto,
                          sig_1_text_height = :auto,
                          sig_12_lineheight = :auto,
                          sig_12_text_height = :auto,
                          top_margin = 5mm
                          )::Plots.Plot
    df1 = read_fitted_data("Fits_df_all_clines.csv")
    df2 = read_fitted_data("Fits_sparse_sampling_5_df_all_clines.csv")
    #df3 = read_fitted_data("Fits_sparse_sampling_10_df_all_clines.csv")

    sub_df1 = df1[df1.s_coef .== s, :]
    sub_df2 = df2[df2.s_coef .== s, :]
    
    sort!(sub_df1, [:Index])
    sort!(sub_df2, [:Index])
    
    sig_df = calculate_sig_for_grid_of_boxplots(sub_df1, sub_df2, col)
    
    print(sig_df)
    plots = []
    for (i,dh) in enumerate(unique(sub_df1.dh)), 
        (j,h_bar) in enumerate(unique(sub_df1.h_bar))

        slice_df1 = sub_df1[(sub_df1.dh .== dh) .&& (sub_df1.h_bar .== h_bar) .&& (.~isnan.(sub_df1[!, col])),:]
        slice_df2 = sub_df2[(sub_df2.dh .== dh) .&& (sub_df2.h_bar .== h_bar) .&& (.~isnan.(sub_df2[!, col])),:]
        p = plot_boxplot(slice_df1, slice_df2, i, dh, j, h_bar, col; 
                         ylabel = ylabel, 
                         top_margin = top_margin, 
                         plot_second_y = (j == 3), 
                         second_y_label = L"Δh = %$dh")
        
        push!(plots, p)
    end
    
    min_ylim = ylims.(plots) |> @λ (x -> x[1]).(_) |> minimum
    max_ylim = ylims.(plots) |> @λ (x -> x[2]).(_) |> maximum

    sig_12_lineheight = (sig_12_lineheight == :auto) ? max_ylim * 1.1 : sig_12_lineheight
    sig_12_text_height = (sig_12_text_height == :auto) ? max_ylim * 1.12 : sig_12_text_height
    sig_1_lineheight = (sig_1_lineheight == :auto) ? max_ylim * 1.1 : sig_1_lineheight
    sig_1_text_height = (sig_1_text_height == :auto) ? max_ylim * 1.12 : sig_1_text_height
   
    index = 0
    #show significance
    for (i,dh) in enumerate(unique(sub_df1.dh)), 
        (j,h_bar) in enumerate(unique(sub_df1.h_bar))
        index += 1
        p = plots[index]
        slice_sig_df = filter((row -> (row.dh == dh) && (row.h_bar == h_bar)), sig_df)
        @assert length(slice_sig_df[:,1]) == 3

        q_df1_df2 = filter((row -> row.type == "df1_df2"), slice_sig_df).q_value[1]

        q_df1_seasonal = filter((row -> row.type == "df1_seasonal"), slice_sig_df).q_value[1]

        q_df2_seasonal = filter((row -> row.type == "df2_seasonal"), slice_sig_df).q_value[1]
        if q_df1_df2 <= .01
            plot!(p,[.5,1.5],[sig_12_lineheight,sig_12_lineheight], 
                color = :black, 
                label = "")
            annotate!(p, 1., sig_12_text_height, text("***",  10))
        elseif q_df1_df2 <= .05
            plot!(p,[.5,1.5],[sig_12_lineheight,sig_12_lineheight], 
                color = :black, 
                label = "")
            annotate!(p, 1., sig_12_text_height, text("**",  10))
        elseif q_df1_df2 <= .1
            plot!(p,[.5,1.5],[sig_12_lineheight,sig_12_lineheight], 
                color = :black, 
                label = "")
            annotate!(p, 1., sig_12_text_height, text("*",  10))
        end

        if q_df1_seasonal <= .01
            plot!(p,[.3,.7],[sig_1_lineheight,sig_1_lineheight], 
                color = :black, 
                label = "")
            annotate!(p, .5, sig_1_text_height, text("*",  10))
        elseif q_df1_seasonal <= .05
            plot!(p,[.3,.7],[sig_1_lineheight,sig_1_lineheight], 
                color = :black, 
                label = "")
            annotate!(p, .5, sig_1_text_height, text("**",  10))
        elseif q_df1_seasonal <= .1
            plot!(p,[.3,.7],[sig_1_lineheight,sig_1_lineheight], 
                color = :black, 
                label = "")
            annotate!(p, .5, sig_1_text_height, text("*",  10))
        end

        if q_df2_seasonal <= .01
            plot!(p,[1.3,1.7],[sig_1_lineheight,sig_1_lineheight], 
                color = :black, 
                label = "")
            annotate!(p, 1.5, sig_1_text_height, text("***",  10))
        elseif q_df2_seasonal <= .05
            plot!(p,[1.3,1.7],[sig_1_lineheight,sig_1_lineheight], 
                color = :black, 
                label = "")
            annotate!(p, 1.5, sig_1_text_height, text("**",  10))
        elseif q_df2_seasonal <= .1
            plot!(p,[1.3,1.7],[sig_1_lineheight,sig_1_lineheight], 
                color = :black, 
                label = "")
            annotate!(p, 1.5, sig_1_text_height, text("*",  10))
        end
        plots[index] = p
    end
    
    return plot(plots..., size = (1000sqrt(2), 1000), ylims = (min_ylim, max_ylim*1.1))

end



function plot_and_save_figures(df::DataFrame, s::Float64, file_suffix::String)::Nothing
    sub_df = df[df.s_coef .== s,:]
    let significance_df = test_seasonal_diffs(sub_df)
        CSV.write("results/heterozygote_advantage_seasonally_varying/statistical_tests/significance_df_seasonal_diffrences_s_$(s)_$file_suffix.csv",significance_df) 
    end

    let significance_df = test_diff_from_centre(sub_df)
        CSV.write("results/heterozygote_advantage_seasonally_varying/statistical_tests/significance_df_diff_from_centre_s_$(s)_$file_suffix.csv",significance_df)
    end

    let p1 = plot_qqnorm(sub_df, "Centre"), 
        p2 = plot_qqnorm(sub_df, "Width_adjusted")
        savefig(p1, "figures/normal_fitted_data/qq_plots/qqnorm_of_centers_s_$(s)_const_scaling_$file_suffix.pdf")
        savefig(p2, "figures/normal_fitted_data/qq_plots/qqnorm_of_widths_s_$(s)_const_scaling_$file_suffix.pdf")
    end

    let p1 = plot_hist(sub_df, "Centre"; xlabel = "Centre", bins = 140:.5:156), 
        p2 = plot_hist(sub_df, "Width_adjusted"; xlabel = "Interpolated Width", bins = 0:.5:10),
        p3 = plot_hist(sub_df, "Width"; xlabel = "Width", bins = 0:.5:10)

        savefig(p1, "figures/normal_fitted_data/hist_plots/hist_of_centres_s_$(s)_const_scaling_$file_suffix.pdf")
        savefig(p2, "figures/normal_fitted_data/hist_plots/hist_of_widths_s_$(s)_const_scaling_$file_suffix.pdf")
        savefig(p3, "figures/normal_fitted_data/hist_plots/hist_of_widths_no_assym_s_$(s)_const_scaling_$file_suffix.pdf")
    end
    let p1 = plot_boxplots(sub_df, :Width_adjusted; col_label = "Cline Width"),
        p2 = plot_boxplots(sub_df, :Centre),
        p3 = plot_boxplots(sub_df, :crab;
              col_label = "Crab Side Frequency",
              sig_line_height = maximum(sub_df.crab)+.01, 
              sig_text_height = maximum(sub_df.crab) + .02)
        savefig.([p1,p2,p3], 
                ["figures/normal_fitted_data/box_plots/bplot_widths_s_$(s)_$file_suffix.pdf",
                 "figures/normal_fitted_data/box_plots/bplot_centres_s_$(s)_$file_suffix.pdf",
                 "figures/normal_fitted_data/box_plots/bplot_crab_s_$(s)_$file_suffix.pdf"])
    end

    begin #save figures
        #make the most common types get the best colors
        colors = Dict{String15, RGB{Float64}}()
        b= countmap(sub_df.Type)
        i = 0
        while ~isempty(b)
            i += 1
            _, max_key = findmax(b)
            push!(colors, max_key => palette(:default)[i])
            delete!(b, max_key)
        end

        p = plot_grid_of_stacked_hists(sub_df, "Width_adjusted"; 
                                       xlabel = "Width", 
                                       bins = 0:.3:6, 
                                       ylims = (0,plot_binom_fitted_data160),
                                       colors = colors)

        savefig(p, "figures/normal_fitted_data/hist_plots/hist_of_widths_s_$(s)_all_h_const_scaling_stacked_$file_suffix.pdf")

        p = plot_grid_of_stacked_hists(sub_df,"Centre"; 
                                       xlabel = "Centre",
                                       bins = 144:.5:155,
                                       ylims = (0,90),
                                       colors = colors)
        savefig(p, "figures/normal_fitted_data/hist_plots/hist_of_centres_s_$(s)_all_h_const_scaling_stacked_$file_suffix.pdf")
    end
    
    let p1 = plot_scatter(sub_df, :Width_adjusted, "Var.Ex"; xlabel = "Adjusted Width", ylabel = "R²"),
        p2 = plot_scatter(sub_df, :Centre, "Var.Ex"; xlabel = "Centre", ylabel = "R²"),
        p3 = plot_scatter(sub_df, :crab, "Var.Ex"; xlabel = "Crab Side Frequency", ylabel = "R²")

        savefig.([p1,p2,p3], 
                ["figures/normal_fitted_data/scatter_plots/scatter_adjusted_r2_widths_s_$(s)_$file_suffix.pdf",
                 "figures/normal_fitted_data/scatter_plots/scatter_centres_r2_s_$(s)_$file_suffix.pdf",
                 "figures/normal_fitted_data/scatter_plots/scatter_crab_r2_s_$(s)_$file_suffix.pdf"])
    end
    return
end

function plot_binom_fitted_data(df, 
                                file_suffix, 
                                dh_subset::Union{Vector{Float64}, Symbol} = :all,
                                h_bar_subset::Union{Vector{Float64}, Symbol} = :all)
    df.dh = abs.(df.has .- df.haw)
    df.h_bar = (df.has .+ df.haw) ./ 2
    for s in unique(df.s)

        subdf = df[(df.s .== s) .& (x -> (dh_subset == :all ? true : x in dh_subset)).(df.dh) .&  (x-> (h_bar_subset == :all ? true : x in h_bar_subset)).(df.h_bar), :]
        #=
        let p1 = plot_qqnorm(subdf, :Width_adjusted),
            p2 = plot_qqnorm(subdf, :Centre),
            p3 = plot_qqnorm(subdf, :crab_side_frequency),
            dir = "/home/gadus/programing-projects/julia-projects/ComplexModel/figures/binom_fitted_data/qq_plots/"
            savefig.([p1,p2,p3], [
                      joinpath(dir, "qqnorm_of_widths_s_$(s)_$file_suffix.pdf"),
                      joinpath(dir, "qqnorm_of_centers_s_$(s)_$file_suffix.pdf"),
                      joinpath(dir, "qqnorm_of_crab_freq_s_$(s)_$file_suffix.pdf")
            ])
        end
        =#
        let p1 = plot_boxplots(subdf, :Width_adjusted; 
                               test = HypothesisTests.OneSampleTTest, 
                               col_label = "Cline Width"),
            p2 = plot_boxplots(subdf, :Centre; 
                               test = HypothesisTests.OneSampleTTest, 
                               col_label = "Cline Center")
            p3 = plot_boxplots(subdf, :crab_side_frequency; 
                               test = HypothesisTests.OneSampleTTest,
                               col_label = "Crab-end Frequency", 
                               sig_line_height = .5,
                               sig_text_height = .52)
            display(p2)
            dir = "/home/gadus/programing-projects/julia-projects/ComplexModel/figures/binom_fitted_data/box_plots/"
            savefig.([p1,p2,p3], [
                joinpath(dir, "box_plot_of_widths_s_$(s)_test_OneSampleTTest_$file_suffix.pdf"),
                joinpath(dir, "box_plot_centers_s_$(s)_test_OneSampleTTest_$file_suffix.pdf"),
                joinpath(dir, "box_plot_crab_freq_s_$(s)_test_OneSampleTTest_$file_suffix.pdf")
            ])
        end
        #=
        let sig_df1 = test_seasonal_diffs(subdf, :Centre; test = HypothesisTests.OneSampleTTest)
            sig_df2 = test_seasonal_diffs(subdf, :Width_adjusted; test = HypothesisTests.OneSampleTTest)
            sig_df3 = test_seasonal_diffs(subdf, :crab_side_frequency; test = HypothesisTests.OneSampleTTest)
            dir = "/home/gadus/programing-projects/julia-projects/ComplexModel/figures/binom_fitted_data/statistics/"
            CSV.write.([
                joinpath(dir, "significance_df_seasonal_diffrences_centre_s_$(s)_$file_suffix.csv"),
                joinpath(dir, "significance_df_seasonal_diffrences_width_adjusted_s_$(s)_$file_suffix.csv"),
                joinpath(dir, "significance_df_seasonal_diffrences_crab_freq_s_$(s)_$file_suffix.csv")
            ], [
                sig_df1, 
                sig_df2,
                sig_df3
            ])
        end
        =#
    end
end

function plot_compare_samplings(s, col, group_func, h_bar_subset, dh_subset; 
                                ylims = :const,
                                ylabel = "",
                                size = (1000sqrt(2), 1000),
                                color = :Bisque, 
                                kw...) 
    df_2 = CSV.read("fitted_binom_sparse_sampling_2_df_all_clines.csv", DataFrame)
    df_5 = CSV.read("fitted_binom_sparse_sampling_5_df_all_clines.csv", DataFrame)
    df_10 = CSV.read("fitted_binom_sparse_sampling_10_df_all_clines.csv", DataFrame)
    df_20 = CSV.read("fitted_binom_sparse_sampling_20_df_all_clines.csv", DataFrame)
    df_all = CSV.read("fitted_binom_allele_freqs_all_clines.csv", DataFrame)

    
    dfs = let dfs_list = [df_2, df_5, df_10, df_20, df_all]
        sampling_densities = [2, 5, 10, 20, :all]
        for (df, sampling_density) in zip(dfs_list, sampling_densities)
            #df[:,1:8] .= df_all[:,1:8]
            df.dh = abs.(df.has .- df.haw)
            df.h_bar = (df.has .+ df.haw) ./ 2
            df.sampling_density .= sampling_density
        end
        vcat(dfs_list...)
    end
    dfs.Centre = dfs.Centre .- 150.5
    sub_dfs = dfs[(dfs.s .== s) .&& (x-> x in dh_subset).(dfs.dh) .&  (x-> x in h_bar_subset).(dfs.h_bar), : ]
    sub_dfs_mean = sub_dfs |> 
        @λ  DataFrames.groupby(_, [:sampling_density, :run, :s, :l, :r, :dh, :h_bar]) |>
        @λ combine(_, [:Centre, :Width, :Width_adjusted, :crab_side_frequency] .=> mean .=> [:Centre, :Width, :Width_adjusted, :crab_side_frequency])
    sub_dfs_diff = sub_dfs |> 
        @λ  DataFrames.groupby(_, [:sampling_density, :run, :s, :l, :r, :dh, :h_bar]) |>
        @λ combine(_, [:Centre, :Width, :Width_adjusted, :crab_side_frequency] .=> (x -> x[2] - x[1]) .=> [:Centre, :Width, :Width_adjusted, :crab_side_frequency])

    plots = []
    let sub_dfs = Dict(:mean => sub_dfs_mean, :diff => sub_dfs_diff)[group_func]
        for (i,dh) in enumerate(unique(sub_dfs.dh)), 
            (j,h_bar) in enumerate(reverse(unique(sub_dfs.h_bar)))
            slice_df = sub_dfs[(sub_dfs.dh .== dh) .&& (sub_dfs.h_bar .== h_bar),:]
            tick_dict = Dict(2=> 1, 5 => 2, 10 => 3, 20 => 4, :all => 5)
            p = boxplot((x -> tick_dict[x]).(slice_df.sampling_density),
                        slice_df[!, col],
                        xticks = ([1,2,3,4,5], 
                                string.(unique(slice_df.sampling_density))
                                ),
                        ylabel = ((i,j) == (2,1) ? ylabel : ""),
                        xlabel = (i == 3 ? "Sampling Density" : ""),
                        left_margin = (j == 1 ? 5mm : 0mm),
                        right_margin = (j == 3 ? 10mm : 0mm),
                        label = "",
                        ylims = (ylims == :const ? :auto : ylims), 
                        title = (i == 1 ? L"\bar{h}" * " = " * L"%$h_bar" : ""),
                        titlefont = 20,
                        color = color,
                        background_color = :transparent
                    )
            if j == 3
                plot!(twinx(), yticks = Vector{Float64}(), ylabel = L"Δh = %$dh", yguidefontsize = 18)
            end
            push!(plots, p)

        end
        p = plot(plots..., size = size; kw...)
        if ylims == :const
            lims = Plots.ylims.(plots)
            ymin = minimum((x -> x[1]).(lims))
            ymax = maximum((x -> x[2]).(lims))
            ylims!(p, (ymin,ymax))
        end
        return p
    end
end
end