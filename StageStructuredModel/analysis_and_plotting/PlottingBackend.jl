
module PlottingBackend
export calculate_mean_and_confs, plot_params, plot_mean_and_conf, plot_grid_of_clines_and_confs

using Distributions, DataFrames, LambdaFn, JLD2, CSV, Plots, StatsBase, Measures, LaTeXStrings

function match_args_from_filename(file)
    s = match(r"s_0.[0-9][0-9]|0.[0-9]", file).match |>
        (str -> (length(str) == 8) ? (str)[(end-3):end] : (str)[(end-2):end]) |>
        @λ parse(Float64, _)
    l = match(r"l_[0-9].[0-9]", file).match[end-2:end] |> @λ parse(Float64, _)
    r = match(r"r_[0-9].[0-9]", file).match[end-2:end] |> @λ parse(Float64, _)
    has = match(r"has_[0-9].[0-9][0-9]|has_[0-9].[0-9]|has_-[0-9].[0-9][0-9]|has_-[0-9].[0-9]", file).match |> 
        (str -> str[(end-length(str)+5):end]) |> 
        @λ parse(Float64, _)
    haw = match(r"haw_[0-9].[0-9][0-9]|haw_[0-9].[0-9]|haw_-[0-9].[0-9][0-9]|haw_-[0-9].[0-9]", file).match |> 
        (str -> str[(end-length(str)+5):end]) |> 
        @λ parse(Float64, _)
    vp = match(r"vp_[0-9].[0-9][0-9]|vp_[0-9].[0-9]", file).match |> 
        (str -> (length(str) == 8) ? (str)[(end-3):end] : (str)[(end-2):end]) |> 
        @λ parse(Float64, _)
    vsa = match(r"vsa_[0-9]", file).match |> 
        (str -> str[end]) |> 
        @λ parse(Int, _)
    return [s, l, r, has, haw, vp, vsa]
end


function calculate_mean_and_confs(dir, file, stage, type; invert = true)::NTuple{6, Vector{Float64}}
    genotype_counts = if invert
        reverse(load_object(dir*file), dims = 3)
    else
        load_object(dir*file)
    end

    if stage == "s2s3"
        s1 = genotype_counts[:,end-1, :,2 ,:]
        s2 = genotype_counts[:,end, :,3 ,:]
    elseif stage == "adults"
        s1 = sum.(eachslice(genotype_counts[:,end-1, :,3:5 ,:], dims=(1,2,4)))
        s2 = sum.(eachslice(genotype_counts[:,end, :,3:5 ,:], dims=(1,2,4)))
    else
        throw(ArgumentError("Stage not recognized"))
    end
    #@assert ~any(sum.(eachslice(s1, dims = (1,2))) .== 0) "$([s, l, r, ha1, ha2, vp])"
    #@assert ~any(sum.(eachslice(s2, dims = (1,2))) .== 0) "$([s, l, r, ha1, ha2, vp])"
    pop_size_1 = sum.(eachslice(s1, dims = (1,2)))
    pop_size_2 = sum.(eachslice(s2, dims = (1,2)))
    nan_percentile(x,p) = all(isnan.(x)) ? NaN : percentile(x[.~isnan.(x)],p)
    if type == "freq"
        if invert
            p1 = 1 .- (s1[:,:,3] + .5s1[:,:,2]) ./ pop_size_1
            p2 = 1 .- (s2[:,:,3] + .5s2[:,:,2]) ./ pop_size_2
        else
            p1 = (s1[:,:,3] + .5s1[:,:,2]) ./ pop_size_1
            p2 = (s2[:,:,3] + .5s2[:,:,2]) ./ pop_size_2
        end
        mean_p1 = mean.(eachcol(p1))
        lower_p1 = nan_percentile.(eachcol(p1), 2.5)
        upper_p1 = nan_percentile.(eachcol(p1), 97.5)

        mean_p2 = mean.(eachcol(p2))
        lower_p2 = nan_percentile.(eachcol(p2), 2.5)
        upper_p2 = nan_percentile.(eachcol(p2), 97.5)

        return (mean_p1, 
                lower_p1, 
                upper_p1,
                mean_p2, 
                lower_p2, 
                upper_p2)
    elseif type == "pop"
        mean_pop_size_1 = mean.(eachcol(pop_size_1))
        lower_pop_size_1 = nan_percentile.(eachcol(pop_size_1), 2.5)
        upper_pop_size_1 = nan_percentile.(eachcol(pop_size_1), 97.5)

        mean_pop_size_2 = mean.(eachcol(pop_size_2))
        lower_pop_size_2 = nan_percentile.(eachcol(pop_size_2), 2.5)
        upper_pop_size_2 = nan_percentile.(eachcol(pop_size_2), 97.5)
        return (mean_pop_size_1, 
                lower_pop_size_1, 
                upper_pop_size_1,
                mean_pop_size_2, 
                lower_pop_size_2, 
                upper_pop_size_2)
    else
        throw("type not recognized")
    end
end

function calculate_mean_and_confs(dir, files, stage, type,
                                   s, l, r, ha1, ha2, vp, vsa; invert = true)
    params = hcat(match_args_from_filename.(files)...)
    @assert sum(eachcol(params) .== [[s, l, r, ha1, ha2, vp, vsa]]) < 2
    file_index = findfirst(eachcol(params) .== [[s, l, r, ha1, ha2, vp, vsa]])
    if file_index != nothing
        file = files[file_index]
        return calculate_mean_and_confs(dir, file, stage, type; invert = invert)
    else
        return ([], 
                [], 
                [],
                [], 
                [], 
                [])
    end
end

function plot_params(means_and_confs,
                     title = "";
                     mean_center_winter = NaN,
                     mean_center_summer = NaN,
                     mean_width = NaN,
                     crab_end_frequency = NaN, 
                     wave_end_frequency = NaN, 
                     label1 = "",
                     label2 = "",
                     ylabel = "Allele Frequency",
                     xlabel = "Patch",
                     xlims = :auto,
                     ylims = :auto,
                     xticks = :auto,
                     yticks = :auto,
                     line_width = 1,
                     add_points = true,
                     do_legend = true,
                     summer_color = palette(:default)[2], 
                     winter_color = palette(:default)[1],
                     type = "freq",
                     plot_summer_and_winter_center = false,
                     plot_center = true,
                     )
                     
    mean_p1, lower_p1, upper_p1, mean_p2, lower_p2, upper_p2 = means_and_confs
    
    center_line_height = (type == "freq" ? 1 : 200)
    if ~isempty(mean_p1)
        if ~isnan(mean_width)
            mean_center = (mean_center_summer + mean_center_winter) /2
            p = plot(
                  [mean_center - mean_width/2,mean_center + mean_width/2], [1,1], 
                  fillrange = -1, 
                  #fillstyle = :/,
                  color = :lightgray,
                  label = ""
                )
            plot!(p, [150.5, 150.5], [0,center_line_height],
                 label = "",#(do_legend ? "Enviromental Transition" : ""),
                 color = :gray,
                 line = (1, :dot))
        else 
            p = plot([150.5, 150.5], [0,center_line_height],
                 label = "",#(do_legend ? "Enviromental Transition" : ""),
                 color = :gray,
                 line = (1, :dot))
        end
    
        
        if type == "freq"
            plot!(p, [1, 300], [0.5, 0.5],
                label = "",
                color = :gray,
                line = (1, :dot))
        end
        plot!(p, mean_p2, 
              ribbon = (mean_p2 .- lower_p2, upper_p2 .- mean_p2),
              label = label2,
              xlims = xlims,
              ylims = ylims,
              xticks = xticks, 
              yticks = yticks,
              xlabel = xlabel,
              ylabel = ylabel,
              title = title,
              titlefontsize = 18,
              line = (line_width, :solid),
              color = winter_color)
        plot!(p, mean_p1, 
              ribbon = (mean_p1 .- lower_p1, upper_p1 .- mean_p1),
              label = label1,
              line = (line_width, :solid),
              color = summer_color)
        plot!(p, mean_p2, 
              color = winter_color, 
              label = "", 
              line = (line_width, :solid))
        
        # a hack to get the Cline width label to show up in the legend the way I want
        if ~isnan(mean_width)
            plot!(p, [0,0], [1000,1000], 
                    fillrange = 0, 
                    #fillstyle = :/,
                    color = :lightgray,
                    label = (do_legend ? "Cline Width" : ""))
        end

        
        if plot_summer_and_winter_center
            if ~isnan(mean_center_summer)
                plot!(p, [mean_center_summer, mean_center_summer], [0,center_line_height],
                    color = :red, 
                    line = (1, :dot),
                    label =  (do_legend ? "Mean Cline Center, Summer" : "")
                )       
            end
            if ~isnan(mean_center_winter)

                plot!(p, [mean_center_winter, mean_center_winter], [0,center_line_height],
                    color = :blue, 
                    line = (1, :dot),
                    label =  (do_legend ? "Mean Cline Center, Winter" : "")
                )       
            end
        elseif plot_center
            mean_center = (mean_center_winter + mean_center_summer) /2
            if ~isnan(mean_center_summer)
                plot!(p, [mean_center_summer, mean_center_summer], [0,center_line_height],
                    color = :black, 
                    line = (1, :dashdot),
                    label =  (do_legend ? "Mean Cline Center" : "")
                )       
            end
        end
        
        if (type == "freq") && (~(isnan(wave_end_frequency) && isnan(crab_end_frequency)) )
            
            plot!(p, [-300, 300], 
                [wave_end_frequency,wave_end_frequency], 
                color = :black,
                line = (1, :dash),
                label = (do_legend ? "End Frequencies" : "")
                )

            plot!(p, [-300, 300], 
                [crab_end_frequency,crab_end_frequency], 
                color = :black,
                line = (1, :dash),
                label = "" #(do_legend ? "Crab-end Frequency" : "")
                )
        end
      
        if type == "pop"
            plot!(p, [1, 300], [200,200],
                  color = :black,
                  line = (1, :dash),
                  label = (do_legend ? "Carrying Capacity" : "")
            )
        end
        
        y = mean_p1
        x = 1:length(y)
        #lerp between points to double the number of dots
        xx = (x[1:(end-1)] .+ x[2:end])./2
        yy = (y[1:(end-1)] .+ y[2:end])./2
        x = vcat(x,xx)
        y = vcat(y,yy)
        add_points && scatter!(p, x, y, 
                               c = summer_color, 
                               label = "", 
                               markersize = 2, 
                               markerstrokewidth = 0)
        return p
    else
        
        return plot(title ="dp = $(abs(ha1 - ha2)), h_bar = $((ha1 + ha2)/2)")
    end
end

function plot_mean_and_conf(means_and_confs, title = ""; 
                            label1 = "", 
                            label2 = "", 
                            xlabel = "", 
                            ylabel_mean = "", 
                            ylabel_conf = "", 
                            xlims = undef, 
                            xticks = :auto,
                            ylims_mean = :auto,
                            ylims_conf = :auto,
                            yticks_mean = :auto,
                            yticks_conf = :auto,
                            left_margin = 0mm,
                            right_margin = 0mm,
                            add_points = true,
                            line_width = 1,
                            do_legend = true,
                            summer_color = palette(:default)[2], 
                            winter_color = palette(:default)[1],
                            type = "freq")
    
    mean_plot = plot_params(means_and_confs, title; 
                            label1 = label1, 
                            label2 = label2, 
                            ylabel = ylabel_mean, 
                            xlabel = "", 
                            xticks = xticks,
                            xlims = xlims, 
                            ylims = ylims_mean,
                            yticks = yticks_mean,
                            line_width = line_width,
                            add_points = add_points,
                            do_legend = do_legend,
                            summer_color = summer_color, 
                            winter_color = winter_color,
                            type = type)
    xticks_mean = Plots.xticks(mean_plot)
   
    xticks!(collect(xticks_mean[1][1]),
            repeat([""], length(xticks_mean[1])))
    
    conf_size1 = means_and_confs[3] .- means_and_confs[2] 
    conf_size2 = means_and_confs[6] .- means_and_confs[5] 
    conf_plot = plot([conf_size1,conf_size2], 
                     #top_margin = 0mm,
                     xlims = xlims,
                     ylabel = ylabel_conf,
                     xlabel = xlabel,
                     labels = "",
                     xticks = xticks,
                     yticks = yticks_conf,
                     ylims = ylims_conf,
                     grid = true,
                     line = (line_width, :solid))
    return plot(mean_plot, conf_plot, left_margin = left_margin, right_margin = right_margin;
                layout = grid(2,1, heights = [.75,.25]))
end

function plot_grid_of_clines_and_confs(dir, files, stage, type, s, vp, vsa;
                                       title = "", 
                                       label1 = "", 
                                       label2 = "", 
                                       xlabel = "", 
                                       ylabel_mean = "", 
                                       ylabel_conf = "",
                                       xlims = (1, 300), 
                                       xticks = (1:0,Vector{String}([])),
                                       yticks_mean = :auto,
                                       yticks_conf = :auto,
                                       ylims_mean = :const,
                                       ylims_conf = :const,
                                       size = (1200,1000),
                                       legend_pos = (1,1),
                                       n_ticks_mean = 5,
                                       n_ticks_conf = 5,
                                       line_width = 1,
                                       add_points = true,
                                       summer_color = palette(:default)[1], 
                                       winter_color = palette(:default)[2])

    params = hcat(match_args_from_filename.(files)...)
    params = params[:,(params[1,:] .== s) .&& (params[6,:] .== vp) .&& (params[7,:] .== vsa)]
    hw = params[4,:]
    hs = params[5,:]
    dhs = abs.(hw .- hs)
    h_bars = (hw .+ hs) ./ 2
    
    means_and_confs::Vector{NTuple{6, Vector{Float64}}} = calculate_mean_and_confs.(dir, [files], stage, type, eachrow(params)...)
    #=
     (mean_pop_size_1, 
      lower_pop_size_1, 
      upper_pop_size_1,
      mean_pop_size_2, 
      lower_pop_size_2, 
      upper_pop_size_2)
    =#
    if ylims_mean == :const
        ylims_mean = (minimum((x -> min(minimum(x[2][floor(Int,xlims[1]):floor(Int,xlims[2])]), minimum(x[5][floor(Int,xlims[1]):floor(Int,xlims[2])]))).(means_and_confs)),
                      maximum((x -> max(maximum(x[3][floor(Int,xlims[1]):floor(Int,xlims[2])]), maximum(x[6][floor(Int,xlims[1]):floor(Int,xlims[2])]))).(means_and_confs)))
    end
    
    if ylims_conf == :const
        conf_size1 = (x -> minimum(x[3][floor(Int,xlims[1]):floor(Int,xlims[2])] .- x[2][floor(Int,xlims[1]):floor(Int,xlims[2])])).(means_and_confs)
        conf_size2 = (x -> maximum(x[6][floor(Int,xlims[1]):floor(Int,xlims[2])] .- x[5][floor(Int,xlims[1]):floor(Int,xlims[2])])).(means_and_confs)

        ylims_conf = (minimum(vcat(conf_size1,conf_size2)),
         maximum(vcat(conf_size1,conf_size2)))
    end
    ylims_conf = (floor(ylims_conf[1], digits = 3), ceil(ylims_conf[2], digits = 3))
    ylims_mean = (floor(ylims_mean[1], digits = 3), ceil(ylims_mean[2], digits = 3))


    plots = []

    for (i,dh) in enumerate(unique(dhs)), (j,h_bar) in enumerate(unique(h_bars))
        k = findfirst((dhs .== dh) .&& (h_bars .== h_bar))
        
        if ~isnothing(k)
            if ~any(isnan.(ylims_mean) .|| isnan.(ylims_conf))
                yticks_mean = (yticks_mean == :auto ? range(ylims_mean[1], ylims_mean[2], n_ticks_mean) : yticks_mean)
                yticks_conf = (yticks_conf == :auto ? range(ylims_conf[1], ylims_conf[2], n_ticks_conf) : yticks_conf)
            else
                yticks_mean = Float64[]
                yticks_conf = Float64[]
            end

            p = plot_mean_and_conf(means_and_confs[k],(i == 1 ? L"\bar{h}" * " = " * L"%$h_bar"  : ""); 
                                   label1 = ((i,j) == legend_pos ? label1 : ""),
                                   label2 = ((i,j) == legend_pos ? label2 : ""),
                                   ylabel_mean = (j == 1 ? ylabel_mean : ""), 
                                   ylabel_conf = (j == 1 ? ylabel_conf : ""), 
                                   xlabel = (i == 3 ? xlabel : ""), 
                                   xlims = xlims, 
                                   xticks = xticks,
                                   yticks_mean = yticks_mean, 
                                   yticks_conf = yticks_conf,
                                   ylims_mean = ylims_mean,
                                   ylims_conf = ylims_conf,
                                   left_margin = (j == 1 ? 5mm : 0mm),
                                   right_margin = (j == 3 ? 10mm : 0mm),
                                   line_width = line_width,
                                   add_points = add_points,
                                   do_legend = ((i,j) == legend_pos),
                                   summer_color = summer_color, 
                                   winter_color = winter_color,
                                   type = type)

            if j == 3
                plot!(twinx(p), 
                      yticks = Vector{Float64}(), 
                      ylabel = L"Δh = %$dh"*"        ",
                      yguidefontsize = 18, 
                      margins = 0mm, 
                      grid = true)
            end
            push!(plots, 
                  p)
        else 
            push!(plots, plot())
        end
    end

    return plot(plots...,
                size = size, 
                suptitle = title; 
                layout = (3,3),
                left_margin = 5mm,
                grid = true,
                line_width = line_width)
end


function plot_grid_of_clines(dir, files, stage, type, s, vp, vsa;
                            fitted_params::Union{DataFrame, Nothing} = nothing,
                            title = "", 
                            label1 = "", 
                            label2 = "", 
                            xlabel = "", 
                            ylabel = "", 
                            xlims = (1, 300), 
                            xticks = (1:0,Vector{String}([])),
                            yticks = :auto,
                            ylims = :const,
                            size = (1200,1000),
                            legend_pos = (1,1),
                            n_ticks = 5,
                            line_width = 1,
                            add_points = true,
                            legendfontsize = :auto,
                            legend_pos_within_subplots = :best,
                            summer_color = palette(:default)[2], 
                            winter_color = palette(:default)[1],
                            do_width_shading = true,
                            plot_center = true,
                            invert = true,
                            kw...)

    params = hcat(match_args_from_filename.(files)...)
    params = params[:,(params[1,:] .== s) .&& (params[6,:] .== vp) .&& (params[7,:] .== vsa)]
    hw = params[4,:]
    hs = params[5,:]
    dhs = abs.(hw .- hs)
    h_bars = (hw .+ hs) ./ 2
    
    means_and_confs::Vector{NTuple{6, Vector{Float64}}} = calculate_mean_and_confs.(dir, [files], stage, type, eachrow(params)...; invert = invert)
    #=
     (mean_pop_size_1, 
      lower_pop_size_1, 
      upper_pop_size_1,
      mean_pop_size_2, 
      lower_pop_size_2, 
      upper_pop_size_2)
    =#
    if ylims == :const
        ylims = (minimum((x -> min(minimum(x[2][floor(Int,xlims[1]):floor(Int,xlims[2])]), minimum(x[5][floor(Int,xlims[1]):floor(Int,xlims[2])]))).(means_and_confs)),
                 maximum((x -> max(maximum(x[3][floor(Int,xlims[1]):floor(Int,xlims[2])]), maximum(x[6][floor(Int,xlims[1]):floor(Int,xlims[2])]))).(means_and_confs)))
    end
    
    ylims = (floor(ylims[1], digits = 3), ceil(ylims[2], digits = 3))


    plots = []

    for (i,dh) in enumerate(unique(dhs)), (j,h_bar) in enumerate(reverse(unique(h_bars)))
        k = findfirst((dhs .== dh) .&& (h_bars .== h_bar))
        
        if ~isnothing(k)
            if ~any(isnan.(ylims))
                yticks = (yticks == :auto ? range(ylims[1], ylims[2], n_ticks) : yticks)
            else
                yticks = Float64[]
            end
            
            if ~isnothing(fitted_params)
                if invert
                    mean_center_winter = 301 - fitted_params[(fitted_params.T .== "Winter") .& (fitted_params.dh .== dh) .& (fitted_params.h_bar .== h_bar), :].Centre_mean[1]
                    mean_center_summer = 301 - fitted_params[(fitted_params.T .== "Summer") .& (fitted_params.dh .== dh) .& (fitted_params.h_bar .== h_bar), :].Centre_mean[1]
                    mean_crab_end_frequency = 0.
                    mean_wave_end_frequency = 1 .- fitted_params[(fitted_params.dh .== dh) .& (fitted_params.h_bar .== h_bar), :].crab_end_frequency |> mean
                else
                    mean_center_winter = fitted_params[(fitted_params.T .== "Winter") .& (fitted_params.dh .== dh) .& (fitted_params.h_bar .== h_bar), :].Centre_mean[1]
                    mean_center_summer = fitted_params[(fitted_params.T .== "Summer") .& (fitted_params.dh .== dh) .& (fitted_params.h_bar .== h_bar), :].Centre_mean[1]
                    mean_crab_end_frequency = fitted_params[(fitted_params.dh .== dh) .& (fitted_params.h_bar .== h_bar), :].crab_end_frequency |> mean
                    mean_wave_end_frequency = 1. 
                end
                mean_width = fitted_params[(fitted_params.dh .== dh) .& (fitted_params.h_bar .== h_bar), :].Width_mean |> mean

                if all(abs.(collect(yticks) .- mean_crab_end_frequency) .> 0.05) && !invert
                    yticks_this_fig = sort(vcat(yticks, round(mean_crab_end_frequency, digits=2)))
                elseif all(abs.(collect(yticks) .- mean_wave_end_frequency) .> 0.05) && invert
                    yticks_this_fig = sort(vcat(yticks, round(mean_wave_end_frequency, digits=2)))
                else
                    yticks_this_fig = yticks
                end
            else 
                mean_center_winter = NaN
                mean_center_summer = NaN
                mean_width = NaN
                mean_crab_end_frequency = NaN
                mean_wave_end_frequency = NaN
                yticks_this_fig = yticks
            end
            print(mean_center_winter)
            p = plot_params(
                    means_and_confs[k],
                    (i == 1 ? L"\bar{h}" * " = " * L"%$h_bar"  : "");
                    mean_center_winter = mean_center_winter, 
                    mean_center_summer = mean_center_summer, 
                    crab_end_frequency = mean_crab_end_frequency, 
                    wave_end_frequency = mean_wave_end_frequency,
                    mean_width = (do_width_shading ? mean_width : NaN), 
                    label1 = ((i,j) == legend_pos ? label1 : ""),
                    label2 = ((i,j) == legend_pos ? label2 : ""),
                    ylabel = (j == 1 ? ylabel : ""), 
                    xlabel = (i == 3 ? xlabel : ""),
                    xlims = xlims,
                    ylims = ylims,
                    xticks = xticks,
                    yticks = yticks_this_fig,
                    line_width = line_width,
                    add_points = add_points,
                    do_legend = ((i,j) == legend_pos),
                    summer_color = summer_color, 
                    winter_color = winter_color,
                    type = type,
                    plot_center = plot_center
                )
            p = plot(p, 
                    left_margin = (j == 1 ? 5mm : 0mm),
                    right_margin = (j == 3 ? 10mm : 0mm),)
            if j == 3
                plot!(twinx(p), 
                      yticks = Vector{Float64}(), 
                      ylabel = L"Δh = %$dh",
                      yguidefontsize = 18, 
                      margins = 0mm, 
                      grid = true)
            end
            push!(plots, 
                  p)
        else 
            push!(plots, plot())
        end
    end

    return plot(plots...,
                size = size, 
                suptitle = title; 
                layout = (3,3),
                left_margin = 5mm,
                grid = true,
                line_width = line_width,
                legendfontsize = legendfontsize,
                legend = legend_pos_within_subplots,
                kw...)
end
end