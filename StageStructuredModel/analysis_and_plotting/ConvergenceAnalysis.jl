using JLD2 
using Plots
using LambdaFn
using StatsBase
using LaTeXStrings
include("PlottingBackend.jl")
using .PlottingBackend
using Measures
cd("/home/gadus/programing-projects/julia-projects/ComplexModel")
dir = "results/dominance_seasonally_varying/"

files = readdir(dir) |>
        @λ filter((@λ endswith.(_, r"jld2")), _)

time_span = 2000
time_point_is_tracked(t::Int64)::Bool = ((t in (time_span-10):time_span) || (t in 1:20:time_span)) 
t = filter(time_point_is_tracked, 1:time_span)
t[t .% 10 .== 1]

function load_file_and_plot_measure(file::String, measure_type::String;
                                    second_ylabel::AbstractString = "", 
                                    kw...)
    @assert (measure_type in ["sum_pq", "sum_p"]) "measure_type not implemented"
    genotype_counts = load_object(joinpath(dir,file))

    adults = sum(eachslice(genotype_counts[:, :, :, 3:5,:], dims = 4))
    pop_sizes = sum(eachslice(genotype_counts[:, :, :, 3:5,:], dims = (4,5)))
    genotype_freqs = adults ./ pop_sizes

    allele_freqs = genotype_freqs[:, :, :, 3] .+ .5genotype_freqs[:, :, :, 2]
    #=
    mins = minimum.(eachslice(allele_freqs, dims = (1,2)))

    maxs = maximum.(eachslice(allele_freqs, dims = (1,2)))

    allele_freqs_normalized = (allele_freqs .- mins) ./(maxs .- mins)

    if measure_type == "sum_pq"
        measure_value = sum(eachslice(allele_freqs_normalized .* (1 .- allele_freqs_normalized), dims = 3))
    else
        measure_value = 300.5 .- sum(eachslice(allele_freqs_normalized, dims = 3))
    end
    =#
    if measure_type == "sum_pq"
        measure_value = 4sum(eachslice(allele_freqs .* (1 .- allele_freqs), dims = 3))
    else
        measure_value = 150 .- sum(eachslice(allele_freqs, dims = 3))
    end
    mean_measure = mean(eachslice(measure_value, dims = 1))
    nan_percentile(x, p) = filter((x -> ~isnan(x)), x) |> (x -> isempty(x) ? NaN : percentile(x, p))
    lwr_measure = nan_percentile.(eachslice(measure_value, dims = 2), 2.5)
    upr_measure = nan_percentile.(eachslice(measure_value, dims = 2), 97.5)

    time_span = 2000
    time_point_is_tracked(t::Int64)::Bool = ((t in (time_span-10):time_span) || (t in 1:20:time_span)) 
    t = filter(time_point_is_tracked, 1:time_span)

    
    p = plot(
            t[t .% 10 .== 1], mean_measure[t .% 10 .== 1], 
            ribbon = (mean_measure .- lwr_measure, upr_measure .- mean_measure);
            kw...
        )

    if second_ylabel != ""
        plot!(
            twinx(p), 
            yticks = Vector{Float64}(), 
            ylabel = second_ylabel,
            yguidefontsize = 18, 
            margins = 0mm, 
            grid = true
        )
    end
    return p
end

let
files_subset = PlottingBackend.match_args_from_filename.(files) |> 
        @λ hcat(_...) |>
        x->(x[4,:] + x[5,:])./2 |> 
        @λ files[(x -> x in [-.5, .25, 1.]).(_)]

params = PlottingBackend.match_args_from_filename.(files_subset) |> 
    @λ hcat(_...)

dh = params[4,:] .- params[5,:]
h_bar = (params[4,:] .+ params[5,:])./2

files_subset = sort(zip(dh, files_subset) |> collect) |> @λ (x -> x[2]).(_)
let
    plots = [load_file_and_plot_measure(
                files_subset[i],
                "sum_pq"; 
                xlabel = (i >= 7 ? "time step" : ""), 
                ylabel = (i in [3,6,9] ? L"4∑ pq" : ""),
                ylims = (0,160),
                title = (i <= 3 ? L"\bar{h} = %$(reverse([1., .25, -.5])[i])" : ""),
                second_ylabel = (i ∈ [1,4,7] ? L"\Delta h = %$(Dict(1 => 0, 4 => 2, 7 => 4)[i])" : ""),
                right_margin = (i ∈ [1,4,7] ? 10mm : 0mm),
                left_margin = (i ∈ [3,6,9] ? 5mm : 0mm),
                bottom_margin = (i >= 7 ? 5mm : 0mm),
                titlefontsize = 18,
                guidefontsize = 16
            ) for i in [3,2,1,6,5,4,9,8,7]]

    p = plot(plots..., labels = "", size = (1000*sqrt(2), 1000))
    dir = "figures/convergence_analysis"
    savefig(joinpath(dir, "sum_pq_by_time_complex_model.pdf"))
end

let
    plots = [load_file_and_plot_measure(
                files_subset[i],
                "sum_p"; 
                xlabel = (i >= 7 ? "time step" : ""), 
                ylabel = (i in [3,6,9] ? L"150 - ∑ p" : ""),
                #ylims = (0,40),
                title = (i <= 3 ? L"\bar{h} = %$(reverse([1., .25, -.5])[i])" : ""),
                second_ylabel = (i ∈ [1,4,7] ? L"\Delta h = %$(Dict(1 => 0, 4 => 2, 7 => 4)[i])" : ""),
                right_margin = (i ∈ [1,4,7] ? 10mm : 0mm),
                left_margin = (i ∈ [3,6,9] ? 5mm : 0mm),
                bottom_margin = (i >= 7 ? 5mm : 0mm),
                titlefontsize = 18,
                guidefontsize = 16
            ) for i in [3,2,1,6,5,4,9,8,7]]

    p = plot(plots..., labels = "", size = (1000*sqrt(2), 1000))
    dir = "figures/convergence_analysis"
    savefig(joinpath(dir, "sum_p_by_time_complex_model.pdf"))
end
end

