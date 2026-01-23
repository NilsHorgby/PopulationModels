module Utils
using .Main.Initialisation
using Distributions: Poisson, pdf
using StatsBase: mean

export curry_gamete_production, calculate_allele_frequency, calculate_cline_width, predicted_allele_frequency, plot_populations, newtons_method, format_time, wieghted_moving_average,calculate_growth
function curry_gamete_production(f::Function, args...)::Function
    return (patch)->f(patch,args...)
end

function calculate_allele_frequency(patch::Patch)::Vector{Int64}
    number_of_AA::Int64 = sum(sum.(create_population(number_of_patches, individuals_per_patch)[1].males)   .==2) +
                          sum(sum.(create_population(number_of_patches, individuals_per_patch)[1].females) .==2)
    number_of_Aa::Int64 = sum(sum.(create_population(number_of_patches, individuals_per_patch)[1].males)   .==1) +
                          sum(sum.(create_population(number_of_patches, individuals_per_patch)[1].females) .==1)
    number_of_aa::Int64 = sum(sum.(create_population(number_of_patches, individuals_per_patch)[1].males)   .==0) +
                          sum(sum.(create_population(number_of_patches, individuals_per_patch)[1].females) .==0)
    return [number_of_AA,number_of_Aa,number_of_aa]
end

function calculate_cline_width(selection_cofficient::Float64, dispersal_distance::Float64)
    return dispersal_distance/sqrt(selection_cofficient/3)
end
function calculate_cline_width(input::Tuple{Float64,Float64})
    selection_cofficient, dispersal_distance = input
    return dispersal_distance/sqrt(selection_cofficient/3)
end

function calculate_growth(l1,l2,size)
    pdf_1 = pdf(Poisson(l1),0:size)
    pdf_2 = pdf(Poisson(l2),0:size)
    p_1_eq_n = pdf_1
    p_2_ge_n = [sum(pdf_1[n .<= 0:size]) for n in 0:size]
    p_2_eq_n = pdf_1
    p_1_ge_n = [sum(pdf_1[n .< 0:size]) for n in 0:size]
    p = p_1_eq_n .* p_2_ge_n .+ p_2_eq_n .* p_1_ge_n
    
    return p,sum(p .* collect(0:size))
end

function predicted_allele_frequency(x::Real, selection_cofficient::Real, dispersal_distance::Real)::Float64
    if x >= 0
        return -1/2 + 3/2 * tanh(sqrt(selection_cofficient/(2*dispersal_distance^2))*x+ atanh(sqrt(2/3)))^2
    else
        return 3/2 - 3/2 * tanh(-sqrt(selection_cofficient/(2*dispersal_distance^2))*x + atanh(sqrt(2/3)))^2
    end
end

function plot_populations(populations::Vector{Vector{Patch}},s::Float64,l::Float64,number_of_patches::Int64,individuals_per_patch::Int64, n_runs::Int64)
    frequencies = get_allele_frequencies.(populations)
    print(number_of_patches)
    p = plot()
    plot!(p, frequencies,linestyle = :dashdot, color = "gray", label = "")
    plot!(p, mean.(collect(eachrow(reduce(hcat, frequencies)))), 
        title = "Allele frequency in Simple Model, mean of $n_runs runs\n s = $s, l = $l, N = $individuals_per_patch",
        xlabel = "Patch",
        ylabel = "Allele frequency",
        line = (3,:black,:dashdot),
        label = "Mean Observed Allele Frequencies")
    actuall_l = std(round.(rand(Normal(0,l),100000)))
    predicted_frequencies = [predicted_allele_frequency(i,s,actuall_l,number_of_patches) for i in range(1,number_of_patches,length = 1000)]
    plot!(p, range(1,Int(number_of_patches),length = 1000),predicted_frequencies,
        label = "Predicted allele frequencies",
        line=(3,:red))
    return p
end

function format_time(time_s::Float64)::String
    if isnan(time_s)
        return "NaN"
    else
        hours = floor(Int,time_s/3600)
        minutes = floor(Int,(time_s - hours*3600)/60)
        seconds = round(Int,time_s%60)
        return "$hours:$minutes:$seconds"
    end
end
#Find f(x, args...) = 0 specificaly for 
#f(...) = 2 * sqrt(2) * x * F * e^(r_m * (1-x/K))-1-x

function newtons_method(start_x, F, r_m, K,S,m)
    f(x) = S*x*F*exp(r_m * (1-x/K))+S*K+2m-2*x
    f_prime(x) = S*F*(1-x*r_m/K)*exp(r_m*(1-x/K))-2
    xi = start_x
    for i=1:1000
        xi -= 0.1*f(xi)/f_prime(xi)
    end
    return xi
end

function wieghted_moving_average(arr::AbstractArray)
    moving_average::Vector{Float64} = []
    moving_std::Vector{Float64} = []
    window_size = 10
    arr_length = size(arr)[2]
    for i in 1+window_size:arr_length-window_size
        lower_bound = (i <= window_size) ? 1 : i - window_size
        upper_bound = (arr_length < i + window_size  ) ? arr_length : i + window_size
        window_elems = arr[:, lower_bound:upper_bound ]
        window_mean  = mean(window_elems)
        
        weights = vcat(1:window_size, window_size+1:-1:1) ./ mean(vcat(1:window_size, window_size+1:-1:1))
        window_std = sqrt(mean(((window_elems' .- window_mean)).^2 .* weights ))
        push!(moving_average, mean(window_elems'.*weights))
        push!(moving_std, window_std)
    end
    return moving_average,moving_std
end
end