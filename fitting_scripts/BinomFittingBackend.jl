
module Backend
#this function fits a file and saves a csv with using Optim
using JLD2
using CSV, DataFrames
using StatsBase
using Optim
using Plots
using LambdaFn
using Distributions
using LinearAlgebra
using ForwardDiff
using ADTypes
# =============================
# === Likelihood functions ===
# =============================

function calculate_neg_ll_binomial(observed_allele_freqs, expected_phenotypes, N)
    counts = round.(Int, N .* observed_allele_freqs)
    # Ensure valid count range [0, N]
    counts = clamp.(counts, 0, N)
    return -sum(logpdf.(Binomial.(N, expected_phenotypes), counts))
end

begin #simple clines
    function no_cline_binomial(
        obeserved_phenotypes,
        positions, #Unused, kept to be consistent with the other functions
        N,
        expected_phenotype,
    )
        expected_phenotype = clamp(expected_phenotype, eps(), 1 - eps())
        return calculate_neg_ll_binomial(obeserved_phenotypes, expected_phenotype, N)
    end
    function linear_cline_binomial(
        obeserved_phenotypes,
        positions,
        N,
        crab_side_frequency,
        wave_side_frequency,
    )
        #straight line between min and max position
        expected_phenotypes =
            (positions .- minimum(positions)) ./
            (maximum(positions) - minimum(positions)) |>
            @λ crab_side_frequency .+ (wave_side_frequency - crab_side_frequency) .* (_)
        expected_phenotypes = clamp.(expected_phenotypes, eps(), 1 - eps())
        return calculate_neg_ll_binomial(obeserved_phenotypes, expected_phenotypes, N)
    end
end



# Standard logistic cline
standard_cline(relative_positions, cline_width) =
    1 / (1 + exp(-4 * (relative_positions) / cline_width))

begin #symmetric_cline
    function symmetric_cline(
        positions,
        cline_center,
        cline_width,
        crab_side_frequency,
        wave_side_frequency,
    )

        relative_positions = positions .- cline_center
        expected_phenotypes =
            standard_cline.(relative_positions, cline_width) |>
            @λ crab_side_frequency .+ (wave_side_frequency - crab_side_frequency) .* (_)

        # sanity check
        @assert all(.~isnan.(expected_phenotypes)) "NaNs detected in cline"

        return expected_phenotypes
    end


    function symmetric_cline_binomial(
        observed_allele_freqs,
        positions,
        N,
        cline_center,
        cline_width,
        crab_side_frequency,
        wave_side_frequency,
    )

        expected_phenotypes = symmetric_cline(
            positions,
            cline_center,
            cline_width,
            crab_side_frequency,
            wave_side_frequency,
        )

        # keep probabilities strictly inside (0,1)
        expected_phenotypes = clamp.(expected_phenotypes, eps(), 1 - eps())

        return calculate_neg_ll_binomial(observed_allele_freqs, expected_phenotypes, N)
    end
end

begin #assymetric_cline
    function asymmetric_cline(
        positions,
        cline_center,
        cline_width_crab_side,
        cline_width_wave_side,
        crab_side_frequency,
        wave_side_frequency,
    )

        relative_positions = positions .- cline_center

        expected_phenotypes =
            vcat(
                standard_cline.(
                    relative_positions[relative_positions .<= 0],
                    cline_width_crab_side,
                ),
                standard_cline.(
                    relative_positions[relative_positions .> 0],
                    cline_width_wave_side,
                ),
            ) |>
            @λ crab_side_frequency .+ (wave_side_frequency - crab_side_frequency) .* (_)
        return expected_phenotypes
    end
    function asymmetric_cline_binomial(
        observed_allele_freqs,
        positions,
        N,
        cline_center,
        cline_width_crab_side,
        cline_width_wave_side,
        crab_side_frequency,
        wave_side_frequency,
    )
        expected_phenotypes = asymmetric_cline(
            positions,
            cline_center,
            cline_width_crab_side,
            cline_width_wave_side,
            crab_side_frequency,
            wave_side_frequency,
        )

        # keep probabilities strictly inside (0,1)
        expected_phenotypes = clamp.(expected_phenotypes, eps(), 1 - eps())

        return calculate_neg_ll_binomial(observed_allele_freqs, expected_phenotypes, N)

    end
end

begin #left_tail_cline
    expit(x) = 1/(1+exp(-x))

    function left_tail_cline(
        positions,
        cline_center,
        cline_width,
        crab_side_frequency,
        wave_side_frequency,
        d_left,
        t_left,
    )
        relative_positions = positions .- cline_center
        right_side_cline =
            standard_cline.(relative_positions[relative_positions .>= -d_left], cline_width)
        z = 4*d_left/cline_width
        A = expit(-z)
        K = t_left*(1-A)
        left_side_cline =
            A .* exp.(
                K .*
                (z .+ (4/cline_width) .* relative_positions[relative_positions .< -d_left]),
            )
        expected_allele_frequencies =
            vcat(left_side_cline, right_side_cline) |>
            @λ crab_side_frequency .+ (wave_side_frequency - crab_side_frequency) .* (_)

        return expected_allele_frequencies
    end
    function left_tail_cline_binomial(
        observed_allele_freqs,
        positions,
        N,
        cline_center,
        cline_width,
        crab_side_frequency,
        wave_side_frequency,
        d_left,
        t_left,
    )
        expected_phenotypes = left_tail_cline(
            positions,
            cline_center,
            cline_width,
            crab_side_frequency,
            wave_side_frequency,
            d_left,
            t_left,
        )

        # keep probabilities strictly inside (0,1)
        expected_phenotypes = clamp.(expected_phenotypes, eps(), 1 - eps())

        return calculate_neg_ll_binomial(observed_allele_freqs, expected_phenotypes, N)
    end
end

begin #right_tail_cline
    function right_tail_cline(
        positions,
        cline_center,
        cline_width,
        crab_side_frequency,
        wave_side_frequency,
        d_right,
        t_right,
    )

        relative_positions = positions .- cline_center
        left_side_cline =
            standard_cline.(relative_positions[relative_positions .<= d_right], cline_width)
        z = 4*d_right/cline_width
        A = expit(-z)
        K = t_right*(1-A)
        right_side_cline =
            1 .-
            A .* exp.(
                K .*
                (z .- (4/cline_width) .* relative_positions[relative_positions .> d_right]),
            )
        expected_phenotypes =
            vcat(left_side_cline, right_side_cline) |>
            @λ crab_side_frequency .+ (wave_side_frequency - crab_side_frequency) .* (_)
        return expected_phenotypes
    end

    function right_tail_cline_binomial(
        observed_allele_freqs,
        positions,
        N,
        cline_center,
        cline_width,
        crab_side_frequency,
        wave_side_frequency,
        d_right,
        t_right,
    )
        expected_phenotypes = right_tail_cline(
            positions,
            cline_center,
            cline_width,
            crab_side_frequency,
            wave_side_frequency,
            d_right,
            t_right,
        )

        # keep probabilities strictly inside (0,1)
        expected_phenotypes = clamp.(expected_phenotypes, eps(), 1 - eps())

        return calculate_neg_ll_binomial(observed_allele_freqs, expected_phenotypes, N)
    end
end

begin #both_tail_cline
    function both_tail_cline(
        positions,
        cline_center,
        cline_width,
        d_left,
        t_left,
        d_right,
        t_right,
    )

        relative_positions = positions .- cline_center
        expected_phenotypes = Vector(undef, length(relative_positions))
        center_mask = (-d_left .<= relative_positions .<= d_right)
        expected_phenotypes[center_mask] .=
            standard_cline.(relative_positions[center_mask], cline_width)
        zr = 4*d_right/cline_width
        Ar = expit(-zr)
        Kr = t_right * (1 - Ar)
        zl = 4*d_left/cline_width
        Al = 1/(1+exp(zl))
        Kl = t_left*(1-Al)
        right_side_mask = d_right .< relative_positions
        left_side_mask = relative_positions .< -d_left
        expected_phenotypes[right_side_mask] .=
            1 .-
            Ar .* exp.(Kr .* (zr .- (4/cline_width) .* relative_positions[right_side_mask]))
        expected_phenotypes[left_side_mask] .=
            Al .* exp.(Kl .* (zl .+ (4/cline_width) .* relative_positions[left_side_mask]))
        return expected_phenotypes
    end
    function both_tail_cline_binomial(
        observed_allele_freqs,
        positions,
        N,
        cline_center,
        cline_width,
        d_left,
        t_left,
        d_right,
        t_right,
    )
        expected_phenotypes = both_tail_cline(
            positions,
            cline_center,
            cline_width,
            d_left,
            t_left,
            d_right,
            t_right,
        )

        # keep probabilities strictly inside (0,1)
        expected_phenotypes = clamp.(expected_phenotypes, eps(), 1 - eps())

        return calculate_neg_ll_binomial(observed_allele_freqs, expected_phenotypes, N)
    end
end



# =============================
# === Optimization step ===
# =============================


function fit_model_and_calculate_AIC(
    model,
    observed_allele_freqs,
    positions,
    N,
    lower_bounds,
    upper_bounds,
    initial_params,
)
    # Define the objective function
    objfun(x) = model(clamp.(observed_allele_freqs, eps(), 1.0-eps()), positions, N, x...)
    results = optimize(
        objfun,
        lower_bounds,
        upper_bounds,
        initial_params,
        Fminbox(LBFGS());
        autodiff = ADTypes.AutoForwardDiff(),
    )
    # The standard errors of the parameters can be calculated using the hessian

    hessian = ForwardDiff.hessian(objfun, results.minimizer)
    if ~any(isnan.(hessian)) && ~any(isinf.(hessian)) && ~any(hessian .< 0)
        stderr = sqrt.(diag(inv(hessian)))
    else
        stderr = fill(NaN, length(initial_params))
    end
    fitted_params = Optim.minimizer(results)

    n_params = length(fitted_params)
    log_likelyhood = -objfun(fitted_params)

    model_name = Dict(
        no_cline_binomial => "no_cline",
        linear_cline_binomial => "linear_cline",
        symmetric_cline_binomial => "symmetric_cline",
        asymmetric_cline_binomial => "asymmetric_cline",
        right_tail_cline_binomial => "right_tail_cline",
        left_tail_cline_binomial => "left_tail_cline",
        both_tail_cline_binomial => "both_tail_cline",
    )
    return (
        model = model_name[model],
        log_likelyhood = log_likelyhood,
        AIC = 2*n_params - 2*log_likelyhood,
        fitted_params = fitted_params,
        stderr_params = stderr,
    )
end
#=

=#

function find_best_model(observed_allele_freqs, N, complexity_punishment)
    positions = collect(1:300)

    initial_c = 150.5
    initial_w = 3.0

    initial_parameters = (
        no_cline = [0.5],
        linear_cline = [0.51, 0.49],
        symmetric_cline = [initial_c, initial_w, 0.001, 0.1],
        assymetric_cline = [initial_c, initial_w, initial_w, 0.001, 0.1],
        left_tail_cline = [initial_c, initial_w, 0.001, 0.1, 3.0, 0.999],
        right_tail_cline = [initial_c, initial_w, 0.001, 0.1, 3.0, 0.999],
        both_tail_cline = [initial_c, initial_w, initial_w, 0.999, 3.0, 0.999],
    )

    lower_bounds = (
        no_cline = [0.00001],
        linear_cline = [0.00001, 0.00001],
        symmetric_cline = [0.00001, 0.00001, 0.00001, 0.00001],
        assymetric_cline = [0.00001, 0.00001, 0.00001, 0.00001, 0.001],
        left_tail_cline = [0.00001, 0.00001, 0.00001, 0.00001, 0.00001, 0.00001],
        right_tail_cline = [0.00001, 0.00001, 0.00001, 0.00001, 0.00001, 0.00001],
        both_tail_cline = [0.00001, 0.00001, 0.00001, 0.00001, 0.00001, 0.00001],
    )

    upper_bounds = (
        no_cline = [0.9999],
        linear_cline = [0.9999, 0.9999],
        symmetric_cline = [300.0, 100.0, 0.9999, 0.9999],
        assymetric_cline = [300.0, 100.0, 100.0, 0.9999, 0.9999],
        left_tail_cline = [300.0, 100.0, 0.9999, 0.9999, 100.0, 100.0],
        right_tail_cline = [300.0, 100.0, 0.9999, 0.9999, 100.0, 100.0],
        both_tail_cline = [300.0, 100.0, 100.0, 100.0, 100.0, 100.0],
    )
    #We might want to invert the cline if it is decreasing
    res_no_cline = fit_model_and_calculate_AIC(
        no_cline_binomial,
        observed_allele_freqs,
        positions,
        N,
        lower_bounds.no_cline,
        upper_bounds.no_cline,
        initial_parameters.no_cline,
    )

    res_linear = fit_model_and_calculate_AIC(
        linear_cline_binomial,
        observed_allele_freqs,
        positions,
        N,
        lower_bounds.linear_cline,
        upper_bounds.linear_cline,
        initial_parameters.linear_cline,
    )

    if res_no_cline.AIC < (res_linear.AIC + complexity_punishment)
        return res_no_cline
    end

    res_sy = fit_model_and_calculate_AIC(
        symmetric_cline_binomial,
        observed_allele_freqs,
        positions,
        N,
        lower_bounds.symmetric_cline,
        upper_bounds.symmetric_cline,
        initial_parameters.symmetric_cline,
    )
    if res_linear.AIC < (res_sy.AIC + complexity_punishment)
        return res_linear
    end

    res_as = fit_model_and_calculate_AIC(
        asymmetric_cline_binomial,
        observed_allele_freqs,
        positions,
        N,
        lower_bounds.assymetric_cline,
        upper_bounds.assymetric_cline,
        initial_parameters.assymetric_cline,
    )
    if res_sy.AIC < (res_as.AIC + complexity_punishment)
        return res_sy
    end

    res_left_tail = fit_model_and_calculate_AIC(
        left_tail_cline_binomial,
        observed_allele_freqs,
        positions,
        N,
        lower_bounds.left_tail_cline,
        upper_bounds.left_tail_cline,
        initial_parameters.left_tail_cline,
    )
    if res_as.AIC < (res_left_tail.AIC + complexity_punishment)
        return res_as
    end

    res_right_tail = fit_model_and_calculate_AIC(
        right_tail_cline_binomial,
        observed_allele_freqs,
        positions,
        N,
        lower_bounds.right_tail_cline,
        upper_bounds.right_tail_cline,
        initial_parameters.right_tail_cline,
    )
    if res_left_tail.AIC < res_right_tail.AIC
        return res_left_tail
    end

    res_both_tail = fit_model_and_calculate_AIC(
        both_tail_cline_binomial,
        observed_allele_freqs,
        positions,
        N,
        lower_bounds.both_tail_cline,
        upper_bounds.both_tail_cline,
        initial_parameters.both_tail_cline,
    )
    if res_right_tail.AIC < (res_both_tail.AIC + complexity_punishment)
        return res_right_tail
    end
    return res_both_tail
end
#=
This function fits a file and saves a csv with the MLE cline parameters.
This method of the fit_file function is for when the number of individuals per patch is constant
=#

function fit_file(dir::AbstractString, file::AbstractString, N::Int)
    @assert isdir(dir) "$(joinpath(pwd(),dir))"
    println("Fitting $file")
    out_file = joinpath(dir, "fitted_binom_"*file[1:(end-3)]*"jld2")

    if isfile(out_file) && all(.~isnan.(load_object(out_file).AIC))
        println("Skipping Fitting $file")
        return
    end
    df = CSV.read(joinpath(dir, file), DataFrame)

    @assert (df[:, 8:end] .* N .- round.(df[:, 8:end] .* N) |> Matrix |> @λ all(_ .< 0.001)) "N has the incorrect size"

    fitted_df = DataFrame(
        model = fill("", length(df[:, 1])),
        log_likelyhood = fill(NaN, length(df[:, 1])),
        AIC = fill(NaN, length(df[:, 1])),
        fitted_params = fill(Float64[], length(df[:, 1])),
        stderr_params = fill(Float64[], length(df[:, 1])),
    )
    #n_left = sum(isnan.(fitted_df.AIC))
    Threads.@threads for i = 1:length(df[:, 1])
        if isnan(fitted_df.AIC[i])
            print("Fitting cline #$i: ")
            fitted_df[i, :] = find_best_model(Vector(df[i, 8:end]), N, 10)
            #n_left -= 1
            println("Fitted cline #$i")

        end
    end
    fitted_df = hcat(df[:, 1:7], fitted_df)

    JLD2.save_object(out_file, fitted_df)
    return
end
#=
This method of the fit_file function is for when the number of individuals per patch is variable
=#
function fit_file(dir::AbstractString, file::AbstractString, N::DataFrame)
    @assert isdir(dir) "$dir does not exist"
    println("Fitting $file")
    out_file = joinpath(dir, "fitted_binom_"*file[1:(end-3)]*"jld2")

    if isfile(out_file) && all(.~isnan.(load_object(out_file).AIC))
        println("Skipping Fitting $file")
        return
    end
    df = CSV.read(joinpath(dir, file), DataFrame)
    @assert (
        df[:, 8:end] .* N[:, 8:end] .- round.(df[:, 8:end] .* N[:, 8:end]) |>
        Matrix |>
        @λ all(_ .< 0.001)
    ) "Some N have the incorrect size"


    fitted_df = DataFrame(
        model = fill("", length(df[:, 1])),
        log_likelyhood = fill(NaN, length(df[:, 1])),
        AIC = fill(NaN, length(df[:, 1])),
        fitted_params = fill(Float64[], length(df[:, 1])),
        stderr_params = fill(Float64[], length(df[:, 1])),
    )

    #n_left = sum(isnan.(fitted_df.AIC))
    Threads.@threads for i = 1:length(df[:, 1])
        if isnan(fitted_df.AIC[i])
            print("Fitting cline #$i:")
            fitted_df[i, :] = find_best_model(Vector(df[i, 8:end]), Vector(N[i, 8:end]), 10)
            #n_left -= 1
            println("Fitted cline #$i")
        end
    end
    fitted_df = hcat(df[:, 1:7], fitted_df)
    save_object(joinpath(dir, "fitted_binom_"*file[1:(end-3)]*"jld2"), fitted_df)
end


function fit_dataframe(df::DataFrame, N::Int)
    @assert (df[:, 8:end] .* N .- round.(df[:, 8:end] .* N) |> Matrix |> @λ all(_ .< 0.001)) "N has the incorrect size"

    fitted_df = DataFrame(
        model = fill("", length(df[:, 1])),
        log_likelyhood = fill(NaN, length(df[:, 1])),
        AIC = fill(NaN, length(df[:, 1])),
        fitted_params = fill(Float64[], length(df[:, 1])),
        stderr_params = fill(Float64[], length(df[:, 1])),
    )
    #n_left = sum(isnan.(fitted_df.AIC))
    Threads.@threads for i = 1:length(df[:, 1])
        if isnan(fitted_df.AIC[i])
            print("Fitting cline #$i: ")
            fitted_df[i, :] = find_best_model(Vector(df[i, 8:end]), N, 10)
            #n_left -= 1
            println("Fitted cline #$i")

        end
    end
    return hcat(df[:, 1:7], fitted_df)
end

function fit_dataframe(df::DataFrame, N::DataFrame)
    @assert (
        df[:, 8:end] .* N[:, 8:end] .- round.(df[:, 8:end] .* N[:, 8:end]) |>
        Matrix |>
        @λ all(_ .< 0.001)
    ) "Some N have the incorrect size"

    fitted_df = DataFrame(
        model = fill("", length(df[:, 1])),
        log_likelyhood = fill(NaN, length(df[:, 1])),
        AIC = fill(NaN, length(df[:, 1])),
        fitted_params = fill(Float64[], length(df[:, 1])),
        stderr_params = fill(Float64[], length(df[:, 1])),
    )

    #n_left = sum(isnan.(fitted_df.AIC))
    Threads.@threads for i = 1:length(df[:, 1])
        if isnan(fitted_df.AIC[i])
            print("Fitting cline #$i:")
            fitted_df[i, :] = find_best_model(Vector(df[i, 8:end]), Vector(N[i, 8:end]), 10)
            #n_left -= 1
            println("Fitted cline #$i")
        end
    end
    return hcat(df[:, 1:7], fitted_df)
end
#This function calculates the allele frequency at the cline center, given a model 
function calculate_center_p(model::String, params::Vector)
    if model == "symmetric_cline"
        return symmetric_cline([params[1]], params...)[1]
    elseif model == "asymmetric_cline"
        return asymmetric_cline([params[1]], params...)[1]
    elseif model == "left_tail_cline"
        return left_tail_cline([params[1]], params...)[1]
    elseif model == "right_tail_cline"
        return right_tail_cline([params[1]], params...)[1]
    elseif model == "both_tail_cline"
        return both_tail_cline([params[1]], params...)[1]
    elseif model in ["linear_cline", "no_cline"]
        return 150.5 #for the linear cline and non-cline cline, due to the specific implementation 150.5 is the only reasonable cline center
    else
        throw("model $model is unimplemented")
    end
end

#=
This function calculates the "adjusted width"
This measure for width is scaled with the cline height.
When the cline model is assymetric, there is a discontinuity in the derivative at the cline center.
The adjusted width for this case is defined as:
  h_w * c_w + h_c * c_c
  h_w = p_max - p_centre
  h_c = p_centre - p_min 
Where c_w and c_c is the wave and crab side heights, respectively. 
h_w is the wave-side height, and h_c is the crab side height. 
h_w is the diffrence between the allele frequency at the cline centre p_centre, 
and the maximum allele frequency p_max. 
h_c is the diffrence between the minimum allele frequency p_min, 
and the allele frequency at the cline centre p_centre.
=#

function calculated_adjusted_width(row)
    #(df.p_centre .- df.crab) .* df.Width_crab + (df.wave .- df.p_centre) .* df.Width_wave
    if row.model == "asymmetric_cline"
        width_crab = row.fitted_params[2]
        width_wave = row.fitted_params[3]
        crab_side_frequency = row.fitted_params[4]
        wave_side_frequency = row.fitted_params[5]
        return abs(
            (row.p_centre - crab_side_frequency) .* width_crab +
            (wave_side_frequency - row.p_centre) .* width_wave,
        )
    elseif (row.model == "symmetric_cline") | (row.model == "left_tail_cline") |
           (row.model == "right_tail_cline")
        crab_side_frequency = row.fitted_params[3]
        wave_side_frequency = row.fitted_params[4]
        return row.fitted_params[2] * abs(crab_side_frequency - wave_side_frequency)
    elseif row.model == "both_tail_cline"
        crab_side_frequency = both_tail_cline([-100], row.fitted_params...)[1]
        wave_side_frequency = both_tail_cline([1000], row.fitted_params...)[1]
        return row.fitted_params[2] * abs(crab_side_frequency - wave_side_frequency)
    elseif row.model == "linear_cline"
        crab_side_frequency = row.fitted_params[1]
        wave_side_frequency = row.fitted_params[2]
        return 1. # the slope is (crab_side_frequency - wave_side_frequency), so the inverse of the slope will be 1/(crab_side_frequency - wave_side_frequency), multiplied by the hieght and it will simplify to 1
    elseif row.model == "no_cline"
        return NaN # no-cline assumes the allele frequencies are constant, so the slope is 0, thereby the width is undefiened 
    else
        throw("model $model is unimplemented")
    end
end

function calculated_crab_side_frequency(row)
    #(df.p_centre .- df.crab) .* df.Width_crab + (df.wave .- df.p_centre) .* df.Width_wave
    if row.model == "asymmetric_cline"
        crab_side_frequency = row.fitted_params[4]
        return crab_side_frequency
    elseif (row.model == "symmetric_cline") | (row.model == "left_tail_cline") |
           (row.model == "right_tail_cline")
        crab_side_frequency = row.fitted_params[3]
        return crab_side_frequency
    elseif row.model == "both_tail_cline"
        crab_side_frequency = both_tail_cline([-100], row.fitted_params...)[1]
        return crab_side_frequency
    elseif row.model == "linear_cline"
        crab_side_frequency = row.fitted_params[1]
        return crab_side_frequency
    elseif row.model == "no_cline"
        crab_side_frequency = row.fitted_params[1]
        return crab_side_frequency
    else
        throw("model $(row.model) is unimplemented, row: $row")
    end
end

#=
This function loads a JLD2 file with the "raw" data output by the fit_file function, 
calculates the parameters to be used in the analysis,
and writes the result to disk as a CSV-file. 
=#
function write_to_csv(out_file_csv::String, out_file_jld::String)::Nothing
    fitted_df = load_object(out_file_jld)
    _length = length(fitted_df[:, 1])
    fitted_df.p_centre = [
        calculate_center_p(fitted_df.model[i], fitted_df.fitted_params[i]) for
        i = 1:_length
    ]

    df_out = DataFrame(
        Type = fitted_df.model,
        Centre = (x -> x[1]).(fitted_df.fitted_params),
        Width = (x -> x[1] in ["no_cline", "linear_cline", "asymmetric_cline"] ? NaN : x[2][2]).(
            zip(fitted_df.model, fitted_df.fitted_params),
        ),#the unadjusted width is only defined for the model where the width is one of the parameters of the model 
        Width_adjusted = calculated_adjusted_width.(eachrow(fitted_df)),
        crab_side_frequency = calculated_crab_side_frequency.(eachrow(fitted_df)),
        nll = -fitted_df.log_likelyhood,
    )

    CSV.write(out_file_csv, hcat(fitted_df[:, 1:7], df_out))
    return
end

function write_to_csv(out_file_csv::String, fitted_df::DataFrame)::DataFrame
    _length = length(fitted_df[:, 1])
    fitted_df.p_centre = [
        calculate_center_p(fitted_df.model[i], fitted_df.fitted_params[i]) for
        i = 1:_length
    ]

    df_out = DataFrame(
        Type = fitted_df.model,
        Centre = (x -> x[1]).(fitted_df.fitted_params),
        Width = (x -> x[1] == "asymmetric_cline" ? NaN : x[2][2]).(
            zip(fitted_df.model, fitted_df.fitted_params),
        ),
        Width_adjusted = calculated_adjusted_width.(eachrow(fitted_df)),
        crab_side_frequency = calculated_crab_side_frequency.(eachrow(fitted_df)),
        nll = -fitted_df.log_likelyhood,
    )

    CSV.write(out_file_csv, hcat(fitted_df[:, 1:7], df_out))
    return df_out
end
end
