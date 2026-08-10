#===========================
FILE TO PREDICT ω REQUIRED 
FOR 95% PROBABILITY OF 
HAVING A TRANSIENT INFECTION
===========================#

#=
Section 1: Loading the required packages and files
=#

using CairoMakie, XLSX, CSV, DataFrames, LsqFit
using Statistics, DifferentialEquations, Random
using Distributions, Loess
Random.seed!(18431);
CairoMakie.activate!(type="svg")
size_cm = (6.0, 6.0);
size_pt = 38 .* size_cm;
set_theme!(Theme(font = "Arial"))

# Read the parameters file
# Parameter order (Total 13): β, η, ϕᵥ_exp, dᵢ, αₑ, αₓ_exp, θₑ_exp, dₓ, τ, ϕₓ_exp, E0_exp, V0_exp, X0_exp
df_param = DataFrame(CSV.File("params_bestfit_pop.csv"));

# Model function
function model_1_omega!(du, u, p, t)
	V, E, X = u; # Variables
	β, η, ϕᵥ_exp, dᵢ, αₑ, αₓ_exp, θₑ_exp, dₓ, τ, ϕₓ_exp, E0_exp, V0_exp, X0_exp, ω = p; # Parameters
	ϕᵥ = 10^(ϕᵥ_exp); αₓ = 10^(αₓ_exp);
    θₑ = 10^(θₑ_exp); ϕₓ = 10^(ϕₓ_exp);
    λₓ = (10^(X0_exp))*dₓ; n = 4;

    if V > 1E-4
        if t <= τ
            slp_V = 0; slp_E = 0; slp_X = 0;
        else
            slp_V = β*V*(1 - η*(V)/(ϕᵥ + V))*((ϕₓ^n)/(ϕₓ^n + X^n)) - E*V - dᵢ*V;
            slp_E = αₑ*E*V/(θₑ + V);
            slp_X = ω*λₓ + αₓ*V - dₓ*X;
        end
    else
        slp_V = 0; slp_E = 0; slp_X = 0;
    end

	du[1] = dV = slp_V;
	du[2] = dE = slp_E;
	du[3] = dX = slp_X;
end

#=
Section 2: Define the vectors to store results of the calculations and perform calculations
=#

ω_list = vcat(10:10:100, 200:200:1000);
n = 50_000; # Number of samples
idx_sustained_vec = zeros(length(ω_list)); # Vector to store the number of sustained infections
idx_transient_vec = zeros(length(ω_list)); # Vector to store the number of transient infections

for j = 1:1:length(ω_list)
    # Variables to save the data
    time_vec = 0.0:0.5:20.0; tspan = (0.0, 20.0);
    sol_V = zeros(n,length(time_vec));
    sol_E = zeros(n,length(time_vec));
    sol_X = zeros(n,length(time_vec));
    idx_sustained = 0;
    idx_transient = 0;

    # Vector of ω
    ω = ω_list[j]; ω_vec = ω.*ones(n);

    # Solve the model
    for i = 1:1:n
        # Get the parameter and initial condition vectors
        curr_p    = Vector{Float64}(df_param[i,1:13])
        curr_p    = vcat(curr_p, ω_vec[i]);
        init_vec  = [10.0^(df_param[i,12]), 10.0^(df_param[i,11]), 10.0^(df_param[i,13])]
        curr_p[13] = curr_p[13]

        # Solve the model with a callback integrated with enhanced innate immune responses
        prob = ODEProblem(model_1_omega!,init_vec,tspan,curr_p)
        soln = solve(prob, DP5(), saveat = 0.5,isoutofdomain=(u,p,t)->any(x->x<0,u))

        # Extract the required values and save them
        sol_V[i,:] .= log10.(max.(soln[1, :], vec((1e-6)*ones(1,length(time_vec)))))
        sol_E[i,:] .= soln[2,:]
        sol_X[i,:] .= log10.(max.(soln[3, :], vec((1e-4)*ones(1,length(time_vec)))))

        if mod(i, 10_000) == 0
            println(i)
        end

        # Counting the number of sustained and transient infections
        tmp_mat = hcat(sol_V[i,3:end], time_vec[3:end]); tmp_mat = tmp_mat[tmp_mat[:, 1] .≥ 3.0, :];
        if size(tmp_mat)[1] == 0;
            idx_transient += 1; # Transient infection
        elseif size(tmp_mat)[1] == 1
            idx_transient += 1; # Transient infection
        elseif size(tmp_mat)[1] == 2
            if tmp_mat[1,2] != 0.5 + tmp_mat[2,2]
                idx_transient += 1; # Transient infection
            else
                idx_sustained += 1; # Sustained infection
            end
        else
            idx_sustained += 1; # Sustained infection
        end
    end
    println("Completed ω = "*string(ω_list[j]))
    idx_sustained_vec[j] = idx_sustained;
    idx_transient_vec[j] = idx_transient;
end

#=
Section 3: Fit the fraction of transiently infected individuals to a Hill function
=#

# Define the model
ψ_thres = 0.95;
@. sat(x, p) = (exp(p[1] + p[2]*x))/(1 + exp(p[1] + p[2]*x)); # y = (exp(a1 + a2*x))/(1 + exp(a1 + a2*x))
p0 = [1.5, 1.5]; # Initial guesses for the parameters
fit_to_data = curve_fit(sat, log10.(ω_list), idx_transient_vec./(idx_transient_vec .+ idx_sustained_vec), p0);
a1 = coef(fit_to_data)[1]; a2 = coef(fit_to_data)[2];
@. fit_model(x) = (exp(a1 + a2*x))/(1 + exp(a1 + a2*x)); # Final fit model
x_thres = (1/a2)*(log(ψ_thres/(1 - ψ_thres)) - a1);

# Obtain the fit confidence interval
intrvl = confidence_interval(fit_to_data, 0.05);
l_lim_a1 = intrvl[1][1]; r_lim_a1 = intrvl[1][2];
l_lim_a2 = intrvl[2][1]; r_lim_a2 = intrvl[2][2];
intrvl_dist_a1 = Uniform(l_lim_a1, r_lim_a1);
intrvl_dist_a2 = Uniform(l_lim_a2, r_lim_a2);
CI_params_a1 = rand(intrvl_dist_a1, 1_000);
CI_params_a2 = rand(intrvl_dist_a2, 1_000);
plt_x = 0.0:0.01:3.0;
CI_estims = zeros(length(CI_params_a1), length(plt_x));

for i = 1:1:length(CI_params_a1)
    @. CI_fit_model(x) = (exp(CI_params_a1[i] + CI_params_a2[i]*x))/(1 + exp(CI_params_a1[i] + CI_params_a2[i]*x));
    CI_estims[i,:] .= CI_fit_model(plt_x);
end

l_CI_estims = minimum(CI_estims, dims = 1);
r_CI_estims = maximum(CI_estims, dims = 1);

#=
Section 4: Plot
=#

fig = Figure(resolution = size_pt, fontsize=12);
x_lim  = [-0.2, 3.2];
x_tick = [0, 1, 2, 3];
y_lim  = [0.0, 1.02];
y_tick = [0, 0.5, 1];

ax = Axis(fig[1, 1], titlecolor = :black, spinewidth = 1, xtickwidth = 1, ytickwidth = 1, xticks = x_tick, yticks = y_tick, titlefont = "C:/Windows/Fonts/arialbd.ttf");
hidexdecorations!(ax, ticks = false, ticklabels = false);
hideydecorations!(ax, ticks = false, ticklabels = false);
hidespines!(ax, :t, :r);
ax.xtrimspine = true; # ax.ytrimspine = true;

band!(ax, plt_x, vec(l_CI_estims), vec(r_CI_estims), color = (:grey, 0.5));
lines!(ax, plt_x, fit_model(plt_x), color = :black, linewidth = 2);
scatter!(ax, log10.(ω_list), idx_transient_vec./(idx_transient_vec .+ idx_sustained_vec), markersize = 8, color = :thistle, strokewidth = 1, strokecolor = :black);
hlines!(ψ_thres, xmax = [x_thres/x_lim[2]], color = :green, linewidth = 1);
vlines!(x_thres, ymax = [fit_model(x_thres)], color = :green, linewidth = 1);
scatter!(ax, x_thres, fit_model(x_thres), markersize = 12, marker = :rect, color = :green, strokewidth = 1, strokecolor = :black);

xlims!(ax, x_lim);
ylims!(ax, y_lim);
fig
save("plot_95_transient.png", fig, px_per_unit = 6)
