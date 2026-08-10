#===========================
FILE TO ESTIMATE THE VIRAL 
LOAD DYNAMICS WITH CHANGING
OMEGA

ω = 100.0
===========================#

#=
Section 1: Loading the required packages and files
=#

using CairoMakie, XLSX, CSV, DataFrames, LsqFit
using Statistics, DifferentialEquations, Random
using Distributions, Loess
Random.seed!(18431);
CairoMakie.activate!(type="svg")
size_cm = (4.5, 4.5);
size_pt = 38 .* size_cm;
set_theme!(Theme(font = "Arial"))

#=
Section 2: Define the variables to save the metrics
=#

n = 50_000; # Number of samples
V_beg      = zeros(n);
V_end      = zeros(n);
V_dur      = zeros(n);
V_max      = zeros(n);
V_max_time = zeros(n);
E_1_time   = zeros(n);
E_10_time  = zeros(n);
E_50_time  = zeros(n);
E_90_time  = zeros(n);
E_max      = zeros(n);
X_AUC      = zeros(n);
X_max      = zeros(n);
X_max_time = zeros(n);
type_vec   = zeros(n);

#=
Section 3: Define the model and solve it for the different parameter combinations
=#

# Variables to save the data
time_vec = 0.0:0.5:20.0; tspan = (0.0, 20.0);
sol_V = zeros(n,length(time_vec));
sol_E = zeros(n,length(time_vec));
sol_X = zeros(n,length(time_vec));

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

# Mid-point integral function
function mid_point_int!(x, y)
    I = 0
    for m = 2:length(x)
        I += 0.5*(y[m] + y[m-1])*(x[m] - x[m-1])
    end
    return I
end

# Vectors of ω and tₑ
ω = 100.0; ω_vec = ω.*ones(n);

# Solve the model
for i = 1:1:n
    # Get the parameter and initial condition vectors
    curr_p    = Vector{Float64}(df_param[i,1:13])
    curr_p    = vcat(curr_p, ω_vec[i]);
    init_vec  = [10.0^(df_param[i,12]), 10.0^(df_param[i,11]), 10.0^(df_param[i,13])]

    # Solve the model with a callback integrated with enhanced innate immune responses
    prob = ODEProblem(model_1_omega!,init_vec,tspan,curr_p)
    soln = solve(prob, DP5(), saveat = 0.5,isoutofdomain=(u,p,t)->any(x->x<0,u))

    # Extract the required values and save them
    sol_V[i,:] .= log10.(max.(soln[1,:], vec((1e-6)*ones(1,length(time_vec)))))
    sol_E[i,:] .= soln[2,:]
    sol_X[i,:] .= log10.(soln[3,:])

    if mod(i, 1_000) == 0
        println(i)
    end
end

#=
Section 4: Estimate the metrics and save the file
=#

for i = 1:1:n
    # Identifying the type of infection (Transient or Sustained)
    # Let the variable type_idx indicate the type of infection: (1 = Transient, 2 = Sustained)
    tmp_mat = hcat(sol_V[i,3:end], time_vec[3:end]); tmp_mat = tmp_mat[tmp_mat[:, 1] .≥ 3.0, :];
    if size(tmp_mat)[1] == 0;
        type_idx = 1; # Transient infection
    elseif size(tmp_mat)[1] == 1
        type_idx = 1; # Transient infection
    elseif size(tmp_mat)[1] == 2
        if tmp_mat[1,2] != 0.5 + tmp_mat[2,2]
            type_idx = 1; # Transient infection
        else
            type_idx = 2; # Sustained infection
        end
    else
        type_idx = 2; # Sustained infection
    end
    
    if type_idx == 2 # Sustained infection
        V_beg[i] = (findfirst(x -> x >= 3.0, sol_V[i,:]) - 1.0)/2.0;
        V_end[i] = (findlast(x -> x >= 3.0, sol_V[i,:]) - 1.0)/2.0;
        V_dur[i] = (findlast(x -> x >= 3.0, sol_V[i,:]) - findfirst(x -> x >= 3.0, sol_V[i,:]) + 1.0)/2.0;
        V_max[i] = findmax(sol_V[i,:])[1];
        V_max_time[i] = (findmax(sol_V[i,:])[2] - 1.0)/2.0;
        E_max[i] = sol_E[i,end];
        X_max[i], X_max_time[i] = findmax(sol_X[i,:]);
        X_max_time[i] = (X_max_time[i]-1)/2;
        X_AUC[i] = mid_point_int!(time_vec, sol_X[i,:]);
        E_1_time[i]  = time_vec[findfirst(x -> x >= 0.01*E_max[i], sol_E[i,:])];
        E_10_time[i] = time_vec[findfirst(x -> x >= 0.10*E_max[i], sol_E[i,:])];
        E_50_time[i] = time_vec[findfirst(x -> x >= 0.50*E_max[i], sol_E[i,:])];
        E_90_time[i] = time_vec[findfirst(x -> x >= 0.90*E_max[i], sol_E[i,:])];
        type_vec[i]  = 2.0;
    elseif type_idx == 1 # Transient infection
        V_beg[i] = 999.9; # These values denote that the viral load has barely risen above 3log10 copies/mL mark.
        V_end[i] = 999.9; # Thus, these combinations either have 𝓡₀<1 or have seen minimal viral expansions.
        V_dur[i] = 999.9; # The above configurations can be differentiated by whether V_max has seen any value above -1.48 or not.
        V_max[i] = findmax(sol_V[i,:])[1];
        V_max_time[i] = (findmax(sol_V[i,:])[2] - 1.0)/2.0;
        E_max[i] = sol_E[i,end];
        X_max[i], X_max_time[i] = findmax(sol_X[i,:]);
        X_max_time[i] = (X_max_time[i]-1)/2.0;
        X_AUC[i] = mid_point_int!(time_vec, sol_X[i,:]);
        E_1_time[i]  = time_vec[findfirst(x -> x >= 0.01*E_max[i], sol_E[i,:])];
        E_10_time[i] = time_vec[findfirst(x -> x >= 0.10*E_max[i], sol_E[i,:])];
        E_50_time[i] = time_vec[findfirst(x -> x >= 0.50*E_max[i], sol_E[i,:])];
        E_90_time[i] = time_vec[findfirst(x -> x >= 0.90*E_max[i], sol_E[i,:])];
        type_vec[i]  = 1.0;
    end
    
    if mod(i, 1_000) == 0
        println(i)
    end
end

df = DataFrame(
    "virt_ID"    => 1.0:1.0:float(n),
    "E_1_time"   => E_1_time,
    "E_10_time"  => E_10_time,
    "E_50_time"  => E_50_time,
    "E_90_time"  => E_90_time,
    "E_max"      => E_max,
    "X_max"      => X_max,
    "X_max_time" => X_max_time,
    "X_AUC"      => X_AUC,
    "V_beg"      => V_beg,
    "V_end"      => V_end,
    "V_dur"      => V_dur,
    "V_max"      => V_max,
    "V_max_time" => V_max_time,
    "type_1Tran_2Sust" => type_vec
);

CSV.write("metrics_pop_nasal_omega_100.csv", df);

#=
Section 5: Obtain the mean curve for the first 100 parameter sets
=#

sol_V_mean = zeros(length(time_vec));
for i = 1:1:length(time_vec)
    sol_V_mean[i] = mean(sol_V[1:100,i]);
end

#=
Section 6: Plot
=#

fig = Figure(resolution = size_pt, fontsize=12);
x_lim  = [-1.0, 20.0];
x_tick = [0, 5, 10, 15, 20];
y_lim  = [-4.0, 12.0];
y_tick = [-4, 0, 4, 8, 12];

ax = Axis(fig[1, 1], titlecolor = :black, spinewidth = 1, xtickwidth = 1, ytickwidth = 1, xticks = x_tick, yticks = y_tick, titlefont = "C:/Windows/Fonts/arialbd.ttf");
hidexdecorations!(ax, ticks = false, ticklabels = false);
hideydecorations!(ax, ticks = false, ticklabels = false);
hidespines!(ax, :t, :r);
ax.xtrimspine = true; # ax.ytrimspine = true;

plt_idx = 1;
for i = 1:1:n
    curr_V_vec = sol_V[i, :];
    if type_vec[i] == 1.0
        lines!(ax, time_vec, sol_V[i,:], color = (:grey, 0.25), linewidth = 1);
    elseif type_vec[i] == 2.0
        lines!(ax, time_vec, sol_V[i,:], color = (:darkorange, 0.25), linewidth = 1);
    end
        plt_idx += 1;
    if plt_idx > 100
        break;
    end
end
hlines!(ax, [0.0], linestyle = (:dash, :dense), linewidth = 0.5, color = :black);
hlines!(ax, [3.0], linestyle = (:dash, :dense), linewidth = 0.5, color = :black);
lines!(ax, time_vec, sol_V_mean, color = :deeppink4, linewidth = 2);

xlims!(ax, x_lim);
ylims!(ax, y_lim);
fig
save("plot_V_omega_100.png", fig, px_per_unit = 6)
