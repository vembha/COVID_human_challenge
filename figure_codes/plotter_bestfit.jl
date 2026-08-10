#===========================
PLOTTER FILE FOR 
MODEL #1
INDIVIDUAL PARAMETERS
===========================#

#=
Section 1: Loading the required packages and files
=#

using CairoMakie, XLSX, CSV, DataFrames
using Statistics, DifferentialEquations
CairoMakie.activate!(type="svg")
size_cm = 1.5.*(18.0, 9.0);
size_pt = 38 .* size_cm;
set_theme!(Theme(font = "Arial"))

# Define the model
function model_1!(du, u, p, t)
	V, E, X = u; # Variables
	β, η, ϕᵥ_exp, dᵢ, αₑ, αₓ_exp, θₑ_exp, dₓ, τ, ϕₓ_exp, E0_exp, V0_exp, X0_exp = p; # Parameters
	ϕᵥ = 10^(ϕᵥ_exp); αₓ = 10^(αₓ_exp);
    θₑ = 10^(θₑ_exp); ϕₓ = 10^(ϕₓ_exp);
    λₓ = (10^(X0_exp))*dₓ; n = 4;

	if t <= τ
		slp_V = 0; slp_E = 0; slp_X = 0;
	else
		slp_V = β*V*(1 - η*(V)/(ϕᵥ + V))*((ϕₓ^n)/(ϕₓ^n + X^n)) - E*V - dᵢ*V;
		slp_E = αₑ*E*V/(θₑ + V);
		slp_X = λₓ + αₓ*V - dₓ*X;
	end

	du[1] = dV = slp_V;
	du[2] = dE = slp_E;
	du[3] = dX = slp_X;
end

# Read the data file
df_data = DataFrame(CSV.File("masterData_qPCR_IFN.csv"))

# Read the parameter file
# Parameter order (Total 13): β, η, ϕᵥ_exp, dᵢ, αₑ, αₓ_exp, θₑ_exp, dₓ, τ, ϕₓ_exp, E0_exp, V0_exp, X0_exp
df_param = DataFrame(XLSX.readtable("final_params.xlsx","Sheet1";infer_eltypes=true))

patient_names = 1:1:18;

#=
Section 2: Define the required storage variables
=#

time_vec = 0.0:0.1:20.0; tspan = (0.0, 20.0);
sol_V = zeros(18,length(time_vec));
sol_E = zeros(18,length(time_vec));
sol_X = zeros(18,length(time_vec));
V_max_time = zeros(18);

#=
Section 3: Solve the model for each macaque and store the values
=#

for i = 1:1:18
    # Section 3a: Get the parameter and initial condition vectors
    curr_p    = Vector{Float64}(df_param[i,2:14])
    init_vec  = [10.0^(df_param[i,13]), 10.0^(df_param[i,12]), 10.0^(df_param[i,14])]

    # Section 3b: Solve the model
    prob = ODEProblem(model_1!,init_vec,tspan,curr_p)
    soln = solve(prob, DP5(), saveat = 0.1,isoutofdomain=(u,p,t)->any(x->x<0,u))

    # Section 3c: Extract the required values and save them
    sol_V[i,:] .= log10.(max.(soln[1,:], vec((1e-6)*ones(1,length(time_vec)))))
    sol_E[i,:] .= soln[2,:]
    sol_X[i,:] .= log10.(soln[3,:])
    V_max_time[i] = (findmax(sol_V[i,:])[2] - 1.0)/10.0
end

#=
Section 4: Plot
=#

# Section 4a: Defining the required parameters and variables
x_lim  = [-1.0, 20.0];
x_tick = [0, 5, 10, 15, 20];

fig = Figure(resolution = size_pt, fontsize=12);
data_idx = 1; # Plot type (1 for log(V), 2 for E*, 3 for log(X))
order = 1; # Counter for individuals

# Section 4b: Choosing the data
if data_idx == 1
    plt_y_data = df_data;
    plt_y_soln = sol_V;
    y_lim  = [-3.0, 12.0];
    y_tick = [-3, 0, 3, 6, 9, 12];
elseif data_idx == 2
    plt_y_soln = sol_E;
    y_lim = [0.0, 40.0];
    y_tick = [0, 10, 20, 30, 40];
elseif data_idx == 3
    plt_y_soln = sol_X;
    y_lim = [0.0, 4.0];
    y_tick = [0, 2, 4];
end

# Section 4c: Plotting
for i = 1:1:3 # Number of rows of panels
    for j = 1:1:6 # Number of individuals per row

        # Setting the panel
        plot_title = patient_names[order];
        ax = Axis(fig[i, j], title = string(plot_title), titlecolor = :black, spinewidth = 1, xtickwidth = 1, ytickwidth = 1, xticks = x_tick, yticks = y_tick, titlefont = "C:/Windows/Fonts/arialbd.ttf");
        hidexdecorations!(ax, ticks = false, ticklabels = false);
        hideydecorations!(ax, ticks = false, ticklabels = false);
        hidespines!(ax, :t, :r);
        ax.xtrimspine = true; # ax.ytrimspine = true;

        # Modifying the measurements dataframe for viral load plots
        if data_idx == 1
            df_indiv_V = filter([:ID, :OBSID] => (a, b) -> a == patient_names[order] && b == "VL", plt_y_data);
            sort!(df_indiv_V, :TIME); # Sorting the dataframe in ascending order of time
            df_data_V = filter([:ID, :CENS] => (a, c) -> a == patient_names[order] && c == 0, df_indiv_V);
            df_bLOD_V = filter([:ID, :CENS, :LIMIT] => (a, c, l) -> a == patient_names[order] && c != 0 && l == ".", df_indiv_V);
            df_bLOQ_V = filter([:ID, :CENS, :LIMIT] => (a, c, l) -> a == patient_names[order] && c != 0 && l != ".", df_indiv_V);

            # hlines!(log10(10), color = :black, linewidth = 1, linestyle = :dash); # Line for LOD
            # hlines!(log10(1_000), color = :black, linewidth = 1, linestyle = :dashdot); # Line for LOQ
            lines!(ax, time_vec, sol_V[order,:], color = :darkorange, linewidth = 2);
            scatter!(ax, df_data_V.TIME, df_data_V[!,5], marker = :circle, strokecolor = :black, strokewidth = 1, color = :darkorange, markersize = 6);
            scatter!(ax, df_bLOD_V.TIME, df_bLOD_V[!,5], marker = :circle, strokecolor = :black, strokewidth = 1, color = :white, markersize = 6);
            vlines!(ax, df_bLOQ_V.TIME, ymin = (3.0/15.0).*vec(ones(length(df_bLOQ_V.TIME),1)), ymax = (6.0/15.0).*vec(ones(length(df_bLOQ_V.TIME),1)), color = (:grey, 0.5), linewidth = 3);
        elseif data_idx == 2
            lines!(ax, time_vec, sol_E[order,:], color = :dodgerblue, linewidth = 2);
        
        # Modifying the measurements for IFN-1 + IFN-3 plots
        elseif data_idx == 3
            df_indiv_X = filter([:ID, :OBSID] => (a, b) -> a == patient_names[order] && b == "IFN13", plt_y_data);
            sort!(df_indiv_X, :TIME); # Sorting the dataframe in ascending order of time
            df_data_X = filter([:ID, :CENS] => (a, c) -> a == patient_names[order] && c == 0, df_indiv_X);

            lines!(ax, time_vec, sol_X[order,:], color = :green, linewidth = 2);
            scatter!(ax, df_data_X.TIME, df_data_X[!,5], marker = :circle, strokecolor = :black, strokewidth = 1, color = :green, markersize = 6);
        end
        xlims!(ax, x_lim);
        ylims!(ax, y_lim);
        order = order + 1;
    end
end

fig
if data_idx == 1
    save("plot_V.png", fig, px_per_unit = 6)
elseif data_idx == 2
    save("plot_E.png", fig, px_per_unit = 6)
elseif data_idx == 3
    save("plot_X.png", fig, px_per_unit = 6)
end


