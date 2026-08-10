#===========================
FILE TO GENERATE PARAMETER 
DISTRIBUTIONS FOR THE BEST 
MODEL FOR THE NASAL CAVITY 
AND SAMPLE FROM THEM FOR 
VIRTUAL POPULATION ANALYSIS
===========================#

#=
Section 1: Loading the required packages and files
=#

using CairoMakie, XLSX, CSV, DataFrames, LsqFit
using Statistics, DifferentialEquations, Random
using Distributions, Loess
Random.seed!(18431);
CairoMakie.activate!(type="svg")
size_cm = (8.0, 4.1);
size_pt = 38 .* size_cm;
set_theme!(Theme(font = "Arial"))

# Read the parameters file
# Parameter order (Total 13): β, η, ϕᵥ_exp, dᵢ, αₑ, αₓ_exp, θₑ_exp, dₓ, τ, ϕₓ_exp, E0_exp, V0_exp, X0_exp
df_pop = DataFrame(XLSX.readtable("final_params_pop_nasal.xlsx","Sheet1";infer_eltypes=true));
df_pop_FE = df_pop[1:13, 1:2]; # Fixed effects (β, η, ϕᵥ_exp, dᵢ, αₑ, αₓ_exp, θₑ_exp, dₓ, τ, ϕₓ_exp, E0_exp, V0_exp, X0_exp)
df_pop_RE = df_pop[14:21, 1:2]; # Random effects (β, η, ϕᵥ_exp, αₑ, dₓ, τ, ϕₓ_exp, X0_exp)

#=
Section 2: Define the required variables and obtain sampled parameter matrix
=#

n = 50_000; # Number of simulated individuals

# LogNormally distributed parameters
β_dist  = Normal(log(df_pop_FE[1,2]), df_pop_RE[1,2]);
αE_dist = Normal(log(df_pop_FE[5,2]), df_pop_RE[4,2]);
dX_dist = Normal(log(df_pop_FE[8,2]), df_pop_RE[5,2]);
τ_dist  = Normal(log(df_pop_FE[9,2]), df_pop_RE[6,2]);

# Logit-normally distributed parameters
η_dist = Normal(log((df_pop_FE[2,2])/(1 - df_pop_FE[2,2])), df_pop_RE[2,2]);
logit_func = x -> (exp.(x))./(1 .+ exp.(x));

# Normally distributed parameters
ϕV_exp_dist = Normal(df_pop_FE[3,2], df_pop_RE[3,2]);
ϕX_exp_dist = Normal(df_pop_FE[10,2], df_pop_RE[7,2]);
X0_exp_dist = Normal(df_pop_FE[13,2], df_pop_RE[8,2]);

# Fixed parameters
dI = df_pop_FE[4,2]; αX_exp = df_pop_FE[6,2];
θE_exp = df_pop_FE[7,2]; E0_exp = df_pop_FE[11,2]; V0_exp = df_pop_FE[12,2];

# Parameter matrix order: β, η, ϕᵥ_exp, dᵢ, αₑ, αₓ_exp, θₑ_exp, dₓ, τ, ϕₓ_exp, E0_exp, V0_exp, X0_exp
mat_param = hcat(
    broadcast(^, ℯ, rand(β_dist, n)), logit_func(rand(η_dist, n)), rand(ϕV_exp_dist, n), dI.*ones(n, 1), broadcast(^, ℯ, rand(αE_dist, n)), αX_exp.*ones(n, 1), θE_exp.*ones(n, 1), broadcast(^, ℯ, rand(dX_dist, n)), broadcast(^, ℯ, rand(τ_dist, n)), rand(ϕX_exp_dist, n), E0_exp.*ones(n, 1), V0_exp.*ones(n, 1), rand(X0_exp_dist, n)
)

#=
Section 3: Save the file
=#

df_mat_param = DataFrame(
    "beta"          => mat_param[:,1],
    "eta"           => mat_param[:,2],
    "phiV_exp"      => mat_param[:,3],
    "dI"            => mat_param[:,4],
    "alphaE"        => mat_param[:,5],
    "alphaX_exp"    => mat_param[:,6],
    "thetaE_exp"    => mat_param[:,7],
    "dX"            => mat_param[:,8],
    "tau"           => mat_param[:,9],
    "phiX_exp"      => mat_param[:,10],
    "E0_exp"        => mat_param[:,11],
    "V0_exp"        => mat_param[:,12],
    "X0_exp"        => mat_param[:,13]
)

CSV.write("samples_params_pop_nasal.csv", df_mat_param)