import Pkg
Pkg.activate(joinpath(@__DIR__,".."))

using Aquarium
using LinearAlgebra
using SparseArrays
using StaticArrays
using Makie
using Makie.GeometryBasics
using CairoMakie
using JLD2
using Interpolations
using Tensors

const DATADIR = expanduser(joinpath("~/Aquarium", "data"))

# time step
dt = 0.01
tf = 1.0

# fluid properties
ρ = 1.0 # kg/m^3
μ = 0.05 # Pa*s

# fluid grid
L_x = 1.0
L_y = 1.0

ne_x = 50
ne_y = 50

# boundary conditions
u_west_bc = SA[0.0, 0.0]
u_east_bc = SA[0.0, 0.0]
u_north_bc = SA[5.0, 0.0]
u_south_bc = SA[0.0, 0.0]

# normalization references
ref_L = L_x
ref_u = u_north_bc[1]

# outflow
outflow = SA[false, false, false, false]


# user-defined functions
function u1_interpolate(uv, xs)
    u_grid, v_grid = uv
    x_coords, y_coords = xs
    
    # 创建插值函数
    itp_u = interpolate((x_coords, y_coords), u_grid, Gridded(Linear()))
    itp_v = interpolate((x_coords, y_coords), v_grid, Gridded(Linear()))

    
    # 返回一个函数，该函数在任意点 (x,y) 返回速度向量
    return function(x, y)
        return Point2f(itp_u(x, y), itp_v(x, y))
    end
end


function fluidgrid(model::Union{CFDModel, FSIModel}, u::AbstractVector;
    og_scale::Bool=true)
        # check if averaged over p cv
    if length(u) != 2 * model.ne_x * model.ne_y
        u = average(model, u)
    end

    # check if unnormalized
    if model.normalize && og_scale
        model = unnormalize(model)
        u = u .* model.ref_u
    end

    # turn fluid vel vector into grid
    u_grid = reshape(u[1:(model.ne_y*model.ne_x)], model.ne_y, model.ne_x)
    v_grid = reshape(u[(model.ne_y*model.ne_x)+1:end], model.ne_y, model.ne_x)

    return u_grid, v_grid
end

function fluidcoord(model::Union{CFDModel, FSIModel}; og_scale::Bool=true)
    if model.normalize && og_scale
        model = unnormalize(model)
    end

    x_coord = LinRange(model.h_x/2, model.L_x-model.h_x/2, model.ne_x)
    y_coord = LinRange(model.h_y/2, model.L_y-model.h_y/2, model.ne_y)

    return x_coord, y_coord
end

function average(model::Union{CFDModel, FSIModel}, u::AbstractVector)

    u_avg = Vector(model.FVM_ops.cv_avg[1] * u + model.FVM_ops.cv_avg[2])

    return u_avg

end

##############################
## define CFD model
##############################

fluid = CFDModel(dt, ρ, μ, L_x, L_y, ref_L, ref_u, ne_x, ne_y, u_west_bc,
    u_east_bc, u_north_bc, u_south_bc, outflow; normalize=false)

normalized_fluid = Aquarium.normalize(fluid)

data = load(joinpath(DATADIR, "lid_cavity", "lid_cavity_0to1_sec.jld2"))
t_hist = data["t_hist"]
u_hist = data["u_hist"]
p_hist = data["p_hist"]
uk = u_hist[end]

##############################
## plot
##############################

uk_avg = average(normalized_fluid, uk)

# make meshgrid
x_u, y_u = fluidcoord(normalized_fluid)

# average u over p cv
u_grid, v_grid = fluidgrid(normalized_fluid, uk_avg)

u_int(uv) = u1_interpolate(uv, [x_u, y_u])

## Declare a Makie Observable for storing velocity arrays
# uvn=Observable([u_grid, v_grid])

fig = Figure(resolution=(800, 600))
ax = Axis(fig[1,1], xlabel = "x", ylabel = "y")


streamplot!(ax, u_int((u_grid, v_grid)),
    x_u, y_u, arrow_size=0.02
    )
display(fig)


scene = plot_vorticity(normalized_fluid, uk_avg; levels=100)
display(scene)


##############



