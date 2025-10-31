import Pkg
Pkg.activate(joinpath(@__DIR__,".."))

using CairoMakie
struct FitzhughNagumo{T}
    ϵ::T
    s::T
    γ::T
    β::T
end

P = FitzhughNagumo(0.1, 0.0, 1.5, 0.8)

f(x, P::FitzhughNagumo) = Point2f(
    (x[1]-x[2]-x[1]^3+P.s)/P.ϵ,
    P.γ*x[1]-x[2] + P.β
)

f(x) = f(x, P)

density=50.0

colormap = :viridis

linewidth = 1.0

fig = Figure(resolution = (800, 800))
ax = Axis(fig[1,1], xlabel = "x", ylabel = "y")

streamplot!(ax, f, -1.5..1.5, -1.5..1.5,
        arrow_size=0.02,
        gridsize=(density, density, density),
        colormap=colormap, linewidth=linewidth)
# you can also pass a function to `color`, to either return a number or color value
fig
