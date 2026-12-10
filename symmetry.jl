# Symmetry test: a hill, an unmeshed circular body below its top, two explosions placed symmetrically, 7 surface receivers.
# The model is mirror-symmetric about x = 0: vz(x) = vz(-x), vx(x) = -vx(-x), vx(0) = 0.
using SeismicWavePC, GeophysicalModelGenerator, CairoMakie, LinearAlgebra, Printf
out = @__DIR__

const dx = parse(Float64, get(ENV, "DX", "0.1"))
hill(x) = 1.0 * exp(-x^2 / 12)
const xc, zc, rc = 0.0, -5.0, 1.5                     # body: centre, radius (km)
const bg, bd = (2700.0, 6.0, 3.46), (2400.0, 3.5, 1.8)  # (rho, vp, vs): background, body
inbody(x, z) = (x - xc)^2 + (z - zc)^2 < rc^2
function model(sbp)
    m = curvilinear_mesh(range(-15, 15, step=dx), [hill]; dz=dx, bottom=-10, sbp)
    p = inbody.(m.x.val, m.z.val)
    addfield(m, (; rho=ifelse.(p, bd[1], bg[1]), vp=ifelse.(p, bd[2], bg[2]), vs=ifelse.(p, bd[3], bg[3])))
end
const xs = (-4.0, 4.0)
src = [ExplosionSource(x, 0.0, -6.0; M0=1e15, trise=0.6) for x in xs]
const xr = -9.0:3.0:9.0
st = [Station("r$i", x, 0.0, 0.0; surface=true) for (i, x) in enumerate(xr)]
run(sbp) = (println("running $sbp"); @time simulate(model(sbp); grid=:curvilinear, sbp, tmax=8.0, sources=src, stations=st, T=Float64, verbose=false))
R = Dict(sbp => run(sbp) for sbp in (:collocated, :staggered))

# symmetry errors, relative to the largest trace
for sbp in (:collocated, :staggered)
    r = R[sbp]
    ix, iz = findfirst(==(:x), r.components), findfirst(==(:z), r.components)
    A = maximum(abs, r.v)
    ex = maximum(maximum(abs, r.v[:, ix, i] .+ r.v[:, ix, 8-i]) for i in 1:3) / A
    ez = maximum(maximum(abs, r.v[:, iz, i] .- r.v[:, iz, 8-i]) for i in 1:3) / A
    e0 = maximum(abs, r.v[:, ix, 4]) / A
    @printf("%-10s  max|vx(x)+vx(-x)| = %.2e   max|vz(x)-vz(-x)| = %.2e   max|vx(0)| = %.2e   (relative to max|v|)\n", sbp, ex, ez, e0)
end

# figure: the model, then the seismograms of both solvers on top of each other
set_theme!(fontsize=13)
f = Figure(size=(1000, 1650))
m = model(:collocated)
ax = Axis(f[1, 1:2]; xlabel="x (km)", ylabel="z (km)", title="vs (km/s): hill, unmeshed body, sources (★), receivers (▼)", aspect=DataAspect())
s = surface!(ax, m.x.val[:, 1, :], m.z.val[:, 1, :], zeros(size(m.z.val[:, 1, :])); color=m.fields.vs[:, 1, :], shading=NoShading, colormap=:viridis)
Colorbar(f[1, 3], s)
scatter!(ax, collect(xs), fill(-6.0, 2); marker=:star5, markersize=18, color=:red)
scatter!(ax, collect(xr), hill.(xr) .+ 0.25; marker=:dtriangle, markersize=12, color=:white, strokecolor=:black, strokewidth=1)
for (j, c) in enumerate(("vx", "vz"))
    g = f[2, j] = GridLayout()
    A = maximum(abs, R[:collocated].v)
    a = Axis(g[1, 1]; xlabel="t (s)", ylabel="receiver x (km)", title=c, yticks=(collect(xr), string.(Int.(xr))))
    for (sbp, col, ls) in ((:collocated, :black, :solid), (:staggered, :red, :dash))
        r = R[sbp]
        k = findfirst(==(Symbol(c[2:2])), r.components)
        for (i, x) in enumerate(xr)
            lines!(a, r.t, x .+ 1.4 .* r.v[:, k, i] ./ A; color=col, linestyle=ls, linewidth=1.2, label=i == 1 ? string(sbp) : nothing)
        end
    end
    j == 2 && axislegend(a; position=:rb, unique=true)
end
# the mirror residuals: vz(x) - vz(-x), vx(x) + vx(-x) for the pairs x = 3, 6, 9 km and vx(0), magnified
A = maximum(abs, R[:collocated].v)
for (j, c) in enumerate(("vx", "vz"))
    a = Axis(f[3, j]; xlabel="t (s)", ylabel="pair x (km)", title=c == "vx" ? "vx(x) + vx(-x)  (x = 0: vx(0)), ×50" : "vz(x) - vz(-x), ×50",
             yticks=(collect(0.0:3.0:9.0), ["0", "±3", "±6", "±9"]))
    for (sbp, col, ls) in ((:collocated, :black, :solid), (:staggered, :red, :dash))
        r = R[sbp]
        k = findfirst(==(Symbol(c[2:2])), r.components)
        sg = c == "vx" ? 1 : -1
        for i in 4:7
            d = i == 4 ? (c == "vx" ? r.v[:, k, 4] : zero(r.t)) : r.v[:, k, i] .+ sg .* r.v[:, k, 8-i]
            lines!(a, r.t, xr[i] .+ 50 * 1.4 .* d ./ A; color=col, linestyle=ls, linewidth=1.2, label=i == 4 ? string(sbp) : nothing)
        end
    end
    j == 2 && axislegend(a; position=:rb, unique=true)
end
rowsize!(f.layout, 1, Relative(0.22))
rowsize!(f.layout, 3, Relative(0.22))
save(joinpath(out, "symmetry.png"), f)
println("saved ", joinpath(out, "symmetry.png"))
