using CSV
using CairoMakie

# Plot the benchmark summary CSV into PNG figures, one figure set per Julia version.
# Usage: julia --project=ci/plots ci/plots/plot_results.jl <summary.csv> <outdir>

summary_csv, outdir = ARGS[1], ARGS[2]
mkpath(outdir)

toint(x) = x isa Integer ? Int(x) : parse(Int, string(x))
function tofloat(x)
    x isa Real && return Float64(x)
    s = string(x)
    (isempty(s) || s == "missing") && return NaN
    return parse(Float64, s)
end

recs = NamedTuple[]
for r in CSV.File(summary_csv)
    wt = tofloat(r.walltime_sec)
    isnan(wt) && continue
    push!(recs, (
        bench = String(r.bench),
        mod = String(getproperty(r, :module)),
        threads = toint(r.threads),
        chunks = toint(r.chunks),
        nodes = toint(r.nodes),
        atoms = toint(r.atoms),
        steps = toint(r.steps),
        jtag = String(r.julia_tag),
        walltime = wt,
    ))
end

jtags = sort(unique(r.jtag for r in recs))
palette = ["#e41a1c", "#377eb8", "#4daf4a", "#984ea3", "#ff7f00", "#222222", "#a65628", "#f781bf"]
set_theme!(fontsize = 20)

# series entries are (label, xs, ys, color), xticks are (values, labels).
function linefigure(fname, xlabel, ylabel, xtickvals, xticklabels, series, logy)
    f = Figure(size = (1125, 600))
    ax = Axis(f[1, 1], xlabel = xlabel, ylabel = ylabel,
              xticks = (xtickvals, xticklabels))
    if logy
        pos = [y for (_, _, ys, _) in series for y in ys if y > 0]
        ylims!(ax, minimum(pos) / 2, maximum(pos) * 2)
        ax.yscale = log10
    end
    ax.xgridcolor = (:gray, 0.08)
    ax.ygridcolor = (:gray, 0.08)
    for (label, xs, ys, color) in series
        scatterlines!(ax, xs, ys, color = color, linewidth = 3, markersize = 18, label = label)
    end
    axislegend(ax, position = :rt, patchsize = (40, 16))
    save(joinpath(outdir, fname), f)
end

function serial_plots(recs, jtags, outdir, palette)
    ser = filter(r -> r.bench == "serial", recs)
    isempty(ser) && return
    modules = sort(unique(r.mod for r in ser))
    sizes = sort(unique(r.atoms for r in ser))
    xs = collect(1:length(modules))
    for jtag in jtags
        series_w = []
        series_s = []
        for (i, atoms) in enumerate(sizes)
            rows = filter(r -> r.jtag == jtag && r.atoms == atoms, ser)
            wt = [only(filter(r -> r.mod == m, rows)).walltime for m in modules]
            steps = first(rows).steps
            base = only(filter(r -> r.mod == "Serial_01", rows)).walltime
            label = string(atoms, " atoms, ", steps, " steps")
            push!(series_w, (label, xs, wt, palette[i]))
            push!(series_s, (label, xs, base ./ wt, palette[i]))
        end
        linefigure("serial_walltime__$(jtag).png", "", "Walltime [sec]",
                   xs, modules, series_w, true)
        linefigure("serial_speedup__$(jtag).png", "", "Speedup over Serial_01",
                   xs, modules, series_s, false)
    end
end

function mt_plots(recs, jtags, outdir, palette)
    mt = filter(r -> r.bench == "mt", recs)
    isempty(mt) && return
    threads = sort(unique(r.threads for r in mt))
    for jtag in jtags
        rows = filter(r -> r.jtag == jtag, mt)
        base = only(filter(r -> r.mod == "Serial_12" && r.threads == 1, rows)).walltime
        for (mods, tag) in ((["Multithreaded_01", "Multithreaded_02", "Multithreaded_03", "Multithreaded_04", "Multithreaded_05"], "mt"),
                            (["Multithreaded_06", "Multithreaded_07", "Multithreaded_08"], "mt_nocache"))
            series_w = []
            series_s = []
            series_p = []
            for (i, m) in enumerate(mods)
                for chunk_mult in sort(unique(r.chunks for r in rows if r.mod == m))
                    mrows = sort(filter(r -> r.mod == m && r.chunks == chunk_mult, rows), by = r -> r.threads)
                    xs = [r.threads for r in mrows]
                    wt = [r.walltime for r in mrows]
                    label = chunk_mult == 1 ? string(m, " (", jtag, ")") : string(m, " ", chunk_mult, "x chunks (", jtag, ")")
                    push!(series_w, (label, xs, wt, palette[i]))
                    push!(series_s, (label, xs, base ./ wt, palette[i]))
                    push!(series_p, (label, xs, 100 .* base ./ (xs .* wt), palette[i]))
                end
            end
            linefigure("$(tag)_walltime__$(jtag).png", "number of CPU cores", "Walltime [sec]",
                       threads, string.(threads), series_w, false)
            linefigure("$(tag)_speedup__$(jtag).png", "number of CPU cores", "Speedup over Serial_12",
                       threads, string.(threads), series_s, false)
            linefigure("$(tag)_pe__$(jtag).png", "number of CPU cores", "parallel efficiency [%]",
                       threads, string.(threads), series_p, false)
        end
    end
end

function mpi_plots(recs, jtags, outdir, palette)
    mpi = filter(r -> r.bench == "mpi", recs)
    isempty(mpi) && return
    allnodes = sort(unique(r.nodes for r in mpi))
    sizes = sort(unique(r.atoms for r in mpi))
    for jtag in jtags
        series_w = []
        series_s = []
        series_p = []
        for (i, atoms) in enumerate(sizes)
            rows = filter(r -> r.jtag == jtag && r.atoms == atoms, mpi)
            base = only(filter(r -> r.mod == "Multithreaded_05" && r.nodes == 1, rows)).walltime
            steps = first(rows).steps
            mrows = sort(filter(r -> r.mod == "MPI_01", rows), by = r -> r.nodes)
            nodes = [r.nodes for r in mrows]
            wt = [r.walltime for r in mrows]
            label = string("MPI_01 ", atoms, " atoms, ", steps, " steps")
            push!(series_w, (label, nodes, wt, palette[i]))
            push!(series_s, (label, nodes, base ./ wt, palette[i]))
            push!(series_p, (label, nodes, 100 .* base ./ (nodes .* 192 .* wt), palette[i]))
        end
        linefigure("mpi_walltime__$(jtag).png", "number of nodes", "Walltime [sec]",
                   allnodes, string.(allnodes), series_w, false)
        linefigure("mpi_speedup__$(jtag).png", "number of nodes", "Speedup over Multithreaded_05",
                   allnodes, string.(allnodes), series_s, false)
        linefigure("mpi_pe__$(jtag).png", "number of nodes", "parallel efficiency [%]",
                   allnodes, string.(allnodes), series_p, false)
    end
end

serial_plots(recs, jtags, outdir, palette)
mt_plots(recs, jtags, outdir, palette)
mpi_plots(recs, jtags, outdir, palette)
println("figures written to $outdir")
