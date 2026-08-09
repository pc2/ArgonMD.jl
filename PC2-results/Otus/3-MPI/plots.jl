using CairoMakie

num_nodes = [
1,
2,
3,
4,
5,
6,
7,
8,
]

MT_05_4mio = [
    815.339,
]

MPI_01_4mio_walltime = [
    812.477,
    410.388,
    278.787,
    207.529,
    171.637,
    140.195,
    123.862,
    113.002,
]

MT_05_8mio = [
    855.057,
]

MPI_01_8mio_walltime = [
    848.036,
    425.996,
    284.271,
    215.296,
    171.663,
    147.494,
    125.833,
    107.833,
]

set_theme!(fontsize = 24)
myred    = "#e41a1c"
myblue   = "#377eb8"
mygreen  = "#4daf4a"
mypurple = "#984ea3"
myorange = "#ff7f00"
#
# Walltime
#
f_walltime  = Figure(size = (1125, 600))
ax_walltime = Axis(f_walltime[1, 1],
                   xlabel = "number of compute nodes",
                   ylabel = "walltime [sec]",
                   xticks = (num_nodes, string.(num_nodes)),
                   yticks = 0:200:920
                  )
ylims!(ax_walltime, -20, 920)
ax_walltime.xgridcolor = (:gray, 0.08)
ax_walltime.ygridcolor = (:gray, 0.08)
scatterlines!(ax_walltime, num_nodes, MPI_01_4mio_walltime, color = myred,   linewidth = 3, markersize = 22, label = "4.2 Mio. atoms, 16 steps")
scatterlines!(ax_walltime, num_nodes, MPI_01_8mio_walltime, color = mygreen, linewidth = 3, markersize = 22, label = "8.4 Mio. atoms, 4 steps")
axislegend(ax_walltime, position = :rt, patchsize = (50, 20))
save("Otus_walltime.png", f_walltime)
#
# Speedup
#
MPI_01_4mio_speedup = MT_05_4mio[1] ./ MPI_01_4mio_walltime
MPI_01_8mio_speedup = MT_05_8mio[1] ./ MPI_01_8mio_walltime
f_speedup  = Figure(size = (1125, 600))
ax_speedup = Axis(f_speedup[1, 1],
                  xlabel = "number of compute nodes",
                  ylabel = "speedup",
                  xticks = (num_nodes, string.(num_nodes)),
                  yticks = 0:2:9
                 )
ylims!(ax_speedup, -0.2, 8.5)
ax_speedup.xgridcolor = (:gray, 0.08)
ax_speedup.ygridcolor = (:gray, 0.08)
scatterlines!(ax_speedup, num_nodes, MPI_01_4mio_speedup, color = myred,   linewidth = 3, markersize = 22, label = "4.2 Mio. atoms, 16 steps")
scatterlines!(ax_speedup, num_nodes, MPI_01_8mio_speedup, color = mygreen, linewidth = 3, markersize = 22, label = "8.4 Mio. atoms, 4 steps")
axislegend(ax_speedup, position = :lt, patchsize = (50, 20))
save("Otus_speedup.png", f_speedup)
#
# Parallel efficiency
#
MPI_01_4mio_pe = 100.0 .* MT_05_4mio[1] ./ MPI_01_4mio_walltime ./ num_nodes
MPI_01_8mio_pe = 100.0 .* MT_05_8mio[1] ./ MPI_01_8mio_walltime ./ num_nodes
f_pe  = Figure(size = (1125, 600))
ax_pe = Axis(f_pe[1, 1],
             xlabel = "number of compute nodes",
             ylabel = "parallel efficiency [%]",
             xticks = (num_nodes[2:end], string.(num_nodes[2:end])),
             yticks = 0:20:109
            )
ylims!(ax_pe, -2, 109)
ax_pe.xgridcolor = (:gray, 0.08)
ax_pe.ygridcolor = (:gray, 0.08)
scatterlines!(ax_pe, num_nodes[2:end], MPI_01_4mio_pe[2:end], color = myred,   linewidth = 3, markersize = 22, label = "4.2 Mio. atoms, 16 steps")
scatterlines!(ax_pe, num_nodes[2:end], MPI_01_8mio_pe[2:end], color = mygreen, linewidth = 3, markersize = 22, label = "8.4 Mio. atoms, 4 steps")
axislegend(ax_pe, position = :rc, patchsize = (50, 20))
save("Otus_pe.png", f_pe)
