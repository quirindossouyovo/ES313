using Plots
using CSV
using DataFrames

# Option A: Load from the CSV produced by run_dilution_sweep.jl
df = CSV.read("Project/sweep_lekki_stride.csv", DataFrame)

ns       = df.actual_n
a1_pct   = 100.0 .* df.a1
a2_pct   = 100.0 .* df.a2
dt_max   = df.max_gap_s
n_gaps   = df.n_gaps
loss_21  = df.loss_of_backup_count
delay_ms = df.mean_delay_ms

p1 = plot(
    ns, [a1_pct a2_pct];
    label = ["A1 (≥1 sat)" "A2 (≥2 sats)"],
    xlabel = "Number of satellites N",
    ylabel = "Availability (%)",
    title = "Availability vs. Dilution (Lekki, 20° mask)",
    marker = :circle,
    legend = :bottomright,
)

p2 = plot(
    ns, dt_max;
    label = "ΔT_max",
    xlabel = "Number of satellites N",
    ylabel = "Max outage (s)",
    title = "Worst-Case Outage Duration",
    marker = :square,
    color = :crimson,
    legend = false,
)

p3 = plot(
    ns, [n_gaps loss_21];
    label = ["Outage count" "Backup losses (≥2→1)"],
    xlabel = "Number of satellites N",
    ylabel = "Event count (24.5 h)",
    title = "Outages & Handover Margin Losses",
    marker = :diamond,
    legend = :topright,
)

p4 = plot(
    ns, delay_ms;
    label = "Mean 1-way delay",
    xlabel = "Number of satellites N",
    ylabel = "Delay (ms)",
    title = "Active Link Propagation Delay",
    marker = :utriangle,
    color = :teal,
    legend = false,
)

fig = plot(p1, p2, p3, p4; layout = (2, 2), size = (1000, 700), margin = 5Plots.mm)
savefig(fig, "dilution_sweep_lekki_20deg.png")
display(fig)