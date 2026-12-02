include("satellite_functions.jl")
include("data_fetcher.jl")


# --- Main sweep configuration ---

celestrak_starlink_file = joinpath(@__DIR__, "starlink.txt")
lekki_gs = GroundStation("Lekki, Nigeria", 6.25, 3.28, 10.0, 20.0)

t_start = DateTime(2026, 11, 26, 12, 0, 0)
t_end   = DateTime(2026, 11, 27, 12, 30, 0)
# Tip: use Second(30) or Second(60) for a fast first pass, then Second(5) around the transition zone
dt      = Second(30)
dt_s    = Float64(Dates.value(Second(dt)))
times   = collect(t_start:dt:t_end)

# Load all satellites matching the shell filter (set n_satellites to a large number or full count)
res_full = load_and_filter_shell(
    celestrak_starlink_file;
    target_alt_km  = 480.0,
    alt_tol_km     = 15.0,
    target_inc_deg = 53.0,
    inc_tol_deg    = 1.0,
    n_satellites   = 10_000,
    sampling_mode  = :first,
    show_histogram = false,
)

n_full = length(res_full.satellites)
println("Loaded $(n_full) satellites in target shell.")

# Precompute full T × N_full matrices once
el_mat, rho_mat = precompute_shell_visibility(res_full.satellites, lekki_gs, times)

# Define dilution counts to test (clamped automatically to 1:n_full)
sweep_ns = [10, 25, 50, 100, 200, 350, 500, 700, 1000, 1500, 2500, n_full]

# Run sweep
rng = MersenneTwister(42)
sweep_results = run_dilution_sweep(
    el_mat,
    rho_mat,
    lekki_gs.min_elevation,
    dt_s,
    sweep_ns;
    mode = :stride,
    rng = rng,
)

println("\n=== Dilution Sweep: $(lekki_gs.name) ($(lekki_gs.min_elevation)° mask, dt = $(dt_s)s) ===")
print_sweep_table(sweep_results)

out_csv = joinpath(@__DIR__,"sweep_lekki_stride.csv")
save_sweep_csv(out_csv, sweep_results)
println("\nSaved results to: $out_csv")