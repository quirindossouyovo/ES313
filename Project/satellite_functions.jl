using SatelliteToolbox
using Dates
using LinearAlgebra
using SimJulia
using ResumableFunctions
using Random
using Printf

struct GroundStation
    name::String
    lat::Float64
    lon::Float64
    alt::Float64
    min_elevation::Float64
end

mutable struct Satellite
    name::String
    tle::TLE
    position_ecef::Vector{Float64}
end

#Plus vraiment besoin de cette fonction, mais je la laisse pour l'instant
function init_satellite(name::String, line1::String, line2::String)
    tle = read_tle(line1, line2; name)
    return Satellite(name, tle, zeros(3))
end

function update_orbit!(sat::Satellite, current_time::DateTime)
    tle_epoch = SatelliteToolbox.tle_epoch(DateTime, sat.tle)
    minutes_since_epoch = Dates.value(current_time - tle_epoch) / 60_000
    position_teme, _, _ = sgp4(minutes_since_epoch, sat.tle)
    rotation_to_pef = r_eci_to_ecef(TEME(), PEF(), date_to_jd(current_time))
    sat.position_ecef = collect(1000 .* (rotation_to_pef * position_teme))
    return sat.position_ecef
end

function check_visibility(sat::Satellite, gs::GroundStation, current_time::DateTime)
    lat = deg2rad(gs.lat)
    lon = deg2rad(gs.lon)
    ned = ecef_to_ned(sat.position_ecef, lat, lon, gs.alt; translate=true)
    elevation = rad2deg(atan(-ned[3], hypot(ned[1], ned[2])))
    slant_range = sqrt(sum(abs2, ned))
    is_visible = elevation >= gs.min_elevation
    return is_visible, elevation, slant_range
end


function precompute_shell_visibility(
    sats::Vector{Satellite},
    gs::GroundStation,
    times::AbstractVector{DateTime},
)
    n_steps = length(times)
    n_sats = length(sats)
    el_mat = Matrix{Float64}(undef, n_steps, n_sats)
    rho_mat = Matrix{Float64}(undef, n_steps, n_sats)

    for (k, t) in enumerate(times)
        for (j, sat) in enumerate(sats)
            update_orbit!(sat, t)
            _, el_deg, rho_m = check_visibility(sat, gs, t)
            el_mat[k, j] = el_deg
            rho_mat[k, j] = rho_m
        end
    end

    return el_mat, rho_mat
end

mutable struct VisibilityMonitorState
    prev_vis::Int
    gap_start::Union{Nothing, Float64}
    gaps_s::Vector{Float64}
    loss_of_backup_count::Int
end

@resumable function monitor_visibility(
    env::Simulation,
    n_vis::AbstractVector{<:Integer},
    dt_s::Float64,
    state::VisibilityMonitorState,
)
    for (k, nv) in enumerate(n_vis)
        t_s = (k - 1) * dt_s
        if state.prev_vis == 0 && nv >= 1
            if state.gap_start !== nothing
                push!(state.gaps_s, t_s - state.gap_start)
                state.gap_start = nothing
            end
        elseif state.prev_vis >= 2 && nv == 1
            state.loss_of_backup_count += 1
        elseif state.prev_vis >= 1 && nv == 0
            state.gap_start = t_s
        end
        state.prev_vis = nv
        @yield timeout(env, dt_s)
    end
    if state.gap_start !== nothing
        push!(state.gaps_s, length(n_vis) * dt_s - state.gap_start)
    end
end

function run_visibility(
    n_vis::AbstractVector{<:Integer},
    dt_s::Float64,
)
    sim = Simulation()
    state = VisibilityMonitorState(0, nothing, Float64[], 0)

    @process monitor_visibility(sim, n_vis, dt_s, state)
    run(sim, length(n_vis) * dt_s + dt_s)

    a1 = count(>=(1), n_vis) / length(n_vis)
    a2 = count(>=(2), n_vis) / length(n_vis)
    max_gap_s = isempty(state.gaps_s) ? 0.0 : maximum(state.gaps_s)

    return (
        a1 = a1,
        a2 = a2,
        max_gap_s = max_gap_s,
        n_gaps = length(state.gaps_s),
        loss_of_backup_count = state.loss_of_backup_count,
    )
end

function evaluate_subset(
    el_mat::AbstractMatrix{<:Real},
    rho_mat::AbstractMatrix{<:Real},
    cols::AbstractVector{<:Integer},
    min_el_deg::Float64,
    dt_s::Float64,
)
    sub_el = @view el_mat[:, cols]
    sub_rho = @view rho_mat[:, cols]

    vis_mask = sub_el .>= min_el_deg
    n_vis = vec(sum(vis_mask; dims = 2))
    metrics = run_visibility(n_vis, dt_s)

    active_rho_m = sub_rho[vis_mask]
    c_m_per_s = 299_792_458.0

    min_rho_km = isempty(active_rho_m) ? NaN : minimum(active_rho_m) / 1000.0
    max_rho_km = isempty(active_rho_m) ? NaN : maximum(active_rho_m) / 1000.0
    mean_delay_ms = isempty(active_rho_m) ? NaN : (sum(active_rho_m) / length(active_rho_m) / c_m_per_s) * 1000.0

    return merge(
        metrics,
        (
            n_sats = length(cols),
            min_rho_km = min_rho_km,
            max_rho_km = max_rho_km,
            mean_delay_ms = mean_delay_ms,
        ),
    )
end

function stride_indices(n_total::Int, k::Int)
    k == 1 && return [1]
    k == n_total && return collect(1:n_total)
    # Evenly spaced indices in 1:n_total
    raw = round.(Int, range(1, n_total; length = k))
    return unique(clamp.(raw, 1, n_total))
end

function run_dilution_sweep(
    el_mat::AbstractMatrix{<:Real},
    rho_mat::AbstractMatrix{<:Real},
    min_el_deg::Float64,
    dt_s::Float64,
    n_targets::AbstractVector{<:Integer};
    mode::Symbol = :stride,
    rng::AbstractRNG = Random.default_rng(),
)
    n_total = size(el_mat, 2)
    valid_targets = sort(unique(clamp.(Int.(n_targets), 1, n_total)))
    results = NamedTuple[]

    for k in valid_targets
        cols = if mode === :stride
            stride_indices(n_total, k)
        elseif mode === :first
            collect(1:k)
        elseif mode === :random
            sort(randperm(rng, n_total)[1:k])
        else
            error("Unknown sampling mode: $mode. Use :stride, :first, or :random.")
        end

        res = evaluate_subset(el_mat, rho_mat, cols, min_el_deg, dt_s)
        push!(results, merge((mode = mode, requested_n = k, actual_n = length(cols)), res))
    end

    return results
end

# Example usage after precomputing el_mat, rho_mat on the full filtered shell:
# n_full = length(res_full.satellites)
# sweep_ns = [10, 25, 50, 100, 200, 350, 500, 700, 1000, 1500, 2500, n_full]
# sweep_res = run_dilution_sweep(el_mat, rho_mat, lekki_gs.min_elevation, dt_s, sweep_ns; mode = :stride)

function print_sweep_table(sweep_res)
    @printf(
        "%7s | %7s | %7s | %9s | %6s | %8s | %15s | %9s\n",
        "N_sats", "A1 (%)", "A2 (%)", "ΔT_max(s)", "Gaps", "≥2→1", "Slant (km)", "Delay(ms)"
    )
    println("-"^92)
    for r in sweep_res
        range_str = isnan(r.min_rho_km) ? "N/A" : @sprintf("%.0f–%.0f", r.min_rho_km, r.max_rho_km)
        delay_str = isnan(r.mean_delay_ms) ? "N/A" : @sprintf("%.2f", r.mean_delay_ms)
        @printf(
            "%7d | %7.2f | %7.2f | %9.1f | %6d | %8d | %15s | %9s\n",
            r.actual_n,
            100 * r.a1,
            100 * r.a2,
            r.max_gap_s,
            r.n_gaps,
            r.loss_of_backup_count,
            range_str,
            delay_str
        )
    end
end

function save_sweep_csv(filepath::AbstractString, sweep_res)
    open(filepath, "w") do io
        println(io, "mode,requested_n,actual_n,a1,a2,max_gap_s,n_gaps,loss_of_backup_count,min_rho_km,max_rho_km,mean_delay_ms")
        for r in sweep_res
            @printf(
                io,
                "%s,%d,%d,%.6f,%.6f,%.3f,%d,%d,%.3f,%.3f,%.4f\n",
                String(r.mode),
                r.requested_n,
                r.actual_n,
                r.a1,
                r.a2,
                r.max_gap_s,
                r.n_gaps,
                r.loss_of_backup_count,
                r.min_rho_km,
                r.max_rho_km,
                r.mean_delay_ms
            )
        end
    end
end