import math
import matplotlib.pyplot as plt

# SITE PARAMETERS (Dubai)
LATITUDE_DEG = 25.2
PHI = math.radians(LATITUDE_DEG)

# Time step in hours 
DT = 0.25


def declination_rad(day_of_year):
    """Returns solar declination delta(n) in radians."""
    delta_deg = 23.45 * math.sin(math.radians((360.0 / 365.0) * (day_of_year - 81)))
    return math.radians(delta_deg)


def sun_vector(delta, H, phi=PHI):
    """
    Returns unit vector s_hat = (s_e, s_n, s_z) in (East, North, Up) basis.
    delta, H, and phi must be in radians.
    """
    s_e = -math.cos(delta) * math.sin(H)
    s_n = math.sin(delta) * math.cos(phi) - math.cos(delta) * math.sin(phi) * math.cos(H)
    s_z = math.sin(delta) * math.sin(phi) + math.cos(delta) * math.cos(phi) * math.cos(H)
    return (s_e, s_n, s_z)


def panel_normal(tilt_deg):
    """Returns unit normal vector n_hat = (0, -sin(beta), cos(beta)) for a south-facing panel."""
    beta = math.radians(tilt_deg)
    return (0.0, -math.sin(beta), math.cos(beta))
    

# DOT PRODUCT & BEAM POWER P(n, H)

def beam_power(day_of_year, hour_from_noon, tilt_deg):
    """
    Computes instantaneous normalized direct beam power P(n, H).
    Returns 0 if Sun is at/below horizon (s_z <= 0) or behind panel (cos_theta <= 0).
    """
    delta = declination_rad(day_of_year)
    H = math.radians(15.0 * hour_from_noon)

    s_e, s_n, s_z = sun_vector(delta, H)
    if s_z <= 0:
        return 0.0

    n_e, n_n, n_z = panel_normal(tilt_deg)
    cos_theta = s_e * n_e + s_n * n_n + s_z * n_z

    return max(cos_theta, 0.0)


#  RIEMANN SUMS (DAILY & ANNUAL ENERGY)

def daily_energy(day_of_year, tilt_deg, dt=DT):
    """Integrates P(n, H) over 24 hours (-12h to +12h around solar noon) using a Riemann sum."""
    num_steps = int(24 / dt)
    total = 0.0
    for k in range(num_steps):
        # Midpoint of each slice
        t_k = -12.0 + (k + 0.5) * dt
        total += beam_power(day_of_year, t_k, tilt_deg) * dt
    return total


def annual_energy(tilt_deg, dt=DT):
    """Sums daily energy across all 365 days for a fixed tilt angle."""
    return sum(daily_energy(n, tilt_deg, dt) for n in range(1, 366))


def window_energy(days, tilt_deg, dt=DT):
    """Sums daily energy over a specific collection of day numbers (1..365)."""
    return sum(daily_energy(n, tilt_deg, dt) for n in days)


def best_tilt_for_window(days, min_deg=0, max_deg=60, dt=DT):
    """Returns (best_tilt_deg, max_window_energy) for a given day window."""
    best_b = min_deg
    best_e = -1.0
    for b in range(min_deg, max_deg + 1):
        e = window_energy(days, b, dt)
        if e > best_e:
            best_e = e
            best_b = b
    return best_b, best_e
    

if __name__ == "__main__":
    
    p_noon = beam_power(day_of_year=81, hour_from_noon=0.0, tilt_deg=25.2)
    e_day_81 = daily_energy(day_of_year=81, tilt_deg=25.2)
    print(f"Day 81 noon power P(81, 0): {p_noon:.4f}")
    print(f"Day 81 total energy: {e_day_81:.2f} peak sun-hours\n")


    best_tilt = 0
    best_energy = 2660.36

    # 2-season schedule (adjust day ranges if the seasons use different dates)
    summer_days = range(81, 266)
    winter_days = [n for n in range(1, 366) if n not in set(summer_days)]

    sum_tilt, sum_e = best_tilt_for_window(summer_days)
    win_tilt, win_e = best_tilt_for_window(winter_days)
    two_season_energy = sum_e + win_e

    # 4-season schedule (adjust day ranges to match 4 seasonal windows)
    seasons_4 = [
        range(1, 81),
        range(81, 173),
        range(173, 266),
        range(266, 366),
    ]
    four_results = [best_tilt_for_window(days) for days in seasons_4]
    four_season_energy = sum(e for _, e in four_results)
    
    gain_2v1 = ((two_season_energy - best_energy) / best_energy) * 100
    gain_4v1 = ((four_season_energy - best_energy) / best_energy) * 100
    gain_4v2 = ((four_season_energy - two_season_energy) / two_season_energy) * 100

    print(f"\n2-Season tilts: summer={sum_tilt}°, winter={win_tilt}° | Total: {two_season_energy:.2f} peak sun-hours")
    print(f"4-Season tilts: {[b for b, _ in four_results]} | Total: {four_season_energy:.2f} peak sun-hours")
    print(f"Gain (2-season vs fixed): {gain_2v1:.2f}%")
    print(f"Gain (4-season vs fixed): {gain_4v1:.2f}%")
    print(f"Extra gain (4-season vs 2-season): {gain_4v2:.2f}%")

    strategies = [
    f"Fixed\n({best_tilt}°)",
    f"2-Season\n({sum_tilt}°, {win_tilt}°)",
    "4-Season\n(45°, 0°, 1°, 48°)",
    ]
    energies = [best_energy, two_season_energy, four_season_energy]
    gains = [0.0, gain_2v1, gain_4v1]

    fig, ax = plt.subplots(figsize=(7.5, 4.5), dpi=300)
    bars = ax.bar(strategies, energies, width=0.52, color=["#5B7C99", "#2A9D8F", "#264653"])
    
    # Zoom y-axis slightly above baseline so the ~8.06% vs 8.07% difference stays legible
    y_min = 2350
    y_max = max(energies) * 1.03
    ax.set_ylim(y_min, y_max)
    
    ax.set_ylabel("Annual Direct Beam Energy (peak sun-hours)", fontsize=10.5)
    ax.set_title(
        "Annual Direct Beam Energy by Tilt Schedule in Dubai (25.2° N)",
        fontsize=11.5,
        fontweight="bold",
        pad=12,
    )
    ax.grid(axis="y", linestyle="--", alpha=0.4)
    ax.set_axisbelow(True)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    
    # Annotate each bar with exact peak sun-hours and gain over fixed tilt
    for bar, val, gain in zip(bars, energies, gains):
        label_text = f"{val:.2f} h\n(baseline)" if gain == 0.0 else f"{val:.2f} h\n( {gain:.2f}%)"
        ax.text(
            bar.get_x() + bar.get_width() / 2,
            val + (y_max - y_min) * 0.015,
            label_text,
            ha="center",
            va="bottom",
            fontsize=9,
            fontweight="bold",
        )
    
    plt.tight_layout()
    plt.savefig("dubai_tilt_schedules.png", dpi=300, bbox_inches="tight")
    print("\nSaved figure to dubai_tilt_schedules.png")

    for beta in range(0, 61):
        e_year = annual_energy(tilt_deg=beta)
        if e_year > best_energy:
            best_energy = e_year
            best_tilt = beta

    print(f"Optimal fixed tilt for Dubai (25.2° N): {best_tilt}°")
    print(f"Maximum annual beam energy: {best_energy:.2f} peak sun-hours")




    
