
\"\"\"pv_model.py
Advanced steady-state model to estimate PV module temperature and relative efficiency
based on roof surface temperature, roof albedo/pigmentation, air gap, wind speed, PV type, etc.

Run: python pv_model.py
\"\"\"
import math
import csv
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# ---------------------- Physical constants ----------------------
SIGMA = 5.670374419e-8  # Stefan-Boltzmann (W/m2 K4)

# ---------------------- Default parameters (client-editable) ----------------------
# Environmental / system inputs (example based on your case)
G = 1000.0             # Solar irradiance (W/m2)
T_ambient = 30.0       # Ambient air temperature (°C)
T_roof_black = 78.0    # Black roof surface temp (°C) -- user provided
T_roof_cool = 38.0     # Cool roof surface temp (°C) -- user provided (you said 38)
albedo_black = 0.05    # typical black
albedo_cool = 0.45     # SRI 11 in practice may map to albedo ~0.45 (tunable)
air_gap = 0.10         # m (gap between panel back and roof) - user can change
wind_speed = 1.0       # m/s (affects convective coefficient)
pv_area = 1.0          # m2 (per-module basis)
eta_ref = 0.18         # reference electrical efficiency at STC (fraction)
temp_coeff = -0.004    # per °C (i.e., -0.4 %/°C)
bifaciality = 0.7      # fraction of back-side conversion for bifacial modules
view_factor = 0.5      # fraction of reflected irradiance seen by module back surface
emissivity_module = 0.88  # module IR emissivity

# Pigmentation / roofing material factor (from literature, small delta adjustments)
# We'll map a few qualitative choices to a small temp offset (°C) -- these are adjustable
roof_pigment_offsets = {
    "unpigmented": +2.7,   # unpigmented tends to be hotter
    "Fe2O3": -0.5,
    "TiO2": -1.5,
    "basalt": -0.8,
    "clay_tile": -1.2,
    "metal_box": 0.0,
    "metal_orientile": +0.5
}

# ---------------------- Helper functions ----------------------
def sky_temperature(T_ambient):
    \"\"\"Estimate effective sky temperature (K) for radiative loss approx.
    A simple empirical approximation: T_sky ≈ T_ambient - 6 to 8 °C.
    Returns Kelvin.\"\"\"
    return (T_ambient - 6.0) + 273.15

def convective_coefficient(wind_speed):
    \"\"\"Estimate convective heat transfer coefficient h_c (W/m2K).
    Simple empirical correlation: h_c ≈ 5 + 3 * wind_speed (typical range 5-20)\"\"\"
    return 5.0 + 3.0 * wind_speed

def conduction_coefficient(air_gap_m):
    \"\"\"Effective conduction between module and roof through air gap (W/m2K).
    This is a very approximate model: use thermal conductivity of air (~0.025 W/mK)
    divided by gap thickness, multiplied by an empirical factor for contact/geometry.\"\"\"
    k_air = 0.025
    # empirical factor to account for non-ideal conduction paths
    geom_factor = 0.6
    return geom_factor * k_air / max(air_gap_m, 0.001)

def absorbed_solar_module(G, absorptance=0.9):
    \"\"\"Absorbed solar power per m2 by the module (W/m2).\"\"\"
    return G * absorptance

def back_reflected_irradiance(G, albedo, view_factor=view_factor):
    \"\"\"Estimate back-side irradiance incident on module from roof reflection (W/m2).\"\"\"
    return G * albedo * view_factor

# ---------------------- Energy balance & solver ----------------------
def net_heat_flux(T_module_C, G, T_ambient_C, T_roof_C, albedo, is_bifacial=False,
                  air_gap_m=0.1, wind_speed=1.0, absorptance=0.9, eta_ref=0.18):
    \"\"\"Compute net heat flux (W/m2) into module for a guessed module temp.
    Positive net flux means module would heat up (T higher), negative means it would cool.\"\"\"
    TmK = T_module_C + 273.15
    TaK = T_ambient_C + 273.15
    TrK = T_roof_C + 273.15

    Q_abs = absorbed_solar_module(G, absorptance=absorptance)  # W/m2 absorbed by module
    Q_elec = eta_ref * G                                   # W/m2 converted to electricity (removed)
    # Back-side additional absorbed for bifacial modules:
    if is_bifacial:
        Q_back = back_reflected_irradiance(G, albedo, view_factor=view_factor) * absorptance
    else:
        Q_back = 0.0

    # Convective loss to ambient:
    h_c = convective_coefficient(wind_speed)
    Q_conv = h_c * (T_module_C - T_ambient_C)

    # Radiative loss to sky and surroundings (approx using sky temp):
    T_skyK = sky_temperature(T_ambient_C)
    Q_rad = emissivity_module * SIGMA * (TmK**4 - T_skyK**4)

    # Conduction to roof through air gap (approx):
    k_cond = conduction_coefficient(air_gap_m)
    Q_cond = k_cond * (T_module_C - T_roof_C)

    # Net heat into module (positive means module warms up)
    net = (Q_abs + Q_back - Q_elec) - (Q_conv + Q_rad + Q_cond)
    return net

def solve_module_temperature(G, T_ambient_C, T_roof_C, albedo, is_bifacial=False,
                             air_gap_m=0.1, wind_speed=1.0, absorptance=0.9, eta_ref=0.18,
                             T_min= -20.0, T_max= 120.0, tol=0.01, max_iter=200):
    \"\"\"Solve for steady-state module temp (°C) where net_heat_flux == 0 using bisection-like search.\"\"\"
    f = lambda T: net_heat_flux(T, G, T_ambient_C, T_roof_C, albedo, is_bifacial, air_gap_m, wind_speed, absorptance, eta_ref)

    low = T_min
    high = T_max
    f_low = f(low)
    f_high = f(high)
    if f_low * f_high > 0:
        # If no sign change, try expanding bounds modestly
        low = T_ambient_C - 100.0
        high = max(T_roof_C + 100.0, T_ambient_C + 150.0)
        f_low = f(low)
        f_high = f(high)
        if f_low * f_high > 0:
            # fallback: return a simple estimate (linearised)
            # module temp ≈ ambient + (absorbed - elec)/(h_c + k_cond)
            h_c = convective_coefficient(wind_speed)
            k_cond = conduction_coefficient(air_gap_m)
            approx = T_ambient_C + (absorbed_solar_module(G) * (1.0) - eta_ref * G) / (h_c + k_cond + 1e-6)
            return approx

    # Bisection method
    for i in range(max_iter):
        mid = 0.5 * (low + high)
        f_mid = f(mid)
        if abs(f_mid) < tol:
            return mid
        if f_low * f_mid < 0:
            high = mid
            f_high = f_mid
        else:
            low = mid
            f_low = f_mid
    return mid  # best estimate

# ---------------------- Performance conversion ----------------------
def electrical_efficiency_at_temp(eta_ref, T_module_C, T_stc=25.0, temp_coeff=-0.004):
    \"\"\"Compute relative electrical efficiency at module temp (fraction of STC).\"\"\"
    return eta_ref * max(0.0, 1.0 + temp_coeff * (T_module_C - T_stc))

def relative_percent(v_fraction):
    return 100.0 * v_fraction

# ---------------------- High-level runner (client inputs) ----------------------
def run_case(case_name, T_roof, albedo, pigment='metal_box', is_bifacial=False, **kwargs):
    # Apply pigment offset as small delta to roof temp (based on literature)
    pigment_offset = roof_pigment_offsets.get(pigment, 0.0)
    T_roof_adj = T_roof + pigment_offset

    T_module = solve_module_temperature(G, T_ambient, T_roof_adj, albedo,
                                        is_bifacial=is_bifacial, air_gap_m=air_gap,
                                        wind_speed=wind_speed, eta_ref=eta_ref)
    eta_at_T = electrical_efficiency_at_temp(eta_ref, T_module, T_stc=25.0, temp_coeff=temp_coeff)
    # Also compute bifacial boost (irradiance gain)
    if is_bifacial:
        I_back = back_reflected_irradiance(G, albedo, view_factor=view_factor)
        irradiance_gain = 1.0 + bifaciality * I_back / G
    else:
        irradiance_gain = 1.0 + 0.02 * albedo  # small scatter/reflection for monofacial

    # Effective electrical power per m2 relative to STC:
    power_per_m2 = eta_at_T * irradiance_gain  # units W/m2 at these conditions? it's proportional
    return {
        "case": case_name,
        "T_roof_input_C": T_roof,
        "T_roof_adj_pigment_C": T_roof_adj,
        "albedo": albedo,
        "is_bifacial": is_bifacial,
        "T_module_C": T_module,
        "eta_at_T_fraction": eta_at_T,
        "irradiance_gain": irradiance_gain,
        "power_per_m2_relative": power_per_m2
    }

# ---------------------- Main example and CSV/plot output ----------------------
if __name__ == '__main__':
    out_path = Path('comparison_results.csv')
    log_path = Path('pv_model.log')

    # Example cases: black roof vs cool roof for mono & bifacial modules
    cases = [
        run_case("Monofacial - Black", T_roof_black, albedo_black, pigment='metal_box', is_bifacial=False),
        run_case("Monofacial - Cool",  T_roof_cool,  albedo_cool,  pigment='TiO2',      is_bifacial=False),
        run_case("Bifacial - Black",   T_roof_black, albedo_black, pigment='metal_box', is_bifacial=True),
        run_case("Bifacial - Cool",    T_roof_cool,  albedo_cool,  pigment='TiO2',      is_bifacial=True)
    ]

    # Save CSV
    df = pd.DataFrame(cases)
    df.to_csv(out_path, index=False)

    # Save simple log
    with log_path.open('w') as f:
        f.write('PV model run\\n')
        f.write(f'Ambient T (C): {T_ambient}\\n')
        f.write(f'Irradiance G (W/m2): {G}\\n')
        f.write('\\nCases:\\n')
        for c in cases:
            f.write(str(c) + '\\n')

    # Print summary to console
    print('\\n--- PV Model Summary ---')
    print(df[['case','T_roof_input_C','T_module_C','eta_at_T_fraction','irradiance_gain']].to_string(index=False))

    # Plot results: module temps and relative power (normalized)
    fig, axes = plt.subplots(1,2, figsize=(10,4))
    df_plot = df.copy()
    df_plot['eta_pct'] = df_plot['eta_at_T_fraction'] * 100.0 / (eta_ref * 100.0)  # relative percent ~ (eta/eta_ref)
    axes[0].bar(df_plot['case'], df_plot['T_module_C'])
    axes[0].set_ylabel('Module temp (°C)')
    axes[0].tick_params(axis='x', rotation=45)
    axes[1].bar(df_plot['case'], df_plot['power_per_m2_relative'])
    axes[1].set_ylabel('Relative power metric (eta*irradiance_gain)')
    axes[1].tick_params(axis='x', rotation=45)
    plt.tight_layout()
    plt.savefig('comparison.png')
    plt.show()
