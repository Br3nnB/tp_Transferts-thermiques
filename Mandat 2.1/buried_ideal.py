"""
Buried pipe - ideal case

Water temperature along the buried pipe in steady state (water always flowing).
This is the "perfect conditions" case: GF Urecon DR 13.5 pipe with brand new
PUR insulation (k = 0.018). In real life the foam ages and k goes up (more like
0.023-0.028 after some years), so this is the best we could hope for.

Conditions:
- 50 mm of PUR, k = 0.018 W/m.K
- 3 m of soil on top of the insulation
- raw water at 0.5 °C, heated to 3 °C by the oil boiler (80 %, mazout)
- flow 950 m3/day
- -35 °C at the ground surface (only ~0.5 % of the hours in the Puvirnituq
  data are colder than that)

See buried_worst.py for the bad case.
"""

import numpy as np
import matplotlib.pyplot as plt

# ---------------- Inputs ----------------

# Pipe (wall thickness is calculated from OD and ID)
L = 5300.0                 # Pipe length [m]
OD = 0.168                 # HDPE outside diameter [m]
ID = 0.14173               # HDPE inside diameter [m]

# Insulation and burial
t_insulation = 0.05      # PUR insulation thickness [m]
cover = 3.0                # Soil above the top of the insulation [m]

# Flow
flow_m3_day = 950.0        # Volumetric flow [m^3/day]
flow_fraction = 1.0        # 1.0 = 100%, 0.1 = 10%, etc.

# Temperatures
T_source_C = 0.5           # Raw water before the boiler [°C]
T_in_C = 3.0               # Water after the boiler, so pipe inlet [°C]
T_out_min_C = 0.5          # Lowest outlet temperature we accept [°C]
T_air_C = -35              # Ground surface (air) temperature [°C]

# Oil boiler (mazout)
eta_boiler = 0.80          # Boiler efficiency [-]
HHV_oil = 38.68e6          # Heating value of mazout [J/L]

# Water properties at about 280 K
rho_water = 999.9          # Density [kg/m^3]
mu_water = 0.001422        # Dynamic viscosity [Pa.s]
cp_water = 4200.0          # Specific heat [J/(kg.K)]
k_water = 0.575            # Thermal conductivity [W/(m.K)]

# Conductivities
k_HDPE = 0.39              # [W/(m.K)]
k_PUR = 0.018              # [W/(m.K)]
k_soil = 1.50              # [W/(m.K)]

N_points = 300             # Number of points for the graph

# ---------------- Geometry ----------------

if ID >= OD:
    raise ValueError("ID must be smaller than OD.")
t_pipe = (OD - ID) / 2.0

D_pipe_outer = OD
D_inner = ID

r_inner = D_inner / 2.0
r_pipe_outer = D_pipe_outer / 2.0
r_ins_outer = r_pipe_outer + t_insulation
D_ins_outer = 2.0 * r_ins_outer

# Depth of the pipe center (cover is measured to the top of the insulation)
z_center = cover + r_ins_outer

# ---------------- Inside convection (Dittus-Boelter) ----------------

Vdot = (flow_m3_day / 86400.0) * flow_fraction
mdot = rho_water * Vdot
velocity = Vdot / (np.pi * D_inner**2 / 4.0)

Re = rho_water * velocity * D_inner / mu_water
Pr = mu_water * cp_water / k_water

if Re <= 10000:
    raise ValueError(f"Re = {Re:.0f} <= 10,000: Dittus-Boelter not valid.")

# n = 0.3 because the water is cooling down
Nu = 0.023 * Re**0.8 * Pr**0.3
h_i = Nu * k_water / D_inner

# ---------------- Resistances per meter [K.m/W] ----------------

Rconv_prime = 1.0 / (h_i * np.pi * D_inner)
R_HDPE_prime = np.log(r_pipe_outer / r_inner) / (2.0 * np.pi * k_HDPE)
R_PUR_prime = np.log(r_ins_outer / r_pipe_outer) / (2.0 * np.pi * k_PUR)

# Soil: shape factor of a buried horizontal cylinder, z > 3D/2
# S = 2*pi*L / ln(4z/D) and R = 1/(S*k)
S_soil = 2.0 * np.pi * L / np.log(4.0 * z_center / D_ins_outer)
R_soil = 1.0 / (S_soil * k_soil)
R_soil_prime = R_soil * L          # back to per meter

R_total_prime = Rconv_prime + R_HDPE_prime + R_PUR_prime + R_soil_prime

# ---------------- Water temperature along the pipe ----------------

# T(x) = T_env + (T_in - T_env) * exp(-x / (mdot*cp*R'))
x = np.linspace(0.0, L, N_points)
T_water_C = T_air_C + (T_in_C - T_air_C) * np.exp(
    -x / (mdot * cp_water * R_total_prime)
)

# ---------------- Oil boiler ----------------

# Power to heat the water from T_source to T_in
Q_boiler = mdot * cp_water * max(T_in_C - T_source_C, 0.0)
fuel_L_per_h = Q_boiler / (eta_boiler * HHV_oil) * 3600.0   # mazout [L/h]

# What T_in do we really need to get T_out_min at the end?
# Same equation as above, solved for T_in
NTU = L / (mdot * cp_water * R_total_prime)
T_in_needed_C = T_air_C + (T_out_min_C - T_air_C) * np.exp(NTU)
Q_boiler_needed = mdot * cp_water * max(T_in_needed_C - T_source_C, 0.0)

# ---------------- Results ----------------

print(f"OD / ID / thickness     = {OD*1000:.2f} / {ID*1000:.2f} / {t_pipe*1000:.2f} mm")
print(f"Velocity                = {velocity:.4f} m/s")
print(f"Mass flow               = {mdot:.4f} kg/s")
print(f"Reynolds                = {Re:,.0f}")
print(f"Prandtl                 = {Pr:.3f}")
print(f"Nusselt                 = {Nu:.2f}")
print(f"h_i                     = {h_i:.2f} W/(m^2.K)")
print(f"k_water / HDPE / PUR / soil = {k_water} / {k_HDPE} / {k_PUR} / {k_soil} W/(m.K)")
print(f"Soil shape factor S     = {S_soil:,.1f} m")
print(f"Soil R = 1/(S*k)        = {R_soil:.3e} K/W")
print("Resistances per unit length [K.m/W]:")
print(f"  Convection            = {Rconv_prime:.5f}")
print(f"  HDPE                  = {R_HDPE_prime:.5f}")
print(f"  PU Insulation         = {R_PUR_prime:.5f}")
print(f"  Soil                  = {R_soil_prime:.5f}")
print(f"  Total                 = {R_total_prime:.5f}")
print(f"Outlet temperature      = {T_water_C[-1]:.3f} °C")
print("Oil boiler (mazout):")
print(f"  Water heated          = {T_source_C:.2f} -> {T_in_C:.2f} °C")
print(f"  Boiler heat output    = {Q_boiler/1000:.1f} kW")
print(f"  Fuel consumption      = {fuel_L_per_h:.2f} L/h  (efficiency {eta_boiler:.0%})")
print(f"  T_in needed for T_out >= {T_out_min_C} °C : {T_in_needed_C:.2f} °C"
      f"  ->  {Q_boiler_needed/1000:.1f} kW")

# ---------------- Graph ----------------

plt.figure()
plt.plot(x / 1000.0, T_water_C, label="Water temperature")
plt.axhline(0.0, linestyle=":", label="Freezing point")
plt.xlabel("Distance along pipe [km]")
plt.ylabel("Temperature [°C]")
plt.title("Water temperature along the pipeline")
plt.grid(True)
plt.legend()
plt.tight_layout()
plt.show()
