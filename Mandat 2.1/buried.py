"""
Buried pipe

Water temperature along the buried pipe (steady state, water always flowing).
Normal case, same insulation as buried_trace.py, air.py and air_trace.py
so we can compare them.

- 25 mm of PUR, k = 0.025 W/m.K (installed in 2025, foam a bit aged)
- 1 m of soil on top of the insulation
- raw water at 0.5 °C, heated by the oil boiler (80 %, mazout) just enough
  for the water to leave the pipe at T_out_min
- flow 950 m3/day
- -35 °C at the ground surface (only ~0.5 % of the hours in the weather data are colder)

See buried_ideal.py for the best case and buried_worst.py for damaged insulation.
"""

import numpy as np
import matplotlib.pyplot as plt

# ---------------- Inputs ----------------

L = 5300.0          # pipe length [m]
OD = 0.168          # HDPE outside diameter [m]
ID = 0.14173        # HDPE inside diameter [m]
t_ins = 0.025       # PUR thickness [m]
cover = 1.0         # soil above the top of the insulation [m]
flow = 950.0        # [m3/day]

T_source = 0.5      # raw water before the boiler [°C]
T_out_min = 0.5     # lowest outlet temperature we accept [°C]
T_air = -35.0       # ground surface temperature [°C]

eta_boiler = 0.80   # boiler efficiency
HHV_oil = 39.0e6    # heating value of light mazout [J/L]

# water at about 275 K (table B.2)
rho = 1000.0        # [kg/m3]
mu = 0.001652       # [Pa.s]
cp = 4211.0         # [J/kg.K]
k_water = 0.574     # [W/m.K]

k_HDPE = 0.39       # [W/m.K]
k_PUR = 0.025       # because installed in 2025 [W/m.K]
k_soil = 1.50       # [W/m.K]

# ---------------- Calculations ----------------

D_ins = OD + 2 * t_ins      # outside diameter of the insulation [m]
z = cover + D_ins / 2       # depth of the pipe center [m]

# inside convection, Dittus-Boelter (n = 0.3 because the water cools down)
mdot = rho * flow / 86400
V = (flow / 86400) / (np.pi * ID**2 / 4)
Re = rho * V * ID / mu
Pr = mu * cp / k_water
Nu = 0.023 * Re**0.8 * Pr**0.3
h_i = Nu * k_water / ID

# resistances per meter of pipe [K.m/W]
R_conv = 1 / (h_i * np.pi * ID)
R_HDPE = np.log(OD / ID) / (2 * np.pi * k_HDPE)
R_PUR = np.log(D_ins / OD) / (2 * np.pi * k_PUR)

# soil: shape factor of a buried cylinder (z > 3D/2), R = 1/(S*k)
S = 2 * np.pi * L / np.log(4 * z / D_ins)
R_soil = 1 / (S * k_soil) * L    # times L to get it per meter

R_total = R_conv + R_HDPE + R_PUR + R_soil

# T_in needed to get T_out_min at the end (temperature equation solved for T_in)
T_in_needed = T_air + (T_out_min - T_air) * np.exp(L / (mdot * cp * R_total))

# boiler: heats the raw water from T_source to T_in_needed
Q_boiler = max(mdot * cp * (T_in_needed - T_source), 0)   # [W]
fuel = Q_boiler / (eta_boiler * HHV_oil) * 3600           # [L/h]
T_in = max(T_in_needed, T_source)                         # pipe inlet [°C]

# water temperature along the pipe, with the boiler and with no heating
x = np.linspace(0, L, 300)
T = T_air + (T_in - T_air) * np.exp(-x / (mdot * cp * R_total))
T_no_heat = T_air + (T_source - T_air) * np.exp(-x / (mdot * cp * R_total))

# ---------------- Results ----------------

print(f"Re = {Re:.0f}   Pr = {Pr:.2f}   Nu = {Nu:.1f}   h_i = {h_i:.0f} W/m2.K")
print(f"k: water {k_water}, HDPE {k_HDPE}, PUR {k_PUR}, soil {k_soil} W/m.K")
print(f"S = {S:.0f} m")
print(f"R [K.m/W]: conv {R_conv:.4f}, HDPE {R_HDPE:.4f}, PUR {R_PUR:.4f}, soil {R_soil:.4f}, total {R_total:.4f}")
print(f"Outlet temperature: {T[-1]:.2f} °C")
print(f"T_in needed for {T_out_min} °C at the outlet: {T_in_needed:.2f} °C")
print(f"Boiler: {Q_boiler/1000:.1f} kW, {fuel:.1f} L/h of mazout")
print(f"Outlet with no heating: {T_no_heat[-1]:.2f} °C")

plt.plot(x / 1000, T, label=f"With boiler ({Q_boiler/1000:.0f} kW)")
plt.plot(x / 1000, T_no_heat, "--", label="No heating")
plt.axhline(0, linestyle=":", label="Freezing point")
plt.xlabel("Distance along pipe [km]")
plt.ylabel("Temperature [°C]")
plt.title("Buried pipe")
plt.grid()
plt.legend()
plt.show()
