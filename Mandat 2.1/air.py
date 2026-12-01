"""
Pipe above ground

Same as buried.py but the pipe is outside in the wind instead of in the
soil. The soil resistance is replaced by forced convection on the outside
of the insulation (Churchill-Bernstein, cylinder in cross flow).

- 25 mm of PUR, k = 0.025 W/m.K (same as buried.py, buried_trace.py and air_trace.py)
- wind 5 m/s across the pipe
- raw water at 0.5 °C, heated by the oil boiler (80 %, mazout) just enough
  for the water to leave the pipe at T_out_min
- flow 950 m3/day
- air at -35 °C
- I neglect radiation to the sky
"""

import numpy as np
import matplotlib.pyplot as plt

# ---------------- Inputs ----------------

L = 5300.0          # pipe length [m]
OD = 0.168          # HDPE outside diameter [m]
ID = 0.14173        # HDPE inside diameter [m]
t_ins = 0.025       # PUR thickness [m]
flow = 950.0        # [m3/day]

T_source = 0.5      # raw water before the boiler [°C]
T_out_min = 0.5     # lowest outlet temperature we accept [°C]
T_air = -35.0       # air temperature [°C]
wind = 5.0          # wind speed [m/s]

eta_boiler = 0.80   # boiler efficiency
HHV_oil = 39.0e6    # heating value of light mazout [J/L]

# water at about 275 K (table B.2)
rho = 1000.0        # [kg/m3]
mu = 0.001652       # [Pa.s]
cp = 4211.0         # [J/kg.K]
k_water = 0.574     # [W/m.K]

# air at about -35 °C (between the 200 K and 250 K values of the table)
rho_air = 1.48      # [kg/m3]
mu_air = 1.53e-5    # [Pa.s]
cp_air = 1006.0     # [J/kg.K]
k_air = 0.0213      # [W/m.K]

k_HDPE = 0.39       # [W/m.K]
k_PUR = 0.025       # because installed in 2025 [W/m.K]

# ---------------- Calculations ----------------

D_ins = OD + 2 * t_ins      # outside diameter of the insulation [m]

# inside convection, Dittus-Boelter (n = 0.3 because the water cools down)
mdot = rho * flow / 86400
V = (flow / 86400) / (np.pi * ID**2 / 4)
Re = rho * V * ID / mu
Pr = mu * cp / k_water
Nu = 0.023 * Re**0.8 * Pr**0.3
h_i = Nu * k_water / ID

# outside convection with the wind, Churchill-Bernstein
Re_air = rho_air * wind * D_ins / mu_air
Pr_air = mu_air * cp_air / k_air
Nu_air = 0.3 + (0.62 * Re_air**0.5 * Pr_air**(1/3) / (1 + (0.4 / Pr_air)**(2/3))**0.25) \
    * (1 + (Re_air / 282000)**(5/8))**(4/5)
h_ext = Nu_air * k_air / D_ins

# resistances per meter of pipe [K.m/W]
R_conv = 1 / (h_i * np.pi * ID)
R_HDPE = np.log(OD / ID) / (2 * np.pi * k_HDPE)
R_PUR = np.log(D_ins / OD) / (2 * np.pi * k_PUR)
R_ext = 1 / (h_ext * np.pi * D_ins)

R_total = R_conv + R_HDPE + R_PUR + R_ext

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

print(f"Water: Re = {Re:.0f}   Pr = {Pr:.2f}   Nu = {Nu:.1f}   h_i = {h_i:.0f} W/m2.K")
print(f"Air:   Re = {Re_air:.0f}   Pr = {Pr_air:.2f}   Nu = {Nu_air:.1f}   h_ext = {h_ext:.1f} W/m2.K")
print(f"k: water {k_water}, HDPE {k_HDPE}, PUR {k_PUR}, air {k_air} W/m.K")
print(f"R [K.m/W]: conv {R_conv:.4f}, HDPE {R_HDPE:.4f}, PUR {R_PUR:.4f}, ext {R_ext:.4f}, total {R_total:.4f}")
print(f"Outlet temperature: {T[-1]:.2f} °C")
print(f"T_in needed for {T_out_min} °C at the outlet: {T_in_needed:.2f} °C")
print(f"Boiler: {Q_boiler/1000:.1f} kW, {fuel:.1f} L/h of mazout")
print(f"Outlet with no heating: {T_no_heat[-1]:.2f} °C")

plt.plot(x / 1000, T, label=f"With boiler ({Q_boiler/1000:.0f} kW)")
plt.plot(x / 1000, T_no_heat, "--", label="No heating")
plt.axhline(0, linestyle=":", label="Freezing point")
plt.xlabel("Distance along pipe [km]")
plt.ylabel("Temperature [°C]")
plt.title("Pipe above ground")
plt.grid()
plt.legend()
plt.show()
