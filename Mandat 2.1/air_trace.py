"""
Pipe above ground with heat tracing (tracing only, no boiler)

Same pipe as air.py, but the heat comes from a heat tracing cable on the
outside of the HDPE pipe, under the PUR, instead of the boiler. I assume its
heat spreads evenly around the pipe. The cable is on a thermostat, so it only
gives what is needed to keep the water at T_out_min.

- 25 mm of PUR, k = 0.025 W/m.K (same as buried.py, buried_trace.py and air.py)
- wind 5 m/s across the pipe
- raw water at 0.5 °C, goes in the pipe without being heated
- flow 950 m3/day
- air at -35 °C
- I neglect radiation to the sky
- electricity from the diesel power plant (40 %)

Per meter of pipe:

  water --R_in-- cable --R_out-- outside air

  R_in  = inside convection + HDPE         (cable to water)
  R_out = PUR + outside convection (wind)  (cable to air)

Heat balance on the cable:
  q_trace = (T_cable - T_water)/R_in + (T_cable - T_air)/R_out

If the water stays at the same temperature, no heat goes into it, so the cable
is at the water temperature and all its heat goes out through R_out:
  q_trace = (T_water - T_air) / R_out
I check it by going along the pipe 1 m at a time.
"""

import numpy as np
import matplotlib.pyplot as plt

# ---------------- Inputs ----------------

L = 5300.0          # pipe length [m]
OD = 0.168          # HDPE outside diameter [m]
ID = 0.14173        # HDPE inside diameter [m]
t_ins = 0.025       # PUR thickness [m]
flow = 950.0        # [m3/day]

T_source = 0.5      # raw water = pipe inlet (no boiler) [°C]
T_out_min = 0.5     # lowest outlet temperature we accept [°C]
T_air = -35.0       # air temperature [°C]
wind = 5.0          # wind speed [m/s]

eta_plant = 0.40    # diesel power plant efficiency
HHV_diesel = 36.0e6 # heating value of diesel [J/L]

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

R_in = R_conv + R_HDPE      # cable to water
R_out = R_PUR + R_ext       # cable to air
R_total = R_in + R_out

# cable power needed to keep the water at T_out_min the whole way
q_trace = max((T_out_min - T_air) / R_out, 0)       # [W/m]
Q_trace = q_trace * L                               # [W]
diesel = Q_trace / (eta_plant * HHV_diesel) * 3600     # [L/h] burned at the plant

# same cable if the pump stops: standing water kept just above 0 °C
q_stopped = (0 - T_air) / R_out                     # [W/m]

# check: water temperature along the pipe, 1 m at a time
dx = 1.0
T_water = T_source
T = [T_water]
for i in range(int(L / dx)):
    T_cable = (q_trace + T_water / R_in + T_air / R_out) / (1 / R_in + 1 / R_out)
    q_water = (T_cable - T_water) / R_in              # heat into the water [W/m]
    T_water += q_water * dx / (mdot * cp)
    T.append(T_water)
x = np.arange(len(T)) * dx

# same pipe with no heating at all, to compare
T_no_heat = T_air + (T_source - T_air) * np.exp(-x / (mdot * cp * R_total))

# ---------------- Results ----------------

print(f"Water: Re = {Re:.0f}   Pr = {Pr:.2f}   Nu = {Nu:.1f}   h_i = {h_i:.0f} W/m2.K")
print(f"Air:   Re = {Re_air:.0f}   Pr = {Pr_air:.2f}   Nu = {Nu_air:.1f}   h_ext = {h_ext:.1f} W/m2.K")
print(f"k: water {k_water}, HDPE {k_HDPE}, PUR {k_PUR}, air {k_air} W/m.K")
print(f"R [K.m/W]: conv {R_conv:.4f}, HDPE {R_HDPE:.4f}, PUR {R_PUR:.4f}, ext {R_ext:.4f}")
print(f"R_in = {R_in:.4f}, R_out = {R_out:.4f} K.m/W")
print(f"Cable power needed: {q_trace:.1f} W/m -> {Q_trace/1000:.1f} kW, {diesel:.1f} L/h of diesel at the plant")
print(f"Pump stopped: {q_stopped:.1f} W/m keeps the standing water at 0 °C (same cable is enough)")
print(f"Outlet temperature: {T[-1]:.2f} °C with tracing, {T_no_heat[-1]:.2f} °C with no heating")

plt.plot(x / 1000, T, label=f"With tracing ({q_trace:.1f} W/m)")
plt.plot(x / 1000, T_no_heat, "--", label="No heating")
plt.axhline(0, linestyle=":", label="Freezing point")
plt.xlabel("Distance along pipe [km]")
plt.ylabel("Temperature [°C]")
plt.title("Pipe above ground with heat tracing (no boiler)")
plt.grid()
plt.legend()
plt.show()
