"""
Pipe above ground with heat tracing

Same as air.py but with a heat tracing cable on the outside of the HDPE
pipe, under the PUR. I assume its heat spreads evenly around the pipe.

Conditions:
- 50 mm of PUR, k = 0.025 W/m.K
- wind 5 m/s perpendicular to the pipe
- raw water at 0.5 °C, heated to 3 °C by the oil boiler (80 %, mazout)
- flow 950 m3/day
- air at -35 °C
- I neglect radiation to the sky
- total heating = boiler (mazout) + heat tracing (electric)

How the cable is modeled (per meter of pipe):

  water --R_in-- cable --R_out-- outside air

  R_in  = inside convection + HDPE        (cable to water)
  R_out = PUR + outside convection (wind) (cable to air)

Heat balance on the cable:
  q_trace = (T_cable - T_water)/R_in + (T_cable - T_air)/R_out
Then I go along the pipe 1 m at a time and update the water temperature.
"""

import numpy as np
import matplotlib.pyplot as plt

# ---------------- Inputs ----------------

# Pipe (wall thickness is calculated from OD and ID)
L = 5300.0                 # Pipe length [m]
OD = 0.168                 # HDPE outside diameter [m]
ID = 0.14173               # HDPE inside diameter [m]

# Insulation
t_insulation = 0.05        # PUR insulation thickness [m]

# Flow
flow_m3_day = 950.0        # Volumetric flow [m^3/day]
flow_fraction = 1.0        # 1.0 = 100%, 0.1 = 10%, etc.

# Temperatures and wind
T_source_C = 0.5           # Raw water before the boiler [°C]
T_in_C = 3.0               # Water after the boiler, so pipe inlet [°C]
T_out_min_C = 0.5          # Lowest outlet temperature we accept [°C]
T_air_C = -35              # Outside air temperature [°C]
wind_speed = 5.0           # Wind speed across the pipe [m/s]

# Oil boiler (mazout)
eta_boiler = 0.80          # Boiler efficiency [-]
HHV_oil = 38.68e6          # Heating value of mazout [J/L]

# Heat tracing
q_trace = 10             # Cable power per meter of pipe [W/m]

# Water properties at about 280 K
rho_water = 999.9          # Density [kg/m^3]
mu_water = 0.001422        # Dynamic viscosity [Pa.s]
cp_water = 4200.0          # Specific heat [J/(kg.K)]
k_water = 0.575            # Thermal conductivity [W/(m.K)]

# Air properties at about -35 °C (interpolated between 200 K and 250 K)
rho_air = 1.48             # Density [kg/m^3]
mu_air = 1.53e-5           # Dynamic viscosity [Pa.s]
cp_air = 1006.0            # Specific heat [J/(kg.K)]
k_air = 0.0213             # Thermal conductivity [W/(m.K)]

# Conductivities
k_HDPE = 0.39              # [W/(m.K)]
k_PUR = 0.025              # because installed in 2025 [W/(m.K)]

dx = 1.0                   # Step along the pipe [m]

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

# ---------------- Outside convection, wind (Churchill-Bernstein) ----------------

# D used here is the outside diameter of the insulation
Re_air = rho_air * wind_speed * D_ins_outer / mu_air
Pr_air = mu_air * cp_air / k_air

if Re_air * Pr_air < 0.2:
    raise ValueError("Re*Pr < 0.2: Churchill-Bernstein not valid.")

Nu_air = 0.3 + (
    0.62 * Re_air**0.5 * Pr_air**(1/3)
    / (1 + (0.4 / Pr_air)**(2/3))**0.25
) * (1 + (Re_air / 282000)**(5/8))**(4/5)

h_ext = Nu_air * k_air / D_ins_outer

# ---------------- Resistances per meter [K.m/W] ----------------

Rconv_prime = 1.0 / (h_i * np.pi * D_inner)
R_HDPE_prime = np.log(r_pipe_outer / r_inner) / (2.0 * np.pi * k_HDPE)
R_PUR_prime = np.log(r_ins_outer / r_pipe_outer) / (2.0 * np.pi * k_PUR)
R_ext_prime = 1.0 / (h_ext * np.pi * D_ins_outer)

# Inside and outside of the cable
R_in_prime = Rconv_prime + R_HDPE_prime      # cable to water
R_out_prime = R_PUR_prime + R_ext_prime      # cable to air
R_total_prime = R_in_prime + R_out_prime

# Cable power that would exactly cancel the heat loss at T_in
q_needed = (T_in_C - T_air_C) / R_out_prime

# ---------------- Water temperature along the pipe ----------------

N_steps = int(L / dx)
x = np.arange(N_steps + 1) * dx

T_water = T_in_C
temperatures = [T_water]
cable_temps = []

for _ in range(N_steps):

    # Cable temperature from the heat balance on the cable
    T_cable = (
        q_trace
        + T_water / R_in_prime
        + T_air_C / R_out_prime
    ) / (
        1 / R_in_prime
        + 1 / R_out_prime
    )
    cable_temps.append(T_cable)

    # Heat going from the cable into the water [W/m]
    q_water = (T_cable - T_water) / R_in_prime

    # New water temperature after dx
    T_water += q_water * dx / (mdot * cp_water)

    temperatures.append(T_water)

T_water_C = np.array(temperatures)

# Same pipe without tracing, to compare
T_no_trace_C = T_air_C + (T_in_C - T_air_C) * np.exp(
    -x / (mdot * cp_water * R_total_prime)
)

# ---------------- Oil boiler ----------------

# Power to heat the water from T_source to T_in
Q_boiler = mdot * cp_water * max(T_in_C - T_source_C, 0.0)
fuel_L_per_h = Q_boiler / (eta_boiler * HHV_oil) * 3600.0   # mazout [L/h]
Q_trace_total = q_trace * L                                 # cable power [W]

# What T_in do we really need to get T_out_min at the end?
# With the cable, it's like the air is warmer: T_eq = T_air + q_trace*R_out
NTU = L / (mdot * cp_water * R_total_prime)
T_eq_C = T_air_C + q_trace * R_out_prime
T_in_needed_C = T_eq_C + (T_out_min_C - T_eq_C) * np.exp(NTU)
Q_boiler_needed = mdot * cp_water * max(T_in_needed_C - T_source_C, 0.0)

# ---------------- Results ----------------

print(f"OD / ID / thickness     = {OD*1000:.2f} / {ID*1000:.2f} / {t_pipe*1000:.2f} mm")
print(f"Insulated OD            = {D_ins_outer*1000:.1f} mm")
print(f"Velocity                = {velocity:.4f} m/s")
print(f"Mass flow               = {mdot:.4f} kg/s")
print("Water (inside):")
print(f"  Reynolds              = {Re:,.0f}")
print(f"  Prandtl               = {Pr:.3f}")
print(f"  Nusselt               = {Nu:.2f}")
print(f"  h_i                   = {h_i:.2f} W/(m^2.K)")
print(f"Air (outside, wind {wind_speed} m/s):")
print(f"  Reynolds              = {Re_air:,.0f}")
print(f"  Prandtl               = {Pr_air:.3f}")
print(f"  Nusselt               = {Nu_air:.2f}")
print(f"  h_ext                 = {h_ext:.2f} W/(m^2.K)")
print(f"k_water / HDPE / PUR / air = {k_water} / {k_HDPE} / {k_PUR} / {k_air} W/(m.K)")
print("Resistances per unit length [K.m/W]:")
print(f"  Internal convection   = {Rconv_prime:.5f}")
print(f"  HDPE                  = {R_HDPE_prime:.5f}")
print(f"  PU Insulation         = {R_PUR_prime:.5f}")
print(f"  External convection   = {R_ext_prime:.5f}")
print(f"  R_in  (cable->water)  = {R_in_prime:.5f}")
print(f"  R_out (cable->air)    = {R_out_prime:.5f}")
print("Heat tracing:")
print(f"  q_trace               = {q_trace:.1f} W/m")
print(f"  Total tracing power   = {q_trace * L / 1000:.1f} kW")
print(f"  q needed to hold T_in = {q_needed:.1f} W/m")
print(f"  Cable temp (inlet)    = {cable_temps[0]:.2f} °C")
print(f"Outlet temp, no tracing = {T_no_trace_C[-1]:.3f} °C")
print(f"Outlet temp, tracing    = {T_water_C[-1]:.3f} °C")
print("Oil boiler (mazout):")
print(f"  Water heated          = {T_source_C:.2f} -> {T_in_C:.2f} °C")
print(f"  Boiler heat output    = {Q_boiler/1000:.1f} kW")
print(f"  Fuel consumption      = {fuel_L_per_h:.2f} L/h  (efficiency {eta_boiler:.0%})")
print(f"  T_in needed for T_out >= {T_out_min_C} °C (with tracing) : {T_in_needed_C:.2f} °C"
      f"  ->  {Q_boiler_needed/1000:.1f} kW")
print("Total heating power (boiler + tracing):")
print(f"  Boiler (mazout)       = {Q_boiler/1000:.1f} kW")
print(f"  Heat tracing (elec.)  = {Q_trace_total/1000:.1f} kW")
print(f"  Total                 = {(Q_boiler + Q_trace_total)/1000:.1f} kW")

# ---------------- Graph ----------------

plt.figure()
plt.plot(x / 1000.0, T_water_C, label=f"With heat tracing ({q_trace:.0f} W/m)")
plt.plot(x / 1000.0, T_no_trace_C, "--", label="Without heat tracing")
plt.axhline(0.0, linestyle=":", label="Freezing point")
plt.xlabel("Distance along pipe [km]")
plt.ylabel("Temperature [°C]")
plt.title("Above-ground pipeline with heat tracing")
plt.grid(True)
plt.legend()
plt.tight_layout()
plt.show()
