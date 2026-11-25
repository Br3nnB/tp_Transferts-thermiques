"""
Annual fuel consumption for all the configurations

Uses the Puvirnituq weather data to estimate how much heating (and mazout)
we need over a full year so the water stays above T_out_min at the end of
the pipe.

How I did it (one calculation per day of weather data):
1. Temperature around the pipe
   - above ground: daily mean air temperature and wind
   - buried: ground temperature at the pipe depth. The soil smooths out and
     delays the air temperature changes (Kusuda formula):
       T_ground = T_mean - A*exp(-z/d)*cos(2*pi*(day - day_coldest)/365 - z/d)
2. Inlet temperature needed so the outlet stays at T_out_min:
       T_in = T_env + (T_out_min - T_env)*exp(NTU),  NTU = L/(mdot*cp*R')
3. Heat needed = mdot*cp*(T_in - T_source). If there is heat tracing, it
   gives what it can (up to its power) and the boiler does the rest.
4. Mazout = boiler heat / (efficiency * heating value)
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

# ---------------- Inputs ----------------

L = 5300.0                 # Pipe length [m]
OD = 0.168                 # HDPE outside diameter [m]
ID = 0.14173               # HDPE inside diameter [m]
flow_m3_day = 950.0        # Volumetric flow [m^3/day]

T_source_C = 0.5           # Raw water before the boiler [°C]
T_out_min_C = 0.5          # Lowest outlet temperature we accept [°C]

eta_boiler = 0.80          # Boiler efficiency [-]
HHV_oil = 38.68e6          # Heating value of mazout [J/L]

# Water
rho_water = 999.9          # [kg/m^3]
mu_water = 0.001422        # [Pa.s]
cp_water = 4200.0          # [J/(kg.K)]
k_water = 0.575            # [W/(m.K)]

# Air (about -35 °C)
rho_air = 1.48             # [kg/m^3]
mu_air = 1.53e-5           # [Pa.s]
cp_air = 1006.0            # [J/(kg.K)]
k_air = 0.0213             # [W/(m.K)]

# Materials
k_HDPE = 0.39              # [W/(m.K)]
k_soil = 1.50              # [W/(m.K)]
alpha_soil = 1.0e-6        # Soil thermal diffusivity [m^2/s]

# Configurations, same values as in the other files
configs = [
    # name,          type,     t_ins,  k_PUR, cover, q_trace [W/m]
    ("buried_ideal", "buried", 0.050, 0.018, 3.0, 0),
    ("buried_worst", "buried", 0.025, 0.040, 1.0, 0),
    ("buried_trace", "buried", 0.025, 0.040, 1.0, 20),
    ("air",          "air",    0.050, 0.025, 0.0, 0),
    ("air_trace",    "air",    0.050, 0.025, 0.0, 10),
]

# ---------------- Weather data (daily means) ----------------

dossier = Path(__file__).parent
meteo = pd.read_excel(dossier.parent / "weather_data_52038.xlsx")
meteo = meteo[["Date/Time (LST)", "Temp (°C)", "Wind Spd (km/h)"]]
meteo = meteo.set_index(pd.to_datetime(meteo["Date/Time (LST)"]))

daily = meteo[["Temp (°C)", "Wind Spd (km/h)"]].resample("D").mean().dropna()
T_air = daily["Temp (°C)"].to_numpy()
wind = np.maximum(daily["Wind Spd (km/h)"].to_numpy() / 3.6, 1.0)   # m/s, at least 1 m/s
day_of_year = daily.index.dayofyear.to_numpy()

# ---------------- Ground temperature at the pipe depth ----------------

monthly_air = daily["Temp (°C)"].groupby(daily.index.month).mean()
T_mean = T_air.mean()                                         # mean over the year [°C]
A = (monthly_air.max() - monthly_air.min()) / 2               # swing over the year [K]
day_coldest = (monthly_air.idxmin() - 0.5) * 30.4             # middle of the coldest month
d = np.sqrt(alpha_soil * 365 * 86400 / np.pi)                 # damping depth [m]


def ground_temperature(z):
    angle = 2 * np.pi * (day_of_year - day_coldest) / 365 - z / d
    return T_mean - A * np.exp(-z / d) * np.cos(angle)

# ---------------- Water side (same for all configs) ----------------

mdot = rho_water * flow_m3_day / 86400
velocity = (flow_m3_day / 86400) / (np.pi * ID**2 / 4)
Re = rho_water * velocity * ID / mu_water
Pr = mu_water * cp_water / k_water
h_i = 0.023 * Re**0.8 * Pr**0.3 * k_water / ID               # Dittus-Boelter

R_conv = 1 / (h_i * np.pi * ID)
R_HDPE = np.log(OD / ID) / (2 * np.pi * k_HDPE)

# ---------------- Heating needed for each config ----------------

summary = {}
monthly_fuel = {}

for name, kind, t_ins, k_PUR, cover, q_trace in configs:
    D_ins = OD + 2 * t_ins
    R_PUR = np.log(D_ins / OD) / (2 * np.pi * k_PUR)

    if kind == "buried":
        z = cover + D_ins / 2
        R_outside = np.log(4 * z / D_ins) / (2 * np.pi * k_soil)          # 1/(S*k) per meter
        T_env = ground_temperature(z)
    else:
        Re_air = rho_air * wind * D_ins / mu_air
        Pr_air = mu_air * cp_air / k_air
        Nu_air = 0.3 + (0.62 * Re_air**0.5 * Pr_air**(1/3)
                        / (1 + (0.4 / Pr_air)**(2/3))**0.25) \
                     * (1 + (Re_air / 282000)**(5/8))**(4/5)           # Churchill-Bernstein
        h_ext = Nu_air * k_air / D_ins
        R_outside = 1 / (h_ext * np.pi * D_ins)
        T_env = T_air

    R_total = R_conv + R_HDPE + R_PUR + R_outside

    # Inlet temperature needed, then the heat needed [W]
    NTU = L / (mdot * cp_water * R_total)
    T_in_needed = T_env + (T_out_min_C - T_env) * np.exp(NTU)
    Q_needed = np.maximum(mdot * cp_water * (T_in_needed - T_source_C), 0)

    # Tracing gives what it can, the boiler does the rest
    Q_trace = np.minimum(Q_needed, q_trace * L)
    Q_boiler = Q_needed - Q_trace

    # Typical year: average power of each month x number of hours in the month
    df = pd.DataFrame({"boiler": Q_boiler, "trace": Q_trace}, index=daily.index)
    monthly_kW = df.groupby(df.index.month).mean() / 1000
    hours = np.array([31, 28.25, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]) * 24
    boiler_kWh = monthly_kW["boiler"] * hours
    trace_kWh = monthly_kW["trace"] * hours
    fuel_L = boiler_kWh * 3.6e6 / (eta_boiler * HHV_oil)

    monthly_fuel[name] = fuel_L.round(0)
    summary[name] = {
        "Mazout [L/yr]": round(fuel_L.sum()),
        "Boiler [MWh/yr]": round(boiler_kWh.sum() / 1000, 1),
        "Tracing [MWh/yr]": round(trace_kWh.sum() / 1000, 1),
        "Peak power [kW]": round(Q_needed.max() / 1000, 1),
        "Coldest T around pipe [°C]": round(T_env.min(), 1),
    }

summary = pd.DataFrame(summary).T
monthly_fuel = pd.DataFrame(monthly_fuel)
monthly_fuel.index = ["Jan", "Feb", "Mar", "Apr", "May", "Jun",
                      "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]
monthly_fuel.loc["Total"] = monthly_fuel.sum()

# ---------------- Results ----------------

print(f"Air: yearly mean {T_mean:.1f} °C, amplitude {A:.1f} K, damping depth {d:.2f} m")
print("\nANNUAL SUMMARY")
print(summary.to_string())
print("\nMAZOUT PER MONTH [L]")
print(monthly_fuel.to_string())


# Draws a table as a figure and saves it as a png for the report
def draw_table(df, title, filename):
    fig, ax = plt.subplots(figsize=(2 + 1.6 * len(df.columns), 1 + 0.4 * len(df)))
    ax.axis("off")
    table = ax.table(cellText=df.to_numpy(), rowLabels=df.index,
                     colLabels=df.columns, cellLoc="center", loc="center")
    table.scale(1, 1.5)
    ax.set_title(title, weight="bold")
    fig.tight_layout()
    fig.savefig(dossier / filename, dpi=200)


draw_table(summary, "Annual summary", "table_summary.png")
draw_table(monthly_fuel, "Mazout per month [L]", "table_mazout_monthly.png")

plt.figure()
plt.bar(summary.index, summary["Mazout [L/yr]"])
plt.ylabel("Mazout [L/year]")
plt.title("Annual mazout consumption")
plt.grid(axis="y")
plt.tight_layout()

plt.show()
