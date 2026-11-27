"""
Annual fuel consumption for all the configurations

Uses the Puvirnituq weather data to estimate how much heating (and mazout)
we need over a full year so the water stays above T_out_min at the end of
the pipe. One calculation per day of weather data.

1. Temperature around the pipe
   - above ground: daily mean air temperature and wind
   - buried: ground temperature at the pipe depth. The soil smooths out and
     delays the air temperature changes (Kusuda formula):
       T_ground = T_mean - A*exp(-z/d)*cos(2*pi*(day - day_coldest)/365 - z/d)
2. Heat needed each day, two ways to heat (same as in the other files):
   - boiler only: T_in needed so the outlet stays at T_out_min,
       Q = mdot*cp*(T_in_needed - T_source)
   - tracing only (no boiler): the cable is on a thermostat and keeps the
     water at T_out_min the whole way, q' = (T_out_min - T_env) / R'_out
3. Mazout = boiler heat / (boiler efficiency * heating value)
   Diesel at the plant = tracing heat / (plant efficiency * heating value)
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

# ---------------- Inputs ----------------

L = 5300.0          # pipe length [m]
OD = 0.168          # HDPE outside diameter [m]
ID = 0.14173        # HDPE inside diameter [m]
flow = 950.0        # [m3/day]

T_source = 0.5      # raw water before the boiler [°C]
T_out_min = 0.5     # lowest outlet temperature we accept [°C]

eta_boiler = 0.80   # boiler efficiency
eta_plant = 0.40    # diesel power plant efficiency (electricity for the tracing)
HHV_oil = 38.68e6   # heating value of mazout / diesel [J/L]

# water
rho = 1000.0        # [kg/m3]
mu = 0.001422       # [Pa.s]
cp = 4200.0         # [J/kg.K]
k_water = 0.575     # [W/m.K]

# air (about -35 °C)
rho_air = 1.48      # [kg/m3]
mu_air = 1.53e-5    # [Pa.s]
cp_air = 1006.0     # [J/kg.K]
k_air = 0.0213      # [W/m.K]

k_HDPE = 0.39       # [W/m.K]
k_soil = 1.50       # [W/m.K]
alpha_soil = 1e-6   # soil thermal diffusivity [m2/s]

# same values as in the other files
configs = [
    # name,          type,     t_ins, k_PUR, cover, heating,  damaged
    ("buried_ideal", "buried", 0.025, 0.018, 3.0, "boiler", 0.0),
    ("buried",       "buried", 0.025, 0.025, 1.0, "boiler", 0.0),
    ("buried_worst", "buried", 0.025, 0.025, 1.0, "boiler", 0.1),
    ("buried_trace", "buried", 0.025, 0.025, 1.0, "trace",  0.0),
    ("air",          "air",    0.025, 0.025, 0.0, "boiler", 0.0),
    ("air_trace",    "air",    0.025, 0.025, 0.0, "trace",  0.0),
]

# ---------------- Weather data (daily means) ----------------

folder = Path(__file__).parent
meteo = pd.read_excel(folder.parent / "weather_data_52038.xlsx")
meteo = meteo.set_index(pd.to_datetime(meteo["Date/Time (LST)"]))

daily = meteo[["Temp (°C)", "Wind Spd (km/h)"]].resample("D").mean().dropna()
T_air = daily["Temp (°C)"].to_numpy()
wind = np.maximum(daily["Wind Spd (km/h)"].to_numpy() / 3.6, 1.0)   # m/s, at least 1 m/s
day = daily.index.dayofyear.to_numpy()

# ---------------- Ground temperature at the pipe depth ----------------

monthly_air = daily["Temp (°C)"].groupby(daily.index.month).mean()
T_mean = T_air.mean()                                   # mean over the year [°C]
A = (monthly_air.max() - monthly_air.min()) / 2         # swing over the year [K]
day_coldest = (monthly_air.idxmin() - 0.5) * 30.4       # middle of the coldest month
d = np.sqrt(alpha_soil * 365 * 86400 / np.pi)           # damping depth [m]


def T_ground(z):
    return T_mean - A * np.exp(-z / d) * np.cos(2 * np.pi * (day - day_coldest) / 365 - z / d)

# ---------------- Water side (same for all configs) ----------------

mdot = rho * flow / 86400
V = (flow / 86400) / (np.pi * ID**2 / 4)
Re = rho * V * ID / mu
Pr = mu * cp / k_water
h_i = 0.023 * Re**0.8 * Pr**0.3 * k_water / ID

R_conv = 1 / (h_i * np.pi * ID)
R_HDPE = np.log(OD / ID) / (2 * np.pi * k_HDPE)

# ---------------- Heating needed for each config ----------------

hours = np.array([31, 28.25, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]) * 24
summary = {}
monthly_fuel = {}

for name, kind, t_ins, k_PUR, cover, heating, damaged in configs:
    D_ins = OD + 2 * t_ins

    # insulation (good foam in parallel with the damaged part, if any)
    R_good = np.log(D_ins / OD) / (2 * np.pi * k_PUR)
    R_damaged = np.log(D_ins / OD) / (2 * np.pi * k_soil)
    R_PUR = 1 / ((1 - damaged) / R_good + damaged / R_damaged)

    if kind == "buried":
        z = cover + D_ins / 2
        R_ext = np.log(4 * z / D_ins) / (2 * np.pi * k_soil)     # 1/(S*k) per meter
        T_env = T_ground(z)
    else:
        Re_air = rho_air * wind * D_ins / mu_air
        Pr_air = mu_air * cp_air / k_air
        Nu_air = 0.3 + (0.62 * Re_air**0.5 * Pr_air**(1/3) / (1 + (0.4 / Pr_air)**(2/3))**0.25) \
            * (1 + (Re_air / 282000)**(5/8))**(4/5)
        R_ext = 1 / (Nu_air * k_air / D_ins * np.pi * D_ins)
        T_env = T_air

    R_out = R_PUR + R_ext                   # cable to outside
    R_total = R_conv + R_HDPE + R_out

    # heat needed each day [W]
    if heating == "boiler":
        T_in_needed = T_env + (T_out_min - T_env) * np.exp(L / (mdot * cp * R_total))
        Q_boiler = np.maximum(mdot * cp * (T_in_needed - T_source), 0)
        Q_trace = np.zeros_like(Q_boiler)
    else:
        Q_trace = np.maximum((T_out_min - T_env) / R_out, 0) * L
        Q_boiler = np.zeros_like(Q_trace)
    Q_needed = Q_boiler + Q_trace

    # typical year: average power of each month x hours in the month
    df = pd.DataFrame({"boiler": Q_boiler, "trace": Q_trace}, index=daily.index)
    monthly_kW = df.groupby(df.index.month).mean() / 1000
    boiler_kWh = monthly_kW["boiler"] * hours
    trace_kWh = monthly_kW["trace"] * hours
    fuel_L = boiler_kWh * 3.6e6 / (eta_boiler * HHV_oil)
    diesel_L = trace_kWh * 3.6e6 / (eta_plant * HHV_oil)    # burned at the plant for the tracing

    monthly_fuel[name] = fuel_L.round(0)
    summary[name] = {
        "Mazout [L/yr]": round(fuel_L.sum()),
        "Diesel plant [L/yr]": round(diesel_L.sum()),
        "Total fuel [L/yr]": round(fuel_L.sum() + diesel_L.sum()),
        "Boiler [MWh/yr]": round(boiler_kWh.sum() / 1000, 1),
        "Tracing [MWh/yr]": round(trace_kWh.sum() / 1000, 1),
        "Peak power [kW]": round(Q_needed.max() / 1000, 1),
        "Peak cable [W/m]": round(Q_trace.max() / L, 1),
        "Coldest T around pipe [°C]": round(T_env.min(), 1),
    }

summary = pd.DataFrame(summary).T
monthly_fuel = pd.DataFrame(monthly_fuel)
monthly_fuel.index = ["Jan", "Feb", "Mar", "Apr", "May", "Jun",
                      "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]
monthly_fuel.loc["Total"] = monthly_fuel.sum()

# ---------------- Results ----------------

print(f"Air: yearly mean {T_mean:.1f} °C, swing {A:.1f} K, damping depth {d:.2f} m\n")
print(summary.to_string())
print("\nMazout per month [L]")
print(monthly_fuel.to_string())


# draws a table as a figure and saves it as a png for the report
def draw_table(df, title, filename):
    fig, ax = plt.subplots(figsize=(2 + 1.6 * len(df.columns), 1 + 0.4 * len(df)))
    ax.axis("off")
    table = ax.table(cellText=df.to_numpy(), rowLabels=df.index,
                     colLabels=df.columns, cellLoc="center", loc="center")
    table.scale(1, 1.5)
    ax.set_title(title, weight="bold")
    fig.tight_layout()
    fig.savefig(folder / filename, dpi=200)


draw_table(summary, "Annual summary", "table_summary.png")
draw_table(monthly_fuel, "Mazout per month [L]", "table_mazout_monthly.png")

plt.figure()
plt.bar(summary.index, summary["Mazout [L/yr]"])
plt.ylabel("Mazout [L/year]")
plt.title("Annual mazout consumption")
plt.grid(axis="y")
plt.tight_layout()
plt.show()
