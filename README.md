# tp_Transferts-thermiques

Heat transfer project on the water pipeline in Puvirnituq (5.3 km, HDPE pipe
with PUR insulation). The goal is to check if the water can freeze in winter
and how much heating we need to keep it above 0 °C.

## Files

```
weather_data_52038.xlsx        hourly weather data for Puvirnituq
analyse_meteo_puvirnituq.py    weather data analysis
resultats_puvirnituq/          results saved by the weather analysis
Mandat 2.1/                    pipeline heat loss and heating calculations
```

## Weather data

`weather_data_52038.xlsx` is the hourly data from the Environment Canada
station PUVIRNITUQ A (Climate ID 7106223), from January 2024 to October 2026.
About 1,360 hours are missing for the temperature.

`analyse_meteo_puvirnituq.py` cleans the data and gives:
- min / max / mean temperature and wind
- mean, min and max temperature for each month
- number of hours below -10, -20, ..., -40 °C
- the 10 coldest days
- 2 graphs (temperature over the whole period, mean per month)

It saves the cleaned hourly data (`meteo_horaire_nettoyee.csv`) and a summary
per month and per day (`resume_meteo.xlsx`) in `resultats_puvirnituq/`.

What came out of it:
- mean temperature: -4.6 °C
- coldest hour: -41 °C (2024-02-23)
- coldest month: February, -25.2 °C on average
- only ~0.5 % of the hours are below -35 °C, so we use -35 °C as the design
  temperature

## Mandat 2.1

All scripts are steady state with the water flowing at 950 m3/day. Raw water
comes in at 0.5 °C and an oil boiler (80 %, mazout) heats it to 3 °C before
the pipe.

| File | What it is |
|---|---|
| `buried_ideal.py` | buried, 50 mm PUR with new foam (k = 0.018), 3 m cover. Best possible case |
| `buried_worst.py` | buried, 25 mm PUR with bad foam (k = 0.04), 1 m cover |
| `buried_trace.py` | same as buried_worst + heat tracing cable (20 W/m) |
| `air.py` | above ground in the wind (5 m/s), 50 mm PUR (k = 0.025) |
| `air_trace.py` | same as air + heat tracing cable (10 W/m) |
| `annual_fuel.py` | mazout and tracing needed over a full year, using the weather data |

Each scenario file prints the Reynolds, Prandtl, Nusselt, h, the resistances,
the outlet temperature, the boiler power and mazout in L/h, and the inlet
temperature we actually need to keep the outlet at 0.5 °C. It also plots the
water temperature along the pipe.

`annual_fuel.py` saves `table_summary.png` and `table_mazout_monthly.png` in
`Mandat 2.1/` (redone every time the script runs).

### Where we're at

Done:
- temperature along the pipe for the 5 configurations
- boiler power at the inlet, and boiler + tracing in the tracing files
- yearly mazout estimate for each configuration

Results at -35 °C (inlet temperature needed for 0.5 °C at the outlet):
- buried_ideal: 1.4 °C, about 41 kW
- buried_worst: 3.5 °C, about 137 kW. Heating to 3 °C is not enough here,
  the water comes out at 0.06 °C
- air: 1.8 °C, about 62 kW
- with tracing, the boiler is almost not needed

Mazout per year:

| Config | Mazout [L/yr] | Tracing [MWh/yr] |
|---|---|---|
| buried_ideal | 6,300 | 0 |
| buried_worst | 27,500 | 0 |
| buried_trace | 0 | 237 |
| air | 15,000 | 0 |
| air_trace | 120 | 128 |

Assumptions to keep in mind:
- the buried pipe sees the ground temperature at its depth (Kusuda formula),
  not the air temperature
- snow on the ground and radiation to the sky are not included
- raw water is 0.5 °C all year
- the tracing electricity comes from diesel generators in Puvirnituq, so it's
  not really "free" compared to the boiler

To do:
- case where the pump stops and the water doesn't move (not modeled, and it's
  probably the real reason to have heat tracing)
- find a source for the aged PUR k values and check the Urecon specs
- choose the boiler temperature and the tracing power for the final design
