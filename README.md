# tp_Transferts-thermiques

Heat transfer project on the Puvirnituq water pipeline (5.3 km, insulated HDPE pipe).

## Weather data

- `weather_data_52038.xlsx`: hourly weather data for Puvirnituq (2024 to 2026)
- `analyse_meteo_puvirnituq.py`: temperature and wind stats, results in `resultats_puvirnituq/`

## Mandat 2.1

Water temperature along the pipe and heating needed (oil boiler + heat tracing).

All files use 25 mm of PUR. `buried`, `buried_trace`, `air` and `air_trace` use the same k so they can be compared.

- `buried_ideal.py`: buried pipe, best case (brand new foam)
- `buried.py`: buried pipe, normal case
- `buried_worst.py`: buried pipe with 10 % of the insulation damaged
- `buried_trace.py`: buried pipe heated by tracing only (no boiler), cable sized to keep 0.5 °C
- `air.py`: pipe above ground
- `air_trace.py`: pipe above ground heated by tracing only (no boiler)
- `annual_fuel.py`: mazout needed over a full year

## Mandat 2.2

Intervention window if the heating fails (time before the pipe freezes).
See `Mandat 2.2/README.md` (in French) for details.

- `commun.py`: all inputs and shared functions (change parameters here)
- `analytique.py`: hand calculation from the report (eq. 2.1 to 2.9)
- `simulation.py`: whole pipe simulated over time (validates the hand calculation)
- `sensibilite.py`: one parameter at a time (T_air, k_PUR, damaged insulation, ...)
- `synthese.py`: final table for section 2.2.3 (CSV, PNG, LaTeX)
