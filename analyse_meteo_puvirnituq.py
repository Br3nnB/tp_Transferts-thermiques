"""
Données météo de Puvirnituq
===========================
Analyse des températures et du vent (mesures horaires) pour les calculs
de chauffage de la conduite (mandat 2.1).
"""

import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

# Dossier du script (le fichier Excel doit être dans le même dossier)
ici = Path(__file__).parent

# =============================================================================
# 1) Ouvrir le fichier météo
# =============================================================================

nom_fichier = ici / "weather_data_52038.xlsx"
meteo = pd.read_excel(nom_fichier)

print("Fichier chargé :", nom_fichier.name)
print("Dimensions :", meteo.shape)

# =============================================================================
# 2) Garder les colonnes nécessaires
# =============================================================================

meteo = meteo[["Date/Time (LST)", "Temp (°C)", "Wind Spd (km/h)"]].copy()

meteo["Date/Time (LST)"] = pd.to_datetime(meteo["Date/Time (LST)"], errors="coerce")
meteo["Temp (°C)"] = pd.to_numeric(meteo["Temp (°C)"], errors="coerce")
meteo["Wind Spd (km/h)"] = pd.to_numeric(meteo["Wind Spd (km/h)"], errors="coerce")

meteo = meteo.dropna(subset=["Date/Time (LST)"])
meteo = meteo.sort_values("Date/Time (LST)")
meteo = meteo.drop_duplicates(subset="Date/Time (LST)")
meteo = meteo.set_index("Date/Time (LST)")

print("\nPÉRIODE ET DONNÉES MANQUANTES")
print("Début :", meteo.index.min())
print("Fin :", meteo.index.max())
print("Nombre de lignes :", len(meteo))
print("Températures manquantes :", meteo["Temp (°C)"].isna().sum())
print("Vents manquants :", meteo["Wind Spd (km/h)"].isna().sum())

# =============================================================================
# 3) Statistiques sur la température et le vent
# =============================================================================

temperature = meteo["Temp (°C)"].dropna()
vent = meteo["Wind Spd (km/h)"].dropna()

print("\nSTATISTIQUES")
print(f"Température moyenne : {temperature.mean():.2f} °C")
print(f"Température minimale : {temperature.min():.2f} °C  ({temperature.idxmin()})")
print(f"Température maximale : {temperature.max():.2f} °C")
print(f"Vitesse moyenne du vent : {vent.mean():.2f} km/h")
print(f"Vitesse maximale du vent : {vent.max():.2f} km/h")

# =============================================================================
# 4) Températures selon le mois
# =============================================================================

par_mois = meteo.groupby(meteo.index.month)["Temp (°C)"].agg(
    ["mean", "min", "max", "count"]
)
par_mois.columns = [
    "Moyenne (°C)",
    "Minimum observé (°C)",
    "Maximum observé (°C)",
    "Nombre de mesures",
]
noms_mois = [
    "Janvier", "Février", "Mars", "Avril", "Mai", "Juin",
    "Juillet", "Août", "Septembre", "Octobre", "Novembre", "Décembre",
]
par_mois.index = [noms_mois[m - 1] for m in par_mois.index]

print("\nTEMPÉRATURES PAR MOIS")
print(par_mois.round(1).to_string())

# Heures sous certains seuils
print("\nHEURES SOUS LES SEUILS")
for seuil in [-10, -20, -25, -30, -35, -40]:
    nb_heures = (temperature < seuil).sum()
    pourcentage = (temperature < seuil).mean() * 100
    print(f"Sous {seuil} °C : {nb_heures} heures ({pourcentage:.1f} % des mesures)")

# Journées les plus froides
par_jour = meteo["Temp (°C)"].resample("D").agg(["mean", "min", "count"])
par_jour.columns = [
    "Moyenne journalière (°C)",
    "Minimum journalier (°C)",
    "Nombre de mesures",
]

print("\n10 JOURNÉES LES PLUS FROIDES")
print(par_jour.nsmallest(10, "Moyenne journalière (°C)").round(1).to_string())

# =============================================================================
# 5) Exporter les résultats
# =============================================================================

dossier = ici / "resultats_puvirnituq"
dossier.mkdir(exist_ok=True)

meteo.to_csv(dossier / "meteo_horaire_nettoyee.csv")
with pd.ExcelWriter(dossier / "resume_meteo.xlsx") as writer:
    par_mois.to_excel(writer, sheet_name="Par mois")
    par_jour.to_excel(writer, sheet_name="Par jour")

print("\nFichiers enregistrés dans :", dossier)

# =============================================================================
# 6) Graphiques
# =============================================================================

plt.figure(figsize=(13, 5))
plt.plot(meteo.index, meteo["Temp (°C)"], linewidth=0.5)
plt.title("Température extérieure à Puvirnituq")
plt.xlabel("Date")
plt.ylabel("Température (°C)")
plt.grid()
plt.tight_layout()

plt.figure(figsize=(10, 5))
plt.bar(par_mois.index, par_mois["Moyenne (°C)"])
plt.title("Température moyenne par mois à Puvirnituq")
plt.xlabel("Mois")
plt.ylabel("Température (°C)")
plt.xticks(rotation=45)
plt.grid(axis="y")
plt.tight_layout()

plt.show()
