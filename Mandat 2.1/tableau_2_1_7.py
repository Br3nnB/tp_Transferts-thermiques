"""
Mandat 2.1 - Tableau 2.1.7 : puissance de conception (T_s = -35 °C)
===================================================================

Refait les 6 lignes du tableau 2.1.7 du rapport avec UN seul script :

    Enfouie, chaudière seule          Enfouie, cas idéal
    Enfouie, traçage seul             Enfouie, 10 % d'isolant endommagé
    Hors sol, chaudière seule
    Hors sol, traçage seul

Pour chaque cas :
  1. résistances thermiques par mètre (circuit en série)
  2. T_in requise (chaudière) ou puissance linéique requise (traçage)
  3. puissance totale, mazout ou électricité
  4. VÉRIFICATION NUMÉRIQUE : on avance le long de la conduite 1 m à la fois
     et on vérifie que l'eau sort bien à T_out_min = 0.5 °C
  5. comparaison avec les valeurs du rapport

Les équations utilisées (Incropera / notes du cours) :
  - Convection interne, Dittus-Boelter :  Nu = 0.023 Re^0.8 Pr^0.3  (eau qui refroidit)
  - Conduction dans un cylindre :         R' = ln(r2/r1) / (2 pi k)
  - Cylindre enfoui (facteur de forme) :  S = 2 pi L / ln(4z/D)      (z > 3D/2)
  - Vent sur un cylindre :                Churchill-Bernstein
  - Température le long de la conduite :  (T(x) - T_s)/(T_in - T_s) = exp(-x / (mdot cp R'_tot))

Mêmes paramètres que buried.py, buried_trace.py, air.py, air_trace.py,
buried_ideal.py et buried_worst.py.

Pour ajouter un cas : ajoute une ligne dans CASES (en bas des paramètres).
"""

from dataclasses import dataclass, replace
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt


# =============================================================================
# 1. PARAMÈTRES DE BASE (modifie ici)
# =============================================================================

@dataclass
class Parametres:
    # ---------- Conduite ----------
    L: float = 5300.0          # longueur [m]
    OD: float = 0.168          # diamètre extérieur HDPE [m]
    ID: float = 0.14173        # diamètre intérieur HDPE (DR 13,5) [m]
    t_ins: float = 0.025       # épaisseur de PUR [m]
    cover: float = 1.0         # sol au-dessus de l'isolant [m]
    flow: float = 950.0        # débit [m3/jour]

    # ---------- Températures ----------
    T_air: float = -35.0       # air / surface du sol [°C]
    T_source: float = 0.5      # eau brute avant le chauffage [°C]
    T_out_min: float = 0.5     # T minimale acceptée à la sortie [°C]

    # ---------- Eau à ~275 K ----------
    rho: float = 1000.0        # [kg/m3]
    mu: float = 0.001652       # [Pa.s]
    cp: float = 4211.0         # [J/kg.K]
    k_water: float = 0.574     # [W/m.K]

    # ---------- Matériaux ----------
    k_HDPE: float = 0.39       # [W/m.K]
    k_PUR: float = 0.025       # mousse installée en 2025 [W/m.K]
    damaged: float = 0.0       # fraction d'isolant endommagé (0.10 = 10 %)
    k_soil: float = 1.50       # [W/m.K]

    # ---------- Air (hors sol) ----------
    wind: float = 5.0          # [m/s]
    rho_air: float = 1.48      # air à ~-35 °C [kg/m3]
    mu_air: float = 1.53e-5    # [Pa.s]
    cp_air: float = 1006.0     # [J/kg.K]
    k_air: float = 0.0213      # [W/m.K]
    emissivity: float = 0.90   # gaine extérieure (seulement pour vérifier le rayonnement)

    # ---------- Chauffage ----------
    eta_boiler: float = 0.80   # rendement de la chaudière
    HHV_oil: float = 39.0e6    # pouvoir calorifique du mazout léger [J/L]


P = Parametres()

# Cas du tableau 2.1.7 : (nom, configuration, chauffage, changements aux paramètres)
#   chauffage = "chaudiere" -> on chauffe l'eau à l'entrée (T_in,req)
#   chauffage = "tracage"   -> câble chauffant sous le PUR, eau qui entre à T_source
CASES = [
    ("Enfouie, chaudière seule",           "enfouie",  "chaudiere", {}),
    ("Enfouie, traçage seul",              "enfouie",  "tracage",   {}),
    ("Hors sol, chaudière seule",          "hors sol", "chaudiere", {}),
    ("Hors sol, traçage seul",             "hors sol", "tracage",   {}),
    ("Enfouie, cas idéal",                 "enfouie",  "chaudiere", {"k_PUR": 0.018, "cover": 3.0}),
    ("Enfouie, 10 % d'isolant endommagé",  "enfouie",  "chaudiere", {"damaged": 0.10}),
]

# Valeurs du rapport (tableau 2.1.7), pour comparer : R'_tot, T_in,req, puissance [kW]
REPORT = {
    "Enfouie, chaudière seule":          (2.049, 2.54, 94.4),
    "Enfouie, traçage seul":             (2.049, 0.50, 95.1),
    "Hors sol, chaudière seule":         (1.796, 2.84, 108.2),
    "Hors sol, traçage seul":            (1.796, 0.50, 109.1),
    "Enfouie, cas idéal":                (2.804, 1.98, 68.5),
    "Enfouie, 10 % d'isolant endommagé": (0.631, 7.56, 326.8),
}

SHOW_PLOTS = True
HERE = Path(__file__).resolve().parent


# =============================================================================
# 2. CONVECTION
# =============================================================================

def inside_convection(p):
    """Dittus-Boelter (n = 0.3, l'eau refroidit). Retourne Re, Pr, Nu, h_i."""
    V = (p.flow / 86400) / (np.pi * p.ID**2 / 4)
    Re = p.rho * V * p.ID / p.mu
    Pr = p.mu * p.cp / p.k_water
    Nu = 0.023 * Re**0.8 * Pr**0.3
    return Re, Pr, Nu, Nu * p.k_water / p.ID


def wind_convection(p):
    """Churchill-Bernstein, cylindre en écoulement transversal. Retourne Re, Pr, Nu, h_o."""
    D = p.OD + 2 * p.t_ins
    Re = p.rho_air * p.wind * D / p.mu_air
    Pr = p.mu_air * p.cp_air / p.k_air
    Nu = 0.3 + (0.62 * Re**0.5 * Pr**(1/3) / (1 + (0.4 / Pr)**(2/3))**0.25) \
        * (1 + (Re / 282000)**(5/8))**(4/5)
    return Re, Pr, Nu, Nu * p.k_air / D


# =============================================================================
# 3. RÉSISTANCES PAR MÈTRE [K.m/W]
# =============================================================================
#
#   eau --R_conv-- --R_HDPE-- [câble] --R_PUR-- --R_ext-- T_air
#   \______ R_in ______/              \______ R_out ______/
#
#   R_ext = R_sol (enfouie) ou R_air (hors sol)

def resistances(p, config):
    D_ins = p.OD + 2 * p.t_ins
    *_, h_i = inside_convection(p)

    R_conv = 1 / (h_i * np.pi * p.ID)
    R_HDPE = np.log(p.OD / p.ID) / (2 * np.pi * p.k_HDPE)

    # isolant : partie intacte en parallèle avec la partie endommagée (buried_worst.py)
    R_good = np.log(D_ins / p.OD) / (2 * np.pi * p.k_PUR)
    if p.damaged > 0:
        R_dmg = np.log(D_ins / p.OD) / (2 * np.pi * p.k_soil)
        R_PUR = 1 / ((1 - p.damaged) / R_good + p.damaged / R_dmg)
    else:
        R_PUR = R_good

    if config == "enfouie":
        z = p.cover + D_ins / 2                      # profondeur du centre [m]
        S = 2 * np.pi * p.L / np.log(4 * z / D_ins)  # facteur de forme [m]
        R_ext = p.L / (S * p.k_soil)                 # par mètre
    elif config == "hors sol":
        *_, h_o = wind_convection(p)
        R_ext = 1 / (h_o * np.pi * D_ins)
    else:
        raise ValueError(config)

    R_in = R_conv + R_HDPE
    R_out = R_PUR + R_ext
    return {"R_conv": R_conv, "R_HDPE": R_HDPE, "R_PUR": R_PUR, "R_ext": R_ext,
            "R_in": R_in, "R_out": R_out, "R_tot": R_in + R_out}


# =============================================================================
# 4. CONCEPTION : chaudière ou traçage
# =============================================================================

def design(p, config, heating):
    """
    Chaudière : on cherche T_in tel que T(L) = T_out_min
        T_in,req = T_s + (T_out,min - T_s) exp(L / (mdot cp R'_tot))
        P = mdot cp (T_in,req - T_source)

    Traçage : l'eau entre à T_source = T_out,min et doit rester à cette T.
        Aucun flux net vers l'eau -> le câble est à la T de l'eau et toute sa
        chaleur passe par R_out (PUR + sol ou air) :
        q'_trace = (T_out,min - T_s) / R'_out
        P = q'_trace L
    """
    R = resistances(p, config)
    mdot = p.rho * p.flow / 86400
    mcp = mdot * p.cp

    if heating == "chaudiere":
        T_in = p.T_air + (p.T_out_min - p.T_air) * np.exp(p.L / (mcp * R["R_tot"]))
        power = max(mcp * (T_in - p.T_source), 0.0)
        q_trace = 0.0
        fuel = power / (p.eta_boiler * p.HHV_oil) * 3600          # [L/h]
    elif heating == "tracage":
        T_in = p.T_source
        q_trace = (p.T_out_min - p.T_air) / R["R_out"]           # [W/m]
        power = q_trace * p.L
        fuel = 0.0
    else:
        raise ValueError(heating)

    return {"R": R, "mcp": mcp, "T_in": T_in, "q_trace": q_trace, "power": power, "fuel": fuel}


def march_along_pipe(p, config, T_in, q_trace, dx=1.0):
    """
    Vérification numérique : on avance de dx à la fois (même méthode que
    buried_trace.py). Bilan sur le câble à chaque pas :
        q_trace = (T_câble - T_eau)/R_in + (T_câble - T_s)/R_out
    puis l'eau gagne (T_câble - T_eau)/R_in * dx.
    Sans traçage, ça redonne l'exponentielle.
    """
    R = resistances(p, config)
    mcp = p.rho * p.flow / 86400 * p.cp
    n = int(round(p.L / dx))
    T = np.empty(n + 1)
    T[0] = T_in
    for i in range(n):
        T_cable = (q_trace + T[i] / R["R_in"] + p.T_air / R["R_out"]) / (1 / R["R_in"] + 1 / R["R_out"])
        T[i + 1] = T[i] + (T_cable - T[i]) / R["R_in"] * dx / mcp
    return np.arange(n + 1) * dx, T


# =============================================================================
# 5. VÉRIFICATION DES DOMAINES DE VALIDITÉ (cours)
# =============================================================================

def check_validity(p):
    """Affiche si chaque corrélation est utilisée dans son domaine."""
    def ok(cond):
        return "OK" if cond else "HORS DOMAINE"

    D_ins = p.OD + 2 * p.t_ins
    Re, Pr, Nu, h_i = inside_convection(p)
    print("\nDomaines de validité des équations du cours")
    print(f"  Dittus-Boelter : Re = {Re:,.0f} (>= 10 000) {ok(Re >= 1e4)},  "
          f"Pr = {Pr:.2f} (0.6 à 160) {ok(0.6 <= Pr <= 160)},  "
          f"L/D = {p.L/p.ID:,.0f} (>= 10) {ok(p.L/p.ID >= 10)}")

    for cover in sorted({P.cover} | {dict(ch).get("cover", P.cover) for *_, ch in CASES}):
        z = cover + D_ins / 2
        exact = np.arccosh(2 * z / D_ins)
        approx = np.log(4 * z / D_ins)
        print(f"  Facteur de forme (sol = {cover} m) : z = {z:.3f} m > 3D/2 = {1.5*D_ins:.3f} m "
              f"{ok(z > 1.5 * D_ins)}  (ln(4z/D) = {approx:.4f} vs arccosh(2z/D) = {exact:.4f})")

    Re_a, Pr_a, Nu_a, h_o = wind_convection(p)
    print(f"  Churchill-Bernstein : Re Pr = {Re_a*Pr_a:,.0f} (>= 0.2) {ok(Re_a*Pr_a >= 0.2)},  "
          f"h_o = {h_o:.1f} W/m2.K")

    # rayonnement négligé hors sol : on estime h_rad avec la surface à ~T_air
    T_K = p.T_air + 273.15
    h_rad = 4 * p.emissivity * 5.67e-8 * T_K**3
    R = resistances(p, "hors sol")
    R_ext_with_rad = 1 / ((h_o + h_rad) * np.pi * D_ins)
    change = (R["R_tot"] - R["R_ext"] + R_ext_with_rad) / R["R_tot"] - 1
    print(f"  Rayonnement hors sol (négligé) : h_rad ~ {h_rad:.1f} W/m2.K vs h_conv = {h_o:.1f} "
          f"-> R'_tot change de {100*change:+.1f} % seulement")


# =============================================================================
# 6. PROGRAMME PRINCIPAL
# =============================================================================

if __name__ == "__main__":
    print("=" * 96)
    print(f"TABLEAU 2.1.7 - PUISSANCE DE CONCEPTION (T_s = {P.T_air:.0f} °C, T_out,min = {P.T_out_min} °C)")
    print("=" * 96)

    Re, Pr, Nu, h_i = inside_convection(P)
    print(f"Eau : Re = {Re:,.0f}  Pr = {Pr:.2f}  Nu = {Nu:.1f}  h_i = {h_i:.0f} W/m2.K   "
          f"mdot cp = {P.rho*P.flow/86400*P.cp:,.0f} W/K")

    results = []
    print(f"\n{'Cas':<36}{'R_conv':>8}{'R_HDPE':>8}{'R_PUR':>8}{'R_ext':>8}{'R_out':>8}{'R_tot':>8}")
    for name, config, heating, changes in CASES:
        p = replace(P, **changes)
        d = design(p, config, heating)
        x, T = march_along_pipe(p, config, d["T_in"], d["q_trace"])
        d.update(name=name, config=config, heating=heating, x=x, T=T)
        results.append(d)
        R = d["R"]
        print(f"{name:<36}{R['R_conv']:>8.4f}{R['R_HDPE']:>8.4f}{R['R_PUR']:>8.4f}"
              f"{R['R_ext']:>8.4f}{R['R_out']:>8.4f}{R['R_tot']:>8.4f}")

    print(f"\n{'Cas':<36}{'R_tot':>7}{'T_in':>7}{'q_trace':>9}{'P [kW]':>8}{'mazout':>9}"
          f"{'T_out num.':>11}   rapport (R, T_in, P)")
    for d in results:
        rep = REPORT.get(d["name"])
        code = (d["R"]["R_tot"], d["T_in"], d["power"] / 1000)
        same = rep is not None and all(abs(a - b) <= tol for a, b, tol in zip(code, rep, (0.0015, 0.015, 0.15)))
        q = f"{d['q_trace']:.1f} W/m" if d["q_trace"] else "-"
        fuel = f"{d['fuel']:.1f} L/h" if d["fuel"] else "-"
        rep_txt = f"{rep[0]:.3f}, {rep[1]:.2f}, {rep[2]:.1f}" if rep else "-"
        print(f"{d['name']:<36}{code[0]:>7.3f}{code[1]:>7.2f}{q:>9}{code[2]:>8.1f}{fuel:>9}"
              f"{d['T'][-1]:>9.2f} °C   {rep_txt}  {'identique' if same else 'DIFFÉRENT'}")

    check_validity(P)

    # ----- tableau LaTeX (même format que le rapport, virgule décimale) -----
    def fr(value, decimals):
        """12.345 -> '12{,}35' pour LaTeX."""
        return f"{value:.{decimals}f}".replace(".", "{,}")

    lines = [r"\begin{tabular}{@{}lccc@{}}", r"\toprule",
             r"Configuration & $R'_{tot}$ [K\,m/W] & $T_{in,req}$ [\si{\celsius}] & Puissance requise [kW] \\",
             r"\midrule"]
    for i, d in enumerate(results):
        name = d["name"].replace("%", r"\%")
        if d["heating"] == "tracage":
            name += f" ({fr(d['q_trace'], 1)}\\,W/m)"
        lines.append(f"{name} & {fr(d['R']['R_tot'], 3)} & {fr(d['T_in'], 2)} & {fr(d['power']/1000, 1)} \\\\")
        if i == 3:                      # ligne entre les cas de base et les cas extrêmes
            lines.append(r"\midrule")
    lines += [r"\bottomrule", r"\end{tabular}"]
    (HERE / "tableau_2_1_7.tex").write_text("\n".join(lines), encoding="utf-8")

    # ----- figure : T(x) pour les 6 cas -----
    fig, ax = plt.subplots(figsize=(9, 5))
    for d in results:
        style = "--" if d["heating"] == "tracage" else "-"
        ax.plot(d["x"] / 1000, d["T"], style, label=f"{d['name']} ({d['power']/1000:.0f} kW)")
    ax.axhline(P.T_out_min, color="k", ls=":", lw=1, label=f"T_out,min = {P.T_out_min} °C")
    ax.set_xlabel("Distance depuis la station [km]")
    ax.set_ylabel("Température de l'eau [°C]")
    ax.set_title(f"Tableau 2.1.7 - profils de conception (T_s = {P.T_air:.0f} °C)")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(HERE / "profils_tableau_2_1_7.png", dpi=200)

    print(f"\nFichiers écrits : tableau_2_1_7.tex, profils_tableau_2_1_7.png (dans {HERE.name})")
    if SHOW_PLOTS:
        plt.show()
