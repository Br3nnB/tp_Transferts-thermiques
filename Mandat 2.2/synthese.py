"""
Mandat 2.2 - Synthèse : temps maximal d'intervention
====================================================

Roule tous les scénarios (simulation) pour les cas du mandat 2.1, ajoute le
calcul analytique, puis sort le tableau de la section 2.2.1 :
  - resultats/synthese_2_2.csv          (détail de tous les scénarios, Excel)
  - resultats/table_synthese_2_2.png    (image du détail)
  - resultats/tableau_synthese_2_2.tex  (tableau tab:m22_tmax prêt pour le rapport)

Critère : t_max = le PLUS PETIT temps avant le gel complet de la section
parmi tous les scénarios. Aucun facteur de sécurité (choix fait avec le professeur).

Ça prend quelques minutes (20 simulations).
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

import commun as c
from commun import P, replace
from analytique import freezing_times
from simulation import SCENARIOS, simulate

c.style_scientifique()


# =============================================================================
# Choix
# =============================================================================

# Les cas comparés sont ceux du mandat 2.1 (voir commun.CAS_21).
CASES = c.CAS_21


# =============================================================================
# Calculs
# =============================================================================

def run_all():
    rows = []
    for case_name, (p, config) in CASES.items():
        if True:
            # calcul analytique (eau immobile, T0 = 0 °C)
            r = freezing_times(p, config)
            rows.append({
                "cas": case_name, "config": config, "scenario": "analytique",
                "description": "Pompe arrêtée, eau immobile (calcul du rapport)",
                "t_premiere_glace_h": r["t_first_ice"] / 3600,
                "t50_h": r["t50"] / 3600, "t_complet_h": r["t_full"] / 3600,
                "zone_gel_km": "toute la conduite",
            })
            # simulations
            for key, s in SCENARIOS.items():
                res = simulate(p, config, s["initial"], s["ramp_h"])
                a, b = res["x_full"]
                rows.append({
                    "cas": case_name, "config": config, "scenario": key,
                    "description": s["name"],
                    "t_premiere_glace_h": res["t_first_ice"] / 3600,
                    "t50_h": res["t50"] / 3600, "t_complet_h": res["t_full"] / 3600,
                    "zone_gel_km": f"{a/1000:.2f} à {b/1000:.2f}" if np.isfinite(a) else "-",
                })
                print(f"  [{case_name:<28} | scénario {key:<3}] "
                      f"100 % gelé après {res['t_full']/3600:6.1f} h")
    return pd.DataFrame(rows)


def tmax_table(df):
    """t_max = plus petit t_complet parmi les scénarios, pour chaque cas du 2.1."""
    rows = []
    for case_name, (p, config) in CASES.items():
        d = df[df.cas == case_name]
        r = freezing_times(p, config)
        rows.append({"cas": case_name, "config": config, "R_stag": r["R"],
                     "Bi": c.biot(p, config)[2], "q_W_m": r["q0"],
                     "t_max_analytique_h": r["t_full"] / 3600,
                     "t_max_h": d.t_complet_h.min()})
    return pd.DataFrame(rows)


# =============================================================================
# Sorties (PNG + LaTeX)
# =============================================================================

def save_png_table(df, path):
    show = df[["cas", "scenario", "t_premiere_glace_h", "t50_h", "t_complet_h", "zone_gel_km"]].copy()
    for col in ["t_premiere_glace_h", "t50_h", "t_complet_h"]:
        show[col] = show[col].map(lambda v: f"{v:.1f}")
    show.columns = ["Cas", "Scénario", "1re glace [h]", "50 % gelé [h]",
                    "100 % gelé [h]", "Zone gelée [km]"]
    fig, ax = plt.subplots(figsize=(11, 0.3 * len(show) + 1))
    ax.axis("off")
    tab = ax.table(cellText=show.values, colLabels=show.columns, loc="center", cellLoc="center")
    tab.auto_set_font_size(False)
    tab.set_fontsize(9)
    tab.scale(1, 1.35)
    # Style « booktabs » : pas de quadrillage, filets horizontaux seulement
    n_rows = len(show)
    for (row, col), cell in tab.get_celld().items():
        cell.set_edgecolor("black")
        cell.set_linewidth(0)
        if row == 0:
            cell.set_text_props(fontweight="bold")
            cell.visible_edges = "TB"
            cell.set_linewidth(1.0)
        elif row == n_rows:
            cell.visible_edges = "B"
            cell.set_linewidth(1.0)
        if row > 0 and row % 2 == 0:
            cell.set_facecolor("0.95")
    ax.set_title(f"Temps avant le gel après la panne ($T_{{air}}$ = {P.T_air:.0f} °C)",
                 fontweight="bold")
    fig.tight_layout()
    fig.savefig(path)


def save_latex_table(tab, path):
    def num(v, d):
        return f"{v:.{d}f}".replace(".", "{,}")
    lines = [
        r"\begin{table}[H]",
        r"\centering",
        r"\small",
        r"\caption{Temps maximal d'intervention, pompage arrêté",
        r"($T_0 = \SI{" + f"{P.T0:g}" + r"}{\celsius}$, $T_\infty = \SI{" + f"{P.T_air:g}"
        + r"}{\celsius}$).}",
        r"\label{tab:m22_tmax}",
        r"\begin{tabular}{@{}lcccc@{}}",
        r"\toprule",
        r"Cas & $R'_{stag}$ & $Bi$ & $q'$ & $t_{\max}$ \\",
        r" & [\si{K.m/W}] & [--] & [\si{W/m}] & [\si{h}] \\",
        r"\midrule",
    ]
    for _, r in tab.iterrows():
        lines.append(f"{r.cas} & {num(r.R_stag, 3)} & {num(r.Bi, 3)} & {num(r.q_W_m, 1)} & "
                     f"{r.t_max_h:.0f} \\\\")
    lines += [r"\bottomrule", r"\end{tabular}", r"\end{table}"]
    path.write_text("\n".join(lines), encoding="utf-8")


# =============================================================================
# Programme principal
# =============================================================================

if __name__ == "__main__":
    print("=" * 72)
    print("MANDAT 2.2 - SYNTHÈSE DU TEMPS MAXIMAL D'INTERVENTION")
    print("=" * 72)
    df = run_all()
    tab = tmax_table(df)

    print("\nDétail par scénario [h] :")
    with pd.option_context("display.width", 200, "display.max_columns", 20):
        print(df.drop(columns="description").round(1).to_string(index=False))

    print("\nTemps maximal d'intervention (gel complet, pire scénario) :")
    print(f"{'Cas':<30}{'analytique':>12}{'t_max':>10}")
    for _, r in tab.iterrows():
        print(f"{r.cas:<30}{r.t_max_analytique_h:>10.1f} h{r.t_max_h:>8.1f} h")

    folder = c.results_folder()
    df.to_csv(folder / "synthese_2_2.csv", index=False, sep=";", decimal=",")
    save_png_table(df, folder / "table_synthese_2_2.png")
    save_latex_table(tab, folder / "tableau_synthese_2_2.tex")
    print(f"\nFichiers écrits dans : {folder}")
    print("  synthese_2_2.csv, table_synthese_2_2.png, tableau_synthese_2_2.tex")
    if c.SHOW_PLOTS:
        plt.show()
