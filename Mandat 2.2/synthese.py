"""
Mandat 2.2 - Synthèse : fenêtre d'intervention
==============================================

Roule tous les scénarios (simulation) pour les deux configurations, ajoute le
calcul analytique, puis sort le tableau de synthèse pour la section 2.2.3 :
  - resultats/synthese_2_2.csv        (s'ouvre dans Excel)
  - resultats/table_synthese_2_2.png  (image du tableau)
  - resultats/tableau_synthese_2_2.tex (tableau LaTeX prêt à mettre dans le rapport)

La fenêtre d'intervention = le PLUS PETIT temps avant le gel complet parmi
tous les scénarios, divisé par un facteur de sécurité (SAFETY_FACTOR).

Ça prend quelques secondes (16 simulations).
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

import commun as c
from commun import P, replace
from analytique import freezing_times
from simulation import SCENARIOS, simulate


# =============================================================================
# Choix
# =============================================================================

# État de l'isolant à comparer (même idée que buried.py / buried_worst.py du 2.1)
CASES = {
    "isolant normal":          P,
    "10 % isolant endommagé":  replace(P, damaged=0.10),
}

# Facteur de sécurité appliqué à la fenêtre d'intervention.
# 1.0 = aucun. 2.0 = on garde la moitié du temps comme marge (incertitudes
# du modèle, temps de déplacement de l'équipe, météo, etc.).
SAFETY_FACTOR = 2.0


# =============================================================================
# Calculs
# =============================================================================

def run_all():
    rows = []
    for case_name, p in CASES.items():
        for config in c.CONFIGS:
            # calcul analytique (scénario 3, eau immobile)
            r = freezing_times(p, config)
            rows.append({
                "isolant": case_name, "config": config, "scenario": "3 (analytique)",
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
                    "isolant": case_name, "config": config, "scenario": key,
                    "description": s["name"],
                    "t_premiere_glace_h": res["t_first_ice"] / 3600,
                    "t50_h": res["t50"] / 3600, "t_complet_h": res["t_full"] / 3600,
                    "zone_gel_km": f"{a/1000:.2f} à {b/1000:.2f}" if np.isfinite(a) else "-",
                })
                print(f"  [{case_name:<22} | {config:<8} | scénario {key:<3}] "
                      f"100 % gelé après {res['t_full']/3600:6.1f} h")
    return pd.DataFrame(rows)


def window_table(df):
    """Fenêtre d'intervention = plus petit t_complet pour chaque (isolant, config)."""
    g = df.groupby(["isolant", "config"], sort=False)
    out = g.agg(t50_min_h=("t50_h", "min"), t_complet_min_h=("t_complet_h", "min")).reset_index()
    out["fenetre_recommandee_h"] = out["t_complet_min_h"] / SAFETY_FACTOR
    return out


# =============================================================================
# Sorties (PNG + LaTeX)
# =============================================================================

def save_png_table(df, path):
    show = df[["isolant", "config", "scenario", "t_premiere_glace_h", "t50_h", "t_complet_h", "zone_gel_km"]].copy()
    for col in ["t_premiere_glace_h", "t50_h", "t_complet_h"]:
        show[col] = show[col].map(lambda v: f"{v:.1f}")
    show.columns = ["Isolant", "Config.", "Scénario", "1re glace [h]", "50 % gelé [h]",
                    "100 % gelé [h]", "Zone gelée [km]"]
    fig, ax = plt.subplots(figsize=(12, 0.32 * len(show) + 1))
    ax.axis("off")
    tab = ax.table(cellText=show.values, colLabels=show.columns, loc="center", cellLoc="center")
    tab.auto_set_font_size(False)
    tab.set_fontsize(8)
    tab.scale(1, 1.3)
    ax.set_title("Mandat 2.2 - Temps avant le gel après la panne (T_air = "
                 f"{P.T_air:.0f} °C)", fontweight="bold")
    fig.tight_layout()
    fig.savefig(path, dpi=200)


def save_latex_table(win, path):
    lines = [
        r"\begin{table}[H]",
        r"\centering",
        r"\caption{Fenêtre d'intervention après une panne du chauffage ($T_s = "
        + f"{P.T_air:.0f}" + r"~\si{\celsius}$).}",
        r"\label{tab:m22_synthese}",
        r"\begin{tabular}{@{}llccc@{}}",
        r"\toprule",
        r"\textbf{Isolant} & \textbf{Configuration} & \textbf{50~\% gelé [h]} & "
        r"\textbf{Gel complet [h]} & \textbf{Fenêtre (FS = " + f"{SAFETY_FACTOR:g}" + r") [h]} \\",
        r"\midrule",
    ]
    for _, r in win.iterrows():
        lines.append(f"{r.isolant} & {r.config} & {r.t50_min_h:.0f} & {r.t_complet_min_h:.0f} & "
                     f"{r.fenetre_recommandee_h:.0f} \\\\".replace(" %", r"~\%"))
    lines += [r"\bottomrule", r"\end{tabular}", r"\end{table}"]
    path.write_text("\n".join(lines), encoding="utf-8")


# =============================================================================
# Programme principal
# =============================================================================

if __name__ == "__main__":
    print("=" * 72)
    print("MANDAT 2.2 - SYNTHÈSE DE LA FENÊTRE D'INTERVENTION")
    print("=" * 72)
    df = run_all()
    win = window_table(df)

    print("\nDétail par scénario [h] :")
    with pd.option_context("display.width", 200, "display.max_columns", 20):
        print(df.drop(columns="description").round(1).to_string(index=False))

    print(f"\nFenêtre d'intervention (pire scénario, facteur de sécurité = {SAFETY_FACTOR:g}) :")
    print(f"{'Isolant':<24}{'Config':<10}{'50 % gelé':>12}{'gel complet':>14}{'fenêtre':>12}")
    for _, r in win.iterrows():
        print(f"{r.isolant:<24}{r.config:<10}{r.t50_min_h:>10.1f} h{r.t_complet_min_h:>12.1f} h"
              f"{r.fenetre_recommandee_h:>10.1f} h")

    folder = c.results_folder()
    df.to_csv(folder / "synthese_2_2.csv", index=False, sep=";", decimal=",")
    save_png_table(df, folder / "table_synthese_2_2.png")
    save_latex_table(win, folder / "tableau_synthese_2_2.tex")
    print(f"\nFichiers écrits dans : {folder}")
    print("  synthese_2_2.csv, table_synthese_2_2.png, tableau_synthese_2_2.tex")
    if c.SHOW_PLOTS:
        plt.show()
