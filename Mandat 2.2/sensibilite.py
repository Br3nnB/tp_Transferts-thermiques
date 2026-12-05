"""
Mandat 2.2 - Analyse de sensibilité
===================================

Comment le temps maximal d'intervention (gel complet, eau immobile à 0 °C)
change si une hypothèse change ? On refait le calcul analytique en variant UN
paramètre à la fois, les autres restant à leur valeur de commun.py.
Chaque balayage est fait pour la conduite enfouie et hors sol (les cas du 2.1 :
le mode de chauffage ne change rien une fois le chauffage perdu).

Pour ajouter un paramètre : ajoute une ligne dans SWEEPS.
    (nom du champ, valeurs, titre du panneau, étiquette de l'axe, configs, échelle, dans la figure)
    échelle : multiplie la valeur pour l'axe (ex. 100 pour des %, 1000 pour des mm)
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

import commun as c
from commun import P, replace

c.style_scientifique()
from analytique import freezing_times


# =============================================================================
# Paramètres à faire varier
# =============================================================================

SWEEPS = [
    ("T_air",   np.linspace(-45, -10, 36),     "(a) Température extérieure",    r"$T_\infty$ [°C]",           c.CONFIGS,    1,    True),
    ("k_PUR",   np.linspace(0.018, 0.045, 28), "(b) Conductivité de l'isolant", r"$k_{iso}$ [W/(m K)]",        c.CONFIGS,    1,    True),
    ("damaged", np.linspace(0.0, 0.20, 41),    "(c) Isolant endommagé",         "Fraction endommagée [%]",     c.CONFIGS,    100,  True),
    ("t_ins",   np.linspace(0.010, 0.075, 27), "(d) Épaisseur de l'isolant",    r"$t_{iso}$ [mm]",             c.CONFIGS,    1000, True),
    ("cover",   np.linspace(0.3, 3.0, 28),     "(e) Recouvrement de sol",       "Recouvrement [m]",            ["enfouie"],  1,    True),
    ("wind",    np.linspace(0.5, 15.0, 30),    "(f) Vitesse du vent",           "V [m/s]",                     ["hors sol"], 1,    True),
    # T0 : seulement dans le CSV (discussion du refroidissement préalable, section 2.2.1)
    ("T0",      np.linspace(0.0, 3.0, 7),      "Température initiale de l'eau", r"$T_0$ [°C]",                 c.CONFIGS,    1,    False),
]


COLORS = c.CONFIG_COLORS


def sweep(field, values, config):
    """Calcule t_50 et t_complet [h] pour chaque valeur d'un paramètre."""
    rows = []
    for v in values:
        p = replace(P, **{field: float(v)})
        r = freezing_times(p, config)
        Bi = c.biot(p, config)[2]
        rows.append({"parametre": field, "valeur": float(v), "config": config, "Bi": Bi,
                     "t_premiere_glace_h": r["t_first_ice"] / 3600,
                     "t50_h": r["t50"] / 3600, "t_complet_h": r["t_full"] / 3600})
    return rows


if __name__ == "__main__":
    print("=" * 72)
    print("MANDAT 2.2 - SENSIBILITÉ DU TEMPS MAXIMAL D'INTERVENTION")
    print("=" * 72)

    # --- 1) Cas de base et effet de l'hypothèse conservatrice sur la glace ---
    print("\nCas de base et hypothèses du modèle (gel complet) :")
    print(f"{'':<42}{'enfouie':>14}{'hors sol':>14}")
    cases = [
        ("Cas de base (rapport)",                 dict()),
        ("+ résistance de la couche de glace",    dict(ice_resistance=True)),
    ]
    for label, kw in cases:
        vals = [freezing_times(P, cfg, **kw)["t_full"] / 3600 for cfg in c.CONFIGS]
        print(f"{label:<42}" + "".join(f"{v:>12.1f} h" for v in vals))

    # --- 2) Balayages un paramètre à la fois ---
    all_rows = []
    for field, values, title, label, configs, scale, _ in SWEEPS:
        print(f"\n{title} - {label}")
        print(f"{'valeur':>10} | " + " | ".join(f"{cfg + ' t_max [h]':>20}" for cfg in configs))
        per_cfg = {cfg: sweep(field, values, cfg) for cfg in configs}
        for i, v in enumerate(values):
            print(f"{v*scale:>10.3f} | " + " | ".join(
                f"{per_cfg[cfg][i]['t_complet_h']:>19.1f}" + ("*" if per_cfg[cfg][i]["Bi"] > 0.1 else " ")
                for cfg in configs))
        for cfg in configs:
            all_rows += per_cfg[cfg]

    print("\n* Bi > 0.1 : la méthode LCM n'est plus strictement valide. Le résultat reste un")
    print("  bon ordre de grandeur : c'est la chaleur latente qui domine.")

    df = pd.DataFrame(all_rows)
    out_csv = c.results_folder() / "sensibilite.csv"
    df.to_csv(out_csv, index=False, sep=";", decimal=",")   # s'ouvre bien dans Excel (FR)

    # --- 3) Figure du rapport (fig:sensibilite) ---
    from matplotlib.lines import Line2D

    panels = [sw for sw in SWEEPS if sw[6]]
    fig, axes = plt.subplots(2, 3, figsize=(11, 6.2))
    for ax, (field, values, title, label, configs, scale, _) in zip(axes.flat, panels):
        for cfg in configs:
            d = df[(df.parametre == field) & (df.config == cfg)]
            ax.plot(d.valeur * scale, d.t_complet_h, color=COLORS[cfg])
        ax.axvline(getattr(P, field) * scale, color="0.4", ls=":", lw=1)
        if field == "damaged":
            ax.axvline(10, color="0.4", ls="--", lw=1)     # cas endommagé du 2.1
        ax.set_title(title, loc="left", fontweight="bold")
        ax.set_xlabel(label)
        ax.set_ylim(bottom=0)
        if ax in axes[:, 0]:
            ax.set_ylabel(r"Temps avant le gel complet $t_{\max}$ [h]")

    # Légende commune
    handles = [Line2D([], [], color=COLORS[cfg], lw=2, label=f"Conduite {cfg}") for cfg in c.CONFIGS]
    handles += [Line2D([], [], color="0.4", ls=":", label="Cas de base"),
                Line2D([], [], color="0.4", ls="--", label="10 % endommagé (2.1)")]
    fig.legend(handles=handles, loc="lower center", ncol=len(handles), bbox_to_anchor=(0.5, 0.0))
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    c.save_fig(fig, "m22_sensibilite")

    print(f"\nTableau : {out_csv}")
    print(f"Figure  : {c.results_folder() / 'm22_sensibilite.png'}")
    if c.SHOW_PLOTS:
        plt.show()
