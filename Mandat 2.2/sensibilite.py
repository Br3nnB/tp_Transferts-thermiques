"""
Mandat 2.2 - Analyse de sensibilité
===================================

Comment la fenêtre d'intervention change si une hypothèse change ?
On refait le calcul analytique (scénario 3, pire cas) en variant UN
paramètre à la fois, les autres restant à leur valeur de commun.py.

Pour ajouter un paramètre : ajoute une ligne dans SWEEPS.
    (nom du champ dans Parametres, valeurs à tester, étiquette, configs)
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

import commun as c
from commun import P, replace
from analytique import freezing_times


# =============================================================================
# Paramètres à faire varier
# =============================================================================

SWEEPS = [
    ("T_air",   np.arange(-45, -9, 5.0),           "Température extérieure T_air [°C]",   c.CONFIGS),
    ("k_PUR",   np.linspace(0.018, 0.040, 12),     "Conductivité de l'isolant k_PUR [W/m.K]", c.CONFIGS),
    ("damaged", np.linspace(0.0, 0.20, 11),        "Fraction d'isolant endommagé [-]",    c.CONFIGS),
    ("t_ins",   np.linspace(0.015, 0.075, 13),     "Épaisseur d'isolant [m]",             c.CONFIGS),
    ("cover",   np.linspace(0.5, 3.0, 11),         "Recouvrement de sol [m]",             ["enfouie"]),
    ("wind",    np.linspace(0.5, 15.0, 11),        "Vitesse du vent [m/s]",               ["hors sol"]),
    ("T0",      np.linspace(0.5, 3.0, 6),          "T de l'eau au moment de la panne T0 [°C]", c.CONFIGS),
]


COLORS = {"enfouie": "tab:blue", "hors sol": "tab:orange"}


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
    print("MANDAT 2.2 - SENSIBILITÉ DE LA FENÊTRE D'INTERVENTION (scénario 3)")
    print("=" * 72)

    # --- 1) Cas de base et effet des deux hypothèses conservatrices ---
    print("\nCas de base et hypothèses du modèle :")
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
    for field, values, label, configs in SWEEPS:
        print(f"\n{label}")
        print(f"{'valeur':>10} | " + " | ".join(f"{cfg:^25}" for cfg in configs))
        print(f"{'':>10} | " + " | ".join(f"{'t_50 [h]':>11} {'t_100 [h]':>12}" for _ in configs))
        per_cfg = {cfg: sweep(field, values, cfg) for cfg in configs}
        for i, v in enumerate(values):
            line = f"{v:>10.3f} | " + " | ".join(
                f"{per_cfg[cfg][i]['t50_h']:>11.1f} {per_cfg[cfg][i]['t_complet_h']:>11.1f}"
                + ("*" if per_cfg[cfg][i]["Bi"] > 0.1 else " ") for cfg in configs)
            print(line)
        for cfg in configs:
            all_rows += per_cfg[cfg]

    print("\n* Bi > 0.1 : la méthode LCM n'est plus valide pour la phase 1 (refroidissement")
    print("  jusqu'à 0 °C). Ça change peu le résultat : la phase 1 dure moins d'une heure,")
    print("  c'est la phase 2 (chaleur latente) qui domine.")

    df = pd.DataFrame(all_rows)
    out_csv = c.results_folder() / "sensibilite.csv"
    df.to_csv(out_csv, index=False, sep=";", decimal=",")   # s'ouvre bien dans Excel (FR)

    # --- 3) Graphiques ---
    n = len(SWEEPS)
    ncols = 3
    nrows = int(np.ceil(n / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(14, 4 * nrows))
    for ax, (field, values, label, configs) in zip(axes.flat, SWEEPS):
        for cfg in configs:
            d = df[(df.parametre == field) & (df.config == cfg)]
            color = COLORS[cfg]
            ax.plot(d.valeur, d.t_complet_h, "-o", ms=3, color=color, label=f"{cfg} : 100 % gelé")
            ax.plot(d.valeur, d.t50_h, "--", color=color, label=f"{cfg} : 50 % gelé")
        base = getattr(P, field)
        ax.axvline(base, color="grey", ls=":", lw=1)
        ax.set_xlabel(label)
        ax.set_ylabel("Temps avant le gel [h]")
        ax.grid(alpha=0.3)
        ax.legend(fontsize=7)
    for ax in list(axes.flat)[n:]:
        ax.axis("off")
    fig.suptitle("Sensibilité de la fenêtre d'intervention (pompe arrêtée, chauffage en panne)\n"
                 "ligne pointillée grise = valeur du cas de base")
    fig.tight_layout()
    fig.savefig(c.results_folder() / "sensibilite.png", dpi=200)

    print(f"\nTableau : {out_csv}")
    print(f"Figure  : {c.results_folder() / 'sensibilite.png'}")
    if c.SHOW_PLOTS:
        plt.show()
