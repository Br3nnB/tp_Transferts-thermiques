"""
Mandat 2.2 - Calcul analytique de la fenêtre d'intervention
===========================================================

C'est le calcul « à la main » de la section 2.2 du rapport, mis en code.
Roule ce fichier et il affiche les mêmes chiffres que le rapport, dans le
même ordre (équations 2.1 à 2.9), pour la conduite enfouie ET hors sol.

Scénarios 1 et 2 : chauffage perdu (traçage ou chaudière), la pompe tourne
    -> l'eau refroidit le long de la conduite, x0 = où elle atteint 0 °C
    -> au-delà de x0 toute la chaleur perdue sert à former de la glace

Scénario 3 : chauffage perdu ET pompe arrêtée (pire cas)
    Phase 1 : l'eau immobile refroidit de T0 à 0 °C        (méthode LCM)
    Phase 2 : l'eau reste à 0 °C pendant qu'elle gèle       (chaleur latente)

Hypothèses (voir commun.py pour les changer) :
  - panne par grand froid, T_air = -35 °C, maintenue pendant toute la panne
  - on suit l'eau à la sortie, la plus froide (T0 = 0.5 °C)
  - sol en régime permanent (on néglige son inertie -> conservateur)
  - convection interne et résistance de la glace négligées (conservateur)

Les fonctions freezing_times() et freezing_curve() sont réutilisées par
sensibilite.py et synthese.py.
"""

import numpy as np
import matplotlib.pyplot as plt

import commun as c
from commun import P


# =============================================================================
# Fonctions de calcul (scénario 3 : eau immobile)
# =============================================================================

def freezing_times(p=P, config="enfouie", ice_resistance=None, inside_convection=None):
    """
    Temps de gel de l'eau immobile dans 1 m de conduite.

    Phase 1 (LCM) :   t1 = R' C' ln((T0 - T_air) / (T_f - T_air))
    Phase 2 :         t2 = Q'_lat / q'      avec  q' = (T_f - T_air) / R'

    Si la résistance de la glace est activée, q' diminue à mesure que la
    glace grossit et on intègre  dt = Q'_lat df / q'(f)  de f = 0 à 1.

    Retourne un dictionnaire (temps en secondes).
    """
    R = c.R_loss(p, config, flow_fraction=0.0, inside_convection=inside_convection)
    C = c.C_liquid(p)
    tau = R * C                                    # constante de temps [s]

    theta_i = p.T0 - p.T_air                       # écart initial [K]
    theta_f = p.T_freeze - p.T_air                 # écart au point de congélation [K]
    t1 = tau * np.log(theta_i / theta_f) if p.T0 > p.T_freeze else 0.0

    Q_lat = c.Q_latent(p)                          # [J/m]
    q0 = theta_f / R                               # perte au début du gel [W/m]

    # Phase 2 : on intègre sur la fraction gelée f (marche aussi sans glace)
    f = np.linspace(0, 1, 2001)
    q = theta_f / (R + c.R_ice(p, f, include=ice_resistance))   # [W/m]
    dt = Q_lat * np.diff(f) / (0.5 * (q[1:] + q[:-1]))          # trapèzes
    t_of_f = np.concatenate([[0.0], np.cumsum(dt)])             # temps depuis 0 °C

    t2 = t_of_f[-1]
    t_half = np.interp(0.5, f, t_of_f)

    return {
        "R": R, "C": C, "tau": tau, "Q_lat": Q_lat, "q0": q0,
        "t1": t1, "t2": t2,
        "t_first_ice": t1,              # la glace commence à se former
        "t50": t1 + t_half,             # 50 % de la section gelée
        "t_full": t1 + t2,              # section complètement gelée
        "f_curve": f, "t_curve": t1 + t_of_f,
    }


def freezing_curve(p=P, config="enfouie", t=None, ice_resistance=None):
    """
    Température de l'eau et fraction gelée en fonction du temps (scénario 3).
    Retourne (t [s], T [°C], f [-]).
    """
    r = freezing_times(p, config, ice_resistance)
    if t is None:
        t = np.linspace(0, 1.15 * r["t_full"], 1000)

    # Phase 1 : décroissance exponentielle vers T_air (LCM)
    T = p.T_air + (p.T0 - p.T_air) * np.exp(-t / r["tau"])
    T = np.maximum(T, p.T_freeze)                  # bloque à 0 °C pendant le gel

    # Phase 2 : fraction gelée (interpolée sur la courbe intégrée)
    f = np.interp(t, r["t_curve"], r["f_curve"], left=0.0, right=1.0)

    # Après le gel complet, la glace refroidit à son tour (LCM avec C' glace)
    after = t > r["t_full"]
    tau_s = r["R"] * c.C_solid(p)
    T[after] = p.T_air + (p.T_freeze - p.T_air) * np.exp(-(t[after] - r["t_full"]) / tau_s)
    return t, T, f


# =============================================================================
# Affichage dans l'ordre du rapport
# =============================================================================

def print_scenarios_1_2(p=P, config="enfouie"):
    print(f"\n--- Scénarios 1 et 2 : chauffage perdu, pompage maintenu ({config}) ---")
    R = c.resistances(p, config)
    mcp = c.mdot(p) * p.cp
    x0 = c.x_freeze_start(p, config)
    q0 = (p.T_freeze - p.T_air) / R["R_tot"]
    V = (p.flow / 86400) / c.A_water(p)
    transit = p.L / V

    print(f"mdot cp = {mcp:,.0f} W/K   R'_tot = {R['R_tot']:.4f} K.m/W")
    print(f"(2.1) x0 = mdot cp R'_tot ln((T_source - T_air)/(0 - T_air)) = {x0/1000:.2f} km")
    print(f"      perte à 0 °C, q' = (0 - T_air)/R'_tot = {q0:.1f} W/m (forme la glace après x0)")
    print(f"      temps de transit dans la conduite = {transit/3600:.1f} h")
    t2 = c.Q_latent(p) / q0
    print(f"      gel complet à la sortie ~ transit + Q'_lat/q' = {c.fmt_h(transit + t2)}")

    print("\n      Tableau 2.4 - début du gel selon le débit")
    print("      débit [% nominal] :  " + "  ".join(f"{int(100*fr):>5d}" for fr in FLOW_FRACTIONS))
    print("      x0 [km]           :  " + "  ".join(f"{c.x_freeze_start(p, config, fr)/1000:5.2f}"
                                                for fr in FLOW_FRACTIONS))

    T_in = c.T_in_required(p, config)
    P_boiler = c.mdot(p) * p.cp * (T_in - p.T_source)
    print(f"\n      Avec une chaudière de secours : T_in,req = {T_in:.2f} °C ({P_boiler/1000:.1f} kW)")


def print_scenario_3(p=P, config="enfouie"):
    print(f"\n--- Scénario 3 : chauffage en panne et pompage arrêté ({config}) ---")
    R = c.resistances(p, config)
    h_eq, Lc, Bi = c.biot(p, config)
    r = freezing_times(p, config)
    out = "R'_sol" if config == "enfouie" else "R'_air"

    print(f"(2.2) R'_ext = R'_HDPE + R'_PUR + {out} = {R['R_HDPE']:.4f} + {R['R_PUR']:.4f} + "
          f"{R['R_out']:.4f} = {R['R_ext']:.3f} K.m/W")
    print(f"(2.3) h_eq = 1/(R'_ext pi Di) = {h_eq:.3f} W/m2.K")
    print(f"(2.4) Lc = Di/4 = {Lc:.4f} m   Bi = h_eq Lc / k_eau = {Bi:.3f}  "
          f"-> LCM {'valide' if Bi <= 0.1 else 'NON valide'} (Bi <= 0.1)")
    print(f"(2.6) C' = eau + HDPE = {p.rho*p.cp*c.A_water(p):,.0f} + "
          f"{p.rho_HDPE*p.cp_HDPE*c.A_HDPE(p):,.0f} = {r['C']:,.0f} J/m.K")
    print(f"(2.7) R'_ext C' = {r['tau']/3600:.1f} h   t1 = {r['t1']/3600:.2f} h (refroidissement à 0 °C)")
    print(f"      Q'_lat = rho (pi Di^2/4) h_sf = {r['Q_lat']:.3e} J/m   q' = {r['q0']:.1f} W/m")
    print(f"(2.8) t2 = Q'_lat / q' = {r['t2']/3600:.1f} h (solidification)")
    print(f"(2.9) t_50% = {c.fmt_h(r['t50'])}   t_complet = {c.fmt_h(r['t_full'])}")


# =============================================================================
# Graphiques
# =============================================================================

FLOW_FRACTIONS = [1.0, 0.5, 0.25, 0.10, 0.0]


def plot_profiles(p=P, config="enfouie"):
    """Scénarios 1-2 : T(x) sans chauffage pour plusieurs débits."""
    x = np.linspace(0, p.L, 500)
    fig, ax = plt.subplots(figsize=(8, 4.5))
    for fr in FLOW_FRACTIONS[:-1]:
        T = c.T_profile(p, config, x, p.T_source, fr)
        T = np.maximum(T, p.T_freeze)      # l'eau ne descend pas sous 0 °C : elle gèle
        line, = ax.plot(x / 1000, T, label=f"{int(fr*100)} % du débit")
        x0 = c.x_freeze_start(p, config, fr)
        if x0 < p.L:
            ax.plot(x0 / 1000, p.T_freeze, "o", color=line.get_color())
    ax.axhline(p.T_freeze, ls=":", color="k", label="Point de congélation")
    ax.set_ylim(p.T_freeze - 0.05, p.T_source + 0.05)
    ax.set_xlabel("Distance depuis la station [km]")
    ax.set_ylabel("Température de l'eau [°C]")
    ax.set_title(f"Scénarios 1-2 : chauffage perdu, pompe en marche ({config})\n"
                 "(point = début du gel x0 ; au-delà l'eau reste à 0 °C et gèle sur la paroi)")
    ax.grid(alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(c.results_folder() / f"profil_T_debit_{config.replace(' ', '_')}.png", dpi=200)
    return fig


def plot_scenario_3(p=P):
    """Scénario 3 : T(t) et fraction gelée pour les deux configurations."""
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8, 7), sharex=True)
    for k, config in enumerate(c.CONFIGS):
        r = freezing_times(p, config)
        t, T, f = freezing_curve(p, config, np.linspace(0, 110 * 3600, 2000))
        offset = (8, -14) if k == 0 else (-38, 6)      # pour ne pas superposer les étiquettes
        line, = ax1.plot(t / 3600, T, label=config)
        ax2.plot(t / 3600, 100 * f, color=line.get_color(), label=config)
        for key, mk in (("t50", "o"), ("t_full", "s")):
            ax2.plot(r[key] / 3600, 50 if key == "t50" else 100, mk, color=line.get_color())
            ax2.annotate(f"{r[key]/3600:.0f} h", (r[key] / 3600, 50 if key == "t50" else 100),
                         textcoords="offset points", xytext=offset, color=line.get_color())
    ax1.axhline(p.T_freeze, ls=":", color="k")
    ax1.set_ylabel("Température de l'eau [°C]")
    ax1.set_ylim(-1, p.T0 + 0.2)
    ax1.set_title("Scénario 3 : chauffage en panne et pompe arrêtée")
    ax1.grid(alpha=0.3)
    ax1.legend()
    ax2.set_xlabel("Temps depuis la panne [h]")
    ax2.set_ylabel("Section gelée [%]")
    ax2.grid(alpha=0.3)
    ax2.legend()
    fig.tight_layout()
    fig.savefig(c.results_folder() / "scenario3_gel_vs_temps.png", dpi=200)
    return fig


# =============================================================================
# Programme principal
# =============================================================================

if __name__ == "__main__":
    print("=" * 72)
    print("MANDAT 2.2 - FENÊTRE D'INTERVENTION (calcul analytique)")
    print("=" * 72)
    print(f"T_air = {P.T_air} °C   T0 = {P.T0} °C   k_PUR = {P.k_PUR} W/m.K   "
          f"isolant endommagé = {P.damaged*100:.0f} %")
    print(f"Convection interne : {'oui' if c.INCLUDE_INSIDE_CONVECTION else 'non (conservateur)'}   "
          f"Résistance de la glace : {'oui' if c.INCLUDE_ICE_RESISTANCE else 'non (conservateur)'}")

    for config in c.CONFIGS:
        print("\n" + "#" * 72 + f"\n# CONDUITE {config.upper()}\n" + "#" * 72)
        print_scenarios_1_2(P, config)
        print_scenario_3(P, config)

    print("\n" + "=" * 72)
    print("RÉSUMÉ - temps disponible après la panne (pire cas, scénario 3)")
    print("=" * 72)
    print(f"{'Configuration':<12} {'1re glace':>12} {'50 % gelé':>20} {'100 % gelé':>20}")
    for config in c.CONFIGS:
        r = freezing_times(P, config)
        print(f"{config:<12} {r['t_first_ice']/3600:>10.1f} h {c.fmt_h(r['t50']):>20} {c.fmt_h(r['t_full']):>20}")

    for config in c.CONFIGS:
        plot_profiles(P, config)
    plot_scenario_3(P)
    print(f"\nFigures sauvegardées dans : {c.results_folder()}")
    if c.SHOW_PLOTS:
        plt.show()
