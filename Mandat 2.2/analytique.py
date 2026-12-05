"""
Mandat 2.2 - Calcul analytique du temps maximal d'intervention
==============================================================

C'est le calcul « à la main » de la section 2.2 du rapport, mis en code.

Critère : t_max = temps pour que TOUTE la section de la conduite soit gelée
(la conduite est alors bloquée et ne peut plus être remise en service sans
dégel). Aucun facteur de sécurité.

Cas principal : chauffage perdu ET eau immobile, avec l'eau à T0 = 0 °C
    t_max = Q'_lat / q' = rho (pi Di^2/4) h_sf R' / (0 - T_air)
    (plus de phase de refroidissement : l'eau est déjà à 0 °C)

Discussion (section 2.2.1, paragraphe « Refroidissement préalable ») :
    en réalité l'eau est à 0,5 °C (sortie) ou ~2,5 °C (près de la chaudière),
    t1 = R' C' ln((T0 - T_air)/(0 - T_air)) ne vaut que 0,7 à 4 % de t_max.

Annexe : chauffage perdu, pompe en marche (eau brute à 0,5 °C)
    x0 = mdot cp R'_tot ln((T_source - T_air)/(0 - T_air)) = où l'eau atteint 0 °C
    (T_source = 0,5 °C ici ; avec le pire cas T_source = 0 °C, x0 = 0)

Les cas sont ceux du mandat 2.1 (commun.CAS_21).
Les fonctions freezing_times() et freezing_curve() sont réutilisées par
sensibilite.py et synthese.py.
"""

import numpy as np
import matplotlib.pyplot as plt

import commun as c
from commun import P, replace

c.style_scientifique()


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

def print_ecoulement(p=P, config="enfouie"):
    """Annexe : chauffage perdu, pompe en marche, eau brute réelle (T_source_annexe = 0,5 °C)."""
    p = replace(p, T_source=p.T_source_annexe)
    print(f"\n--- Annexe : chauffage perdu, pompage maintenu ({config}) ---")
    R = c.resistances(p, config)
    mcp = c.mdot(p) * p.cp
    x0 = c.x_freeze_start(p, config)
    q0 = (p.T_freeze - p.T_air) / R["R_tot"]
    V = (p.flow / 86400) / c.A_water(p)
    transit = p.L / V

    print(f"mdot cp = {mcp:,.0f} W/K   R'_tot = {R['R_tot']:.4f} K.m/W")
    print(f"      x0 = mdot cp R'_tot ln((T_source - T_air)/(0 - T_air)) = {x0/1000:.2f} km")
    print(f"      perte à 0 °C, q' = (0 - T_air)/R'_tot = {q0:.1f} W/m (forme la glace après x0)")
    print(f"      temps de transit dans la conduite = {transit/3600:.1f} h")
    t2 = c.Q_latent(p) / q0
    print(f"      gel complet à la sortie ~ transit + Q'_lat/q' = {c.fmt_h(transit + t2)}")

    print("\n      Tableau annexe - début du gel selon le débit")
    print("      débit [% nominal] :  " + "  ".join(f"{int(100*fr):>5d}" for fr in FLOW_FRACTIONS))
    print("      x0 [km]           :  " + "  ".join(f"{c.x_freeze_start(p, config, fr)/1000:5.2f}"
                                                for fr in FLOW_FRACTIONS))

    T_in = c.T_in_required(p, config)
    P_boiler = c.mdot(p) * p.cp * (T_in - p.T_source)
    print(f"\n      Avec une chaudière de secours : T_in,req = {T_in:.2f} °C ({P_boiler/1000:.1f} kW)")


def print_eau_immobile(p=P, config="enfouie", nom=None):
    """Section 2.2.1 : eau immobile à T0 = 0 °C, temps avant le gel complet."""
    print(f"\n--- {nom or config} : eau immobile, T0 = {p.T0:.1f} °C ---")
    R = c.resistances(p, config)
    h_eq, Lc, Bi = c.biot(p, config)
    r = freezing_times(p, config)
    out = "R'_sol" if config == "enfouie" else "R'_air"

    print(f"R'_stag = R'_HDPE + R'_PUR + {out} = {R['R_HDPE']:.4f} + {R['R_PUR']:.4f} + "
          f"{R['R_out']:.4f} = {R['R_ext']:.3f} K.m/W")
    print(f"h_eq = 1/(R'_stag pi Di) = {h_eq:.3f} W/m2.K   Lc = Di/4 = {Lc:.4f} m")
    print(f"Bi = h_eq Lc / k_eau = {Bi:.3f}  -> LCM {'valide' if Bi <= 0.1 else 'NON valide'} (Bi <= 0.1)")
    print(f"Q'_lat = rho (pi Di^2/4) h_sf = {r['Q_lat']:.3e} J/m   q' = (0 - T_air)/R' = {r['q0']:.1f} W/m")
    print(f"t_max = Q'_lat / q' = {c.fmt_h(r['t_full'])}   (50 % gelé : {r['t50']/3600:.1f} h)")


def refroidissement_prealable(p=P, config="enfouie"):
    """
    Temps pour refroidir l'eau immobile de T0 réel jusqu'à 0 °C (méthode LCM),
    pour T0 = T0_reel (sortie, 0,5 °C) et T0 = T_in,req (près de la chaudière).
    Retourne {T0: (t1 [s], t1/t_max [-])}.
    """
    t_max = freezing_times(p, config)["t_full"]
    out = {}
    for T0 in (p.T0_reel, c.T_in_required(p, config)):
        r1 = freezing_times(replace(p, T0=T0), config)
        out[T0] = (r1["t1"], r1["t1"] / t_max)
    return out


def print_refroidissement(p=P, config="enfouie", nom=None):
    print(f"\n--- {nom or config} : refroidissement préalable jusqu'à 0 °C ---")
    print(f"C' = eau + HDPE = {p.rho*p.cp*c.A_water(p):,.0f} + "
          f"{p.rho_HDPE*p.cp_HDPE*c.A_HDPE(p):,.0f} = {c.C_liquid(p):,.0f} J/m.K")
    for T0, (t1, ratio) in refroidissement_prealable(p, config).items():
        print(f"T0 = {T0:4.2f} °C : t1 = R' C' ln((T0 - T_air)/(0 - T_air)) = {t1/3600:.2f} h"
              f"  = {100*ratio:.1f} % de t_max")


# =============================================================================
# Graphiques
# =============================================================================

FLOW_FRACTIONS = [1.0, 0.5, 0.25, 0.10, 0.0]


def plot_profiles(p=P, config="enfouie"):
    """Annexe : T(x) sans chauffage pour plusieurs débits (eau brute réelle à 0,5 °C)."""
    p = replace(p, T_source=p.T_source_annexe)
    x = np.linspace(0, p.L, 500)
    fig, ax = plt.subplots(figsize=(6.5, 4.0))
    styles = ["-", "--", "-.", (0, (3, 1, 1, 1))]
    for fr, ls in zip(FLOW_FRACTIONS[:-1], styles):
        T = c.T_profile(p, config, x, p.T_source, fr)
        T = np.maximum(T, p.T_freeze)      # l'eau ne descend pas sous 0 °C : elle gèle
        line, = ax.plot(x / 1000, T, ls=ls, label=f"{int(fr*100)} % du débit nominal")
        x0 = c.x_freeze_start(p, config, fr)
        if x0 < p.L:
            ax.plot(x0 / 1000, p.T_freeze, "o", mfc="white", mew=1.3, color=line.get_color(),
                    zorder=5)
    ax.axhline(p.T_freeze, ls=":", lw=1, color="k")
    ax.plot([], [], "o", mfc="white", mec="k", ls="none", label=r"Début du gel $x_0$")
    ax.set_xlim(0, p.L / 1000)
    ax.set_ylim(p.T_freeze - 0.05, p.T_source + 0.05)
    ax.set_xlabel(r"Distance depuis la station $x$ [km]")
    ax.set_ylabel(r"Température de l'eau $T$ [°C]")
    ax.set_title(f"Annexe : chauffage perdu, pompe en marche (conduite {config})")
    ax.legend(loc="best")
    fig.tight_layout()
    c.save_fig(fig, f"profil_T_debit_{config.replace(' ', '_')}")
    return fig


COULEURS_CAS = [c.PALETTE[2], c.CONFIG_COLORS["enfouie"], c.CONFIG_COLORS["hors sol"],
                c.CONFIG_COLORS["enfouie"], c.CONFIG_COLORS["hors sol"]]
TRAITS_CAS = ["-", "-", "-", "--", "--"]


def plot_gel_vs_temps():
    """Figure de la section 2.2.1 : fraction gelée en fonction du temps, cas du 2.1."""
    fig, ax = plt.subplots(figsize=(6.5, 4.0))
    t_fin = 0
    for (nom, (p, config)), col, ls in zip(c.CAS_21.items(), COULEURS_CAS, TRAITS_CAS):
        r = freezing_times(p, config)
        t_max = r["t_full"] / 3600
        ax.plot(r["t_curve"] / 3600, 100 * r["f_curve"], color=col, ls=ls,
                label=f"{nom} ({t_max:.0f} h)")
        ax.plot([t_max], [100], "o", color=col, mfc="white", mew=1.3, zorder=5)
        t_fin = max(t_fin, t_max)
    ax.set_xlabel(r"Temps depuis la panne $t$ [h]")
    ax.set_ylabel(r"Section gelée $f$ [%]")
    ax.set_xlim(0, 1.07 * t_fin)
    ax.set_ylim(0, 105)
    ax.legend(loc="lower right")
    fig.tight_layout()
    c.save_fig(fig, "m22_gel_vs_temps")
    return fig


# =============================================================================
# Programme principal
# =============================================================================

if __name__ == "__main__":
    print("=" * 72)
    print("MANDAT 2.2 - TEMPS MAXIMAL D'INTERVENTION (calcul analytique)")
    print("=" * 72)
    print(f"T_air = {P.T_air} °C   T0 = {P.T0} °C   critère : section gelée à 100 %")
    print(f"Convection interne : {'oui' if c.INCLUDE_INSIDE_CONVECTION else 'non (conservateur)'}   "
          f"Résistance de la glace : {'oui' if c.INCLUDE_ICE_RESISTANCE else 'non (conservateur)'}")

    for nom, (p, config) in c.CAS_21.items():
        print("\n" + "#" * 72 + f"\n# {nom.upper()}\n" + "#" * 72)
        print_eau_immobile(p, config, nom)
        print_refroidissement(p, config, nom)

    for config in c.CONFIGS:
        print_ecoulement(P, config)

    print("\n" + "=" * 72)
    print("RÉSUMÉ - tableau tab:m22_tmax (eau immobile, T0 = 0 °C)")
    print("=" * 72)
    print(f"{'Cas':<30}{'R_stag':>8}{'Bi':>7}{'q_':>7}{'t_max':>8}{'t1(0,5)':>9}{'t1(T_in)':>10}")
    for nom, (p, config) in c.CAS_21.items():
        r = freezing_times(p, config)
        Bi = c.biot(p, config)[2]
        t1 = [t / 3600 for t, _ in refroidissement_prealable(p, config).values()]
        print(f"{nom:<30}{r['R']:>8.3f}{Bi:>7.3f}{r['q0']:>7.1f}{r['t_full']/3600:>7.1f}h"
              f"{t1[0]:>8.2f}h{t1[1]:>9.2f}h")

    for config in c.CONFIGS:
        plot_profiles(P, config)
    plot_gel_vs_temps()
    print(f"\nFigures sauvegardées dans : {c.results_folder()}")
    if c.SHOW_PLOTS:
        plt.show()
