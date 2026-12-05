"""
Mandat 2.2 - Paramètres et fonctions communs
============================================

Tous les scripts du dossier "Mandat 2.2" importent ce fichier.
=> Pour changer une valeur (température, isolant, débit, ...), on la change
   ICI, dans la classe Parametres, et tous les scripts suivent.

Les valeurs par défaut sont les mêmes que dans les scripts du mandat 2.1
(buried.py, air.py, buried_worst.py) pour que les deux mandats concordent.

Contenu :
  1. Parametres          : toutes les données d'entrée (une seule place)
  2. Hypothèses          : interrupteurs True/False pour les choix de modèle
  3. Géométrie           : diamètres, aires
  4. Convection          : eau (Dittus-Boelter) et vent (Churchill-Bernstein)
  5. Résistances         : circuit thermique par mètre de conduite
  6. Capacités, latent   : ce qu'il faut retirer pour refroidir et geler
  7. Régime permanent    : profil T(x) quand l'eau coule (mandat 2.1)
  8. Petits outils       : dossier de résultats, format des heures
"""

from dataclasses import dataclass, replace
from pathlib import Path

import numpy as np


# =============================================================================
# 1. PARAMÈTRES  (modifie les valeurs ici)
# =============================================================================

@dataclass
class Parametres:
    # ---------- Conduite ----------
    L: float = 5300.0          # longueur de la conduite [m]
    OD: float = 0.168          # diamètre extérieur du HDPE [m]
    ID: float = 0.14173        # diamètre intérieur du HDPE (DR 13,5) [m]
    t_ins: float = 0.025       # épaisseur de l'isolant PUR [m]
    cover: float = 1.0         # sol au-dessus de l'isolant (enfouie) [m]
    flow: float = 950.0        # débit nominal [m3/jour]

    # ---------- Températures ----------
    T_air: float = -35.0       # air / surface du sol pendant la panne [°C]
    T_source: float = 0.0      # eau qui entre dans la conduite pendant la panne [°C]
                               #   0 °C = pire cas retenu avec le professeur : l'eau qui entre
                               #   n'apporte aucune chaleur, le gel commence dès l'entrée.
    T_source_annexe: float = 0.5  # eau brute réelle (hypothèse du mandat 2.1), utilisée
                                  #   seulement pour la comparaison de l'annexe (x0)
    T_out_min: float = 0.5     # T minimale visée à la sortie (mandat 2.1) [°C]
    T_freeze: float = 0.0      # point de congélation [°C]
    T0: float = 0.0            # T de l'eau au moment de la panne [°C]
                               #   0 °C = pire cas retenu avec le professeur : aucune
                               #   chaleur sensible à retirer, le gel commence tout de suite.
    T0_reel: float = 0.5       # T réelle de l'eau à la sortie (sert seulement à discuter
                               #   du refroidissement préalable jusqu'à 0 °C) [°C]

    # ---------- Eau et glace ----------
    # Propriétés de l'eau à T_m ≈ 0,5-1 °C -> ligne 275 K du tableau B.2 (AM, annexe B)
    rho: float = 1000.0        # masse volumique de l'eau [kg/m3]  (1/v_f, v_f = 1,000e-3)
    cp: float = 4211.0         # chaleur massique de l'eau à 275 K [J/kg.K]
    mu: float = 0.001652       # viscosité de l'eau à 275 K [Pa.s]
    k_water: float = 0.574     # conductivité de l'eau à 275 K [W/m.K]
    h_sf: float = 334000.0     # chaleur latente de fusion [J/kg]
    cp_ice: float = 2100.0     # chaleur massique de la glace [J/kg.K]
    k_ice: float = 2.2         # conductivité de la glace [W/m.K]

    # ---------- Paroi HDPE ----------
    k_HDPE: float = 0.39       # [W/m.K]
    rho_HDPE: float = 950.0    # [kg/m3]
    cp_HDPE: float = 1900.0    # [J/kg.K]

    # ---------- Isolant ----------
    k_PUR: float = 0.025       # mousse installée en 2025 (un peu vieillie) [W/m.K]
    damaged: float = 0.0       # fraction d'isolant endommagé (0.10 = 10 %, comme buried_worst.py)

    # ---------- Sol (conduite enfouie) ----------
    k_soil: float = 1.50       # [W/m.K]

    # ---------- Air (conduite hors sol) ----------
    wind: float = 5.0          # vitesse du vent [m/s]
    rho_air: float = 1.48      # air à ~-35 °C [kg/m3]
    mu_air: float = 1.53e-5    # [Pa.s]
    cp_air: float = 1006.0     # [J/kg.K]
    k_air: float = 0.0213      # [W/m.K]


# Le jeu de paramètres utilisé partout par défaut.
P = Parametres()

# Les deux configurations étudiées.
CONFIGS = ["enfouie", "hors sol"]

# Les cas du mandat 2.1 repris au mandat 2.2.
# Une fois le chauffage perdu, le mode de chauffage (traçage ou chaudière) ne
# change plus rien : les configurations 1-2 du 2.1 donnent le même résultat
# (enfouie), tout comme 3-4 (hors sol). On garde aussi le cas idéal
# (buried_ideal.py) et l'isolant endommagé (buried_worst.py).
#   nom affiché : (paramètres, configuration)
CAS_21 = {
    "Enfouie, cas idéal":          (replace(P, k_PUR=0.018, cover=3.0), "enfouie"),
    "Enfouie, isolant intact":     (P, "enfouie"),
    "Hors sol, isolant intact":    (P, "hors sol"),
    "Enfouie, isolant endommagé":  (replace(P, damaged=0.10), "enfouie"),
    "Hors sol, isolant endommagé": (replace(P, damaged=0.10), "hors sol"),
}


# =============================================================================
# 2. HYPOTHÈSES  (True / False)
# =============================================================================

# Convection interne entre l'eau et la paroi.
#   False = on l'enlève (eau immobile, résistance plus petite -> pertes plus
#           grandes -> gel plus rapide). C'est le choix conservateur du rapport.
INCLUDE_INSIDE_CONVECTION = False

# Résistance de la couche de glace qui grossit sur la paroi.
#   False = on la néglige (la glace isole un peu, donc la négliger fait geler
#           plus vite). C'est le choix conservateur du rapport.
INCLUDE_ICE_RESISTANCE = False

# Afficher les graphiques à l'écran (en plus de les sauvegarder en PNG).
SHOW_PLOTS = True


# =============================================================================
# 3. GÉOMÉTRIE
# =============================================================================

def D_ins(p=P):
    """Diamètre extérieur de l'isolant [m]."""
    return p.OD + 2 * p.t_ins


def A_water(p=P):
    """Section d'eau à l'intérieur du tuyau [m2]."""
    return np.pi * p.ID**2 / 4


def A_HDPE(p=P):
    """Section de la paroi en HDPE [m2]."""
    return np.pi * (p.OD**2 - p.ID**2) / 4


def mdot(p=P, flow_fraction=1.0):
    """Débit massique [kg/s]. flow_fraction = 0.5 -> 50 % du débit nominal."""
    return p.rho * p.flow * flow_fraction / 86400


def depth_center(p=P):
    """Profondeur du centre de la conduite [m] (sol + rayon de l'isolant)."""
    return p.cover + D_ins(p) / 2


# =============================================================================
# 4. CONVECTION
# =============================================================================

def h_inside(p=P, flow_fraction=1.0):
    """
    Coefficient de convection eau -> paroi [W/m2.K].
    Turbulent : Dittus-Boelter avec n = 0.3 (l'eau refroidit), comme au 2.1.
    Laminaire (Re < 2300) : Nu = 3.66 (paroi à T constante).
    Débit nul : retourne 0 (pas de convection forcée).
    """
    if flow_fraction <= 0:
        return 0.0
    V = (p.flow * flow_fraction / 86400) / A_water(p)
    Re = p.rho * V * p.ID / p.mu
    Pr = p.mu * p.cp / p.k_water
    Nu = 0.023 * Re**0.8 * Pr**0.3 if Re > 2300 else 3.66
    return Nu * p.k_water / p.ID


def h_wind(p=P):
    """Convection forcée du vent sur l'isolant, Churchill-Bernstein [W/m2.K]."""
    D = D_ins(p)
    Re = p.rho_air * p.wind * D / p.mu_air
    Pr = p.mu_air * p.cp_air / p.k_air
    Nu = 0.3 + (0.62 * Re**0.5 * Pr**(1/3) / (1 + (0.4 / Pr)**(2/3))**0.25) \
        * (1 + (Re / 282000)**(5/8))**(4/5)
    return Nu * p.k_air / D


# =============================================================================
# 5. RÉSISTANCES THERMIQUES PAR MÈTRE [K.m/W]
# =============================================================================
#
#   eau --R_conv-- paroi --R_HDPE-- --R_PUR-- --R_out-- extérieur (T_air)
#
#   R_out = R_soil (enfouie)  ou  R_air (hors sol)
#   R_ext = R_HDPE + R_PUR + R_out           (sans convection interne)
#   R_tot = R_conv + R_ext                   (avec convection interne, mandat 2.1)

def resistances(p=P, config="enfouie", flow_fraction=1.0):
    """Retourne un dictionnaire avec toutes les résistances par mètre [K.m/W]."""
    D = D_ins(p)

    h_i = h_inside(p, flow_fraction)
    R_conv = 1 / (h_i * np.pi * p.ID) if h_i > 0 else 0.0
    R_HDPE = np.log(p.OD / p.ID) / (2 * np.pi * p.k_HDPE)

    # Isolant. S'il est endommagé, la partie abîmée est remplie de sol et les
    # deux chemins sont en parallèle (même modèle que buried_worst.py).
    R_PUR_ok = np.log(D / p.OD) / (2 * np.pi * p.k_PUR)
    if p.damaged > 0:
        R_dmg = np.log(D / p.OD) / (2 * np.pi * p.k_soil)
        R_PUR = 1 / ((1 - p.damaged) / R_PUR_ok + p.damaged / R_dmg)
    else:
        R_PUR = R_PUR_ok

    if config == "enfouie":
        # facteur de forme d'un cylindre enfoui (z > 3D/2) : S = 2 pi L / ln(4z/D)
        # R' = R * L = ln(4z/D) / (2 pi k_sol)
        R_out = np.log(4 * depth_center(p) / D) / (2 * np.pi * p.k_soil)
    elif config == "hors sol":
        R_out = 1 / (h_wind(p) * np.pi * D)
    else:
        raise ValueError(f"config inconnue : {config!r} (choisir 'enfouie' ou 'hors sol')")

    R_ext = R_HDPE + R_PUR + R_out
    return {
        "R_conv": R_conv,
        "R_HDPE": R_HDPE,
        "R_PUR": R_PUR,
        "R_out": R_out,
        "R_ext": R_ext,               # sans convection interne
        "R_tot": R_conv + R_ext,      # avec convection interne
    }


def R_loss(p=P, config="enfouie", flow_fraction=1.0, inside_convection=None):
    """
    Résistance utilisée pour les pertes pendant la panne.
    inside_convection = None -> on suit l'interrupteur INCLUDE_INSIDE_CONVECTION.
    """
    if inside_convection is None:
        inside_convection = INCLUDE_INSIDE_CONVECTION
    R = resistances(p, config, flow_fraction)
    return R["R_tot"] if inside_convection else R["R_ext"]


def R_ice(p=P, ice_fraction=0.0, include=None):
    """
    Résistance de la couche de glace [K.m/W] quand une fraction de la section
    est gelée. La glace pousse de la paroi vers le centre :
        rayon liquide r_l = r_i * sqrt(1 - f)
        R_glace = ln(r_i / r_l) / (2 pi k_glace)
    include = None -> on suit l'interrupteur INCLUDE_ICE_RESISTANCE.
    Retourne 0 si la résistance de la glace est désactivée.
    """
    if include is None:
        include = INCLUDE_ICE_RESISTANCE
    if not include:
        return 0.0 * np.asarray(ice_fraction)
    f = np.clip(ice_fraction, 0.0, 0.999)   # évite ln(infini) à f = 1
    return np.log(1 / np.sqrt(1 - f)) / (2 * np.pi * p.k_ice)


# =============================================================================
# 6. CAPACITÉ THERMIQUE ET CHALEUR LATENTE PAR MÈTRE
# =============================================================================

def C_liquid(p=P):
    """C' = rho c V par mètre, eau liquide + paroi HDPE [J/m.K]."""
    return p.rho * p.cp * A_water(p) + p.rho_HDPE * p.cp_HDPE * A_HDPE(p)


def C_solid(p=P):
    """C' par mètre une fois toute l'eau gelée, glace + HDPE [J/m.K]."""
    return p.rho * p.cp_ice * A_water(p) + p.rho_HDPE * p.cp_HDPE * A_HDPE(p)


def Q_latent(p=P):
    """Chaleur latente à retirer pour geler 1 m de conduite [J/m]."""
    return p.rho * A_water(p) * p.h_sf


def biot(p=P, config="enfouie"):
    """
    Nombre de Biot pour valider la méthode LCM.
      h_eq = 1 / (R' pi Di)     (résistance ramenée à la surface mouillée)
      Lc   = V / As = Di / 4
      Bi   = h_eq Lc / k_eau    -> LCM valide si Bi <= 0.1
    """
    R = R_loss(p, config, flow_fraction=0.0)
    h_eq = 1 / (R * np.pi * p.ID)
    Lc = p.ID / 4
    return h_eq, Lc, h_eq * Lc / p.k_water


# =============================================================================
# 7. RÉGIME PERMANENT (eau qui coule) - mêmes équations que le mandat 2.1
# =============================================================================

def T_profile(p, config, x, T_in, flow_fraction=1.0):
    """T(x) = T_air + (T_in - T_air) exp(-x / (mdot cp R'_tot))."""
    R = resistances(p, config, flow_fraction)["R_tot"]
    return p.T_air + (T_in - p.T_air) * np.exp(-x / (mdot(p, flow_fraction) * p.cp * R))


def T_in_required(p=P, config="enfouie"):
    """Température d'entrée qui donne T_out_min à la sortie (chaudière du 2.1)."""
    R = resistances(p, config)["R_tot"]
    return p.T_air + (p.T_out_min - p.T_air) * np.exp(p.L / (mdot(p) * p.cp * R))


def x_freeze_start(p=P, config="enfouie", flow_fraction=1.0, T_in=None):
    """
    Position où l'eau qui coule atteint 0 °C [m] :
        x0 = mdot cp R'_tot ln((T_in - T_air) / (T_freeze - T_air))
    Retourne L si l'eau sort au-dessus de 0 °C, 0 si le débit est nul.
    """
    if T_in is None:
        T_in = p.T_source
    if flow_fraction <= 0:
        return 0.0
    if T_in <= p.T_freeze:
        return 0.0
    R = resistances(p, config, flow_fraction)["R_tot"]
    x0 = mdot(p, flow_fraction) * p.cp * R * np.log((T_in - p.T_air) / (p.T_freeze - p.T_air))
    return min(x0, p.L)


# =============================================================================
# 8. PETITS OUTILS
# =============================================================================

HERE = Path(__file__).resolve().parent
RESULTS = HERE / "resultats"


def results_folder():
    """Dossier où les figures et tableaux sont sauvegardés (créé au besoin)."""
    RESULTS.mkdir(exist_ok=True)
    return RESULTS


def fmt_h(t_s):
    """Formate un temps en secondes -> '43.4 h (1.81 j)'."""
    if t_s is None or not np.isfinite(t_s):
        return "pas atteint"
    h = t_s / 3600
    return f"{h:.1f} h ({h/24:.2f} j)"


# =============================================================================
# 9. STYLE DES GRAPHIQUES (scientifique, uniforme pour tous les scripts)
# =============================================================================

# Palette Okabe-Ito : lisible par les daltoniens et à l'impression N&B
PALETTE = ["#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#000000"]
CONFIG_COLORS = {"enfouie": "#0072B2", "hors sol": "#D55E00"}
SAVE_PDF = True        # sauvegarde aussi une version vectorielle (idéal pour LaTeX)


def style_scientifique():
    """Applique un style sobre de type publication à tous les graphiques."""
    import matplotlib as mpl
    from cycler import cycler

    mpl.rcParams.update({
        # Police serif proche de LaTeX, math en STIX
        "font.family": "serif",
        "font.serif": ["STIXGeneral", "Times New Roman", "DejaVu Serif"],
        "mathtext.fontset": "stix",
        "font.size": 10,
        "axes.titlesize": 14,
        "axes.titleweight": "bold",
        "figure.titlesize": 15,
        "figure.titleweight": "bold",
        "axes.labelsize": 10,
        "legend.fontsize": 11,
        "legend.title_fontsize": 11,
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        # Axes
        "axes.linewidth": 0.8,
        "axes.edgecolor": "black",
        "axes.prop_cycle": cycler(color=PALETTE),
        "axes.grid": True,
        "axes.axisbelow": True,
        "axes.titlepad": 8,
        "grid.color": "0.85",
        "grid.linestyle": "-",
        "grid.linewidth": 0.5,
        # Graduations vers l'intérieur sur les 4 côtés, avec mineures
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "xtick.minor.visible": True,
        "ytick.minor.visible": True,
        "xtick.major.size": 4,
        "ytick.major.size": 4,
        "xtick.minor.size": 2,
        "ytick.minor.size": 2,
        "xtick.major.width": 0.8,
        "ytick.major.width": 0.8,
        # Courbes
        "lines.linewidth": 1.5,
        "lines.markersize": 5,
        # Légende
        "legend.frameon": True,
        "legend.framealpha": 1.0,         # fond opaque : la grille ne traverse plus la légende
        "legend.edgecolor": "black",
        "legend.facecolor": "white",
        "legend.borderpad": 0.6,
        "legend.handlelength": 2.5,       # traits plus longs dans la légende
        "legend.labelspacing": 0.5,
        "legend.fancybox": False,
        # Sortie
        "figure.dpi": 110,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.05,
        "pdf.fonttype": 42,
    })


def save_fig(fig, name):
    """Sauvegarde une figure en PNG (300 dpi) et, si SAVE_PDF, en PDF vectoriel."""
    folder = results_folder()
    fig.savefig(folder / f"{name}.png")
    if SAVE_PDF:
        fig.savefig(folder / f"{name}.pdf")


__all__ = [
    "Parametres", "P", "CONFIGS", "CAS_21", "replace",
    "INCLUDE_INSIDE_CONVECTION", "INCLUDE_ICE_RESISTANCE", "SHOW_PLOTS",
    "D_ins", "A_water", "A_HDPE", "mdot", "depth_center",
    "h_inside", "h_wind", "resistances", "R_loss", "R_ice",
    "C_liquid", "C_solid", "Q_latent", "biot",
    "T_profile", "T_in_required", "x_freeze_start",
    "results_folder", "fmt_h",
    "PALETTE", "CONFIG_COLORS", "style_scientifique", "save_fig",
]
