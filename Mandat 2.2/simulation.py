r"""
Mandat 2.2 - Simulation numérique du gel le long de la conduite
===============================================================

Le calcul analytique (analytique.py) suit UN mètre de conduite à la fois.
Ici on simule toute la conduite (5,3 km) dans le temps, avec un débit qui
peut rester constant, diminuer ou s'arrêter. Ça permet de :
  - valider le calcul analytique (même résultat pour l'eau immobile),
  - voir OÙ la conduite gèle en premier selon le scénario,
  - vérifier que garder la pompe en marche ne donne pas plus de temps.

Méthode (volumes finis + méthode enthalpique)
---------------------------------------------
La conduite est coupée en N tronçons de longueur dx. Pour chaque tronçon on
suit H' [J/m], l'énergie par mètre mesurée à partir de « glace à 0 °C » :

    dH'/dt = mdot cp (T_amont - T) / dx   -   (T - T_air) / (R' + R'_glace)
             \_ eau chaude qui arrive _/      \_ pertes vers l'extérieur _/

On retrouve T et la fraction gelée f à partir de H' :
    H' > Q'_lat        -> eau liquide    T = T_f + (H' - Q'_lat) / C'_liq   f = 0
    0 <= H' <= Q'_lat  -> eau + glace    T = T_f                            f = 1 - H'/Q'_lat
    H' < 0             -> glace          T = T_f + H' / C'_sol              f = 1

Hypothèses :
  - la glace reste collée à la paroi, seule l'eau liquide coule
  - dès qu'un tronçon est gelé à 100 %, la conduite est bloquée (débit = 0)
  - pas de conduction le long de la conduite (négligeable sur 25 m)
  - le reste est comme analytique.py (voir commun.py)

Pour changer de scénario : modifie CHOICE et CONFIG plus bas.
"""

import numpy as np
import matplotlib.pyplot as plt

import commun as c
from commun import P

c.style_scientifique()


# =============================================================================
# Scénarios (ajoute les tiens ici)
# =============================================================================
#   initial : "uniform" -> toute l'eau à T0 (0 °C par défaut, voir commun.py) au moment de la panne
#             "boiler"  -> profil réel avec la chaudière du 2.1 (T_in,req -> 0.5 °C)
#   ramp_h  : None -> le débit reste nominal
#             0    -> la pompe s'arrête d'un coup
#             6.0  -> le débit diminue linéairement jusqu'à 0 en 6 h

SCENARIOS = {
    "1":  dict(name="Traçage en panne, pompage maintenu",            initial="uniform", ramp_h=None),
    "2":  dict(name="Chaudière en panne, pompage maintenu",          initial="boiler",  ramp_h=None),
    "3":  dict(name="Chauffage en panne, débit -> 0 en 6 h",         initial="boiler",  ramp_h=6.0),
    "3b": dict(name="Chauffage en panne, arrêt brusque de la pompe", initial="uniform", ramp_h=0.0),
}

CHOICE = "3"          # scénario à simuler quand on roule ce fichier
CONFIG = "enfouie"    # "enfouie" ou "hors sol"

# Paramètres numériques
N_CELLS = 4000         # nombre de tronçons (212 -> dx = 25 m)
T_MAX_H = 150.0       # durée simulée [h] (le cas idéal gèle à ~117 h)
SAVE_EVERY_MIN = 15.0 # sauvegarde de l'état pour les graphiques [min]


# =============================================================================
# Outils
# =============================================================================

def flow_fraction(t_s, ramp_h):
    """Fraction du débit nominal au temps t (en secondes)."""
    if ramp_h is None:
        return 1.0
    if ramp_h <= 0:
        return 0.0
    return max(0.0, 1.0 - t_s / (ramp_h * 3600))


def state_from_H(H, p, C_l, C_s, Q_lat):
    """Convertit l'enthalpie H' [J/m] en température T [°C] et fraction gelée f [-]."""
    T = np.where(H > Q_lat, p.T_freeze + (H - Q_lat) / C_l,
        np.where(H < 0, p.T_freeze + H / C_s, p.T_freeze))
    f = np.clip(1 - H / Q_lat, 0.0, 1.0)
    return T, f


# =============================================================================
# Simulation
# =============================================================================

def simulate(p=P, config="enfouie", initial="uniform", ramp_h=None,
             n_cells=N_CELLS, t_max_h=T_MAX_H, save_every_min=SAVE_EVERY_MIN):
    """
    Simule le refroidissement et le gel de toute la conduite après la panne.
    Retourne un dictionnaire avec l'historique et les temps clés (en secondes).
    """
    dx = p.L / n_cells
    x = (np.arange(n_cells) + 0.5) * dx           # centre des tronçons [m]

    C_l, C_s, Q_lat = c.C_liquid(p), c.C_solid(p), c.Q_latent(p)

    # --- état initial (juste avant la panne) ---
    if initial == "uniform":
        T = np.full(n_cells, p.T0)
    elif initial == "boiler":
        T = c.T_profile(p, config, x, c.T_in_required(p, config))
    else:
        raise ValueError(f"initial inconnu : {initial!r}")
    H = Q_lat + C_l * (T - p.T_freeze)

    # --- pas de temps : stabilité de l'advection (CFL) ---
    V_nom = (p.flow / 86400) / c.A_water(p)
    dt = min(60.0, 0.5 * dx / V_nom) if ramp_h != 0 else 60.0
    n_steps = int(t_max_h * 3600 / dt)
    save_every = max(1, int(save_every_min * 60 / dt))

    R_no_flow = c.R_loss(p, config, flow_fraction=0.0)
    blocked = False

    # temps clés et zone de la conduite touchée (x_debut, x_fin) à ce moment
    times = {"t_first_ice": np.nan, "t50": np.nan, "t_full": np.nan,
             "x_first_ice": (np.nan, np.nan), "x50": (np.nan, np.nan), "x_full": (np.nan, np.nan)}
    hist_t, hist_T, hist_f, hist_flow = [], [], [], []

    for n in range(n_steps + 1):
        t = n * dt
        frac = 0.0 if blocked else flow_fraction(t, ramp_h)
        T, f = state_from_H(H, p, C_l, C_s, Q_lat)

        # --- temps clés : première glace, 50 %, 100 % (au pire endroit) ---
        # Souvent toute une zone gèle en même temps : on garde la zone de la
        # conduite qui a atteint le niveau (à 1 % près).
        f_max = f.max()
        for key, xkey, level in (("t_first_ice", "x_first_ice", 1e-3),
                                 ("t50", "x50", 0.5), ("t_full", "x_full", 1.0)):
            if np.isnan(times[key]) and f_max >= level:
                zone = x[f >= 0.99 * level]
                times[key], times[xkey] = t, (zone.min() - dx / 2, zone.max() + dx / 2)
        if f_max >= 1.0:
            blocked = True          # un tronçon plein de glace bloque l'écoulement
            frac = 0.0

        if n % save_every == 0:
            hist_t.append(t)
            hist_T.append(T.copy())
            hist_f.append(f.copy())
            hist_flow.append(frac)

        # --- pertes vers l'extérieur ---
        R = c.R_loss(p, config, frac) if (c.INCLUDE_INSIDE_CONVECTION and frac > 0) else R_no_flow
        loss = (T - p.T_air) / (R + c.R_ice(p, f))          # [W/m]

        # --- eau qui arrive de l'amont (schéma amont / upwind) ---
        if frac > 0:
            T_up = np.concatenate([[p.T_source], T[:-1]])     # la station envoie T_source
            gain = c.mdot(p, frac) * p.cp * (T_up - T) / dx    # [W/m]
        else:
            gain = 0.0

        H = H + dt * (gain - loss)

    return {
        "x": x, "dt": dt,
        "t": np.array(hist_t), "T": np.array(hist_T),
        "f": np.array(hist_f), "flow": np.array(hist_flow),
        **times,
        "config": config, "initial": initial, "ramp_h": ramp_h,
    }


def print_results(res, title=""):
    print(f"\n--- {title} ({res['config']}) ---")
    print(f"pas de temps dt = {res['dt']:.1f} s, dx = {res['x'][1]-res['x'][0]:.0f} m")
    for key, xkey, label in (("t_first_ice", "x_first_ice", "Première glace"),
                             ("t50", "x50", "50 % de la section gelée"),
                             ("t_full", "x_full", "Section gelée à 100 %")):
        a, b = res[xkey]
        where = f"zone x = {a/1000:.2f} à {b/1000:.2f} km" if np.isfinite(a) else ""
        print(f"  {label:<26}: {c.fmt_h(res[key]):<18} {where}")


# =============================================================================
# Graphiques
# =============================================================================

def plot_simulation(res, title):
    x_km = res["x"] / 1000
    t_h = res["t"] / 3600
    tag = (f"{res['config']}_{title}".replace("Scénario ", "scenario")
           .replace(" ", "_").replace(":", ""))
    cfg = res["config"]

    # 1) profils à quelques instants (dégradé de couleur = temps qui passe)
    instants = [th for th in [0, 1, 3, 12, 24, 48, 72] if th <= t_h[-1] + 1e-9]
    cmap = plt.get_cmap("viridis")
    fig1, (a1, a2) = plt.subplots(2, 1, figsize=(6.5, 5.8), sharex=True)
    for k, th in enumerate(instants):
        i = np.argmin(abs(t_h - th))
        col = cmap(k / max(len(instants) - 1, 1) * 0.9)
        a1.plot(x_km, res["T"][i], color=col, label=f"$t$ = {th} h")
        a2.plot(x_km, 100 * res["f"][i], color=col)
    a1.axhline(P.T_freeze, ls=":", lw=1, color="k")
    a1.set_ylabel(r"Température de l'eau $T$ [°C]")
    a1.set_title(f"{title} : profils le long de la conduite {cfg}")
    a1.legend(ncol=2, loc="upper right")
    a2.set_ylabel(r"Section gelée $f$ [%]")
    a2.set_xlabel(r"Distance depuis la station $x$ [km]")
    a2.set_xlim(x_km[0], x_km[-1])
    a2.set_ylim(-3, 103)
    fig1.tight_layout()
    c.save_fig(fig1, f"sim_profils_{tag}")

    # 2) carte de la glace (position x temps)
    fig2, ax = plt.subplots(figsize=(6.5, 4.0))
    m = ax.pcolormesh(t_h, x_km, 100 * res["f"].T, shading="auto", cmap="Blues",
                      vmin=0, vmax=100, rasterized=True)
    cb = fig2.colorbar(m, ax=ax, pad=0.02)
    cb.set_label(r"Section gelée $f$ [%]")
    cb.ax.tick_params(direction="in", which="both")
    for key, style in (("t50", "--"), ("t_full", "-")):
        if np.isfinite(res[key]):
            ax.axvline(res[key] / 3600, color="#D55E00", ls=style, lw=1.3,
                       label=f"{'50 %' if key == 't50' else '100 %'} gelé : {res[key]/3600:.0f} h")
    ax.grid(False)
    ax.tick_params(which="both", direction="out", top=False, right=False)
    ax.set_xlabel(r"Temps depuis la panne $t$ [h]")
    ax.set_ylabel(r"Distance depuis la station $x$ [km]")
    ax.set_title(f"{title} : formation de la glace (conduite {cfg})")
    ax.legend(loc="upper left")
    fig2.tight_layout()
    c.save_fig(fig2, f"sim_carte_glace_{tag}")

    # 3) pire endroit et débit dans le temps
    fig3, ax = plt.subplots(figsize=(6.5, 3.6))
    ax.plot(t_h, 100 * res["f"].max(axis=1), color=c.PALETTE[0],
            label="Section gelée au pire endroit")
    ax.plot(t_h, 100 * res["flow"], color=c.PALETTE[1], ls="--", label="Débit (% du nominal)")
    ax.set_xlim(t_h[0], t_h[-1])
    ax.set_ylim(-3, 105)
    ax.set_xlabel(r"Temps depuis la panne $t$ [h]")
    ax.set_ylabel("Pourcentage [%]")
    ax.set_title(f"{title} : pire endroit et débit (conduite {cfg})")
    ax.legend(loc="center right")
    fig3.tight_layout()
    c.save_fig(fig3, f"sim_pire_endroit_{tag}")


# =============================================================================
# Programme principal
# =============================================================================

if __name__ == "__main__":
    from analytique import freezing_times

    s = SCENARIOS[CHOICE]
    print("=" * 72)
    print(f"MANDAT 2.2 - SIMULATION : scénario {CHOICE} - {s['name']}")
    print("=" * 72)
    res = simulate(P, CONFIG, s["initial"], s["ramp_h"])
    print_results(res, f"Scénario {CHOICE} : {s['name']}")

    # Validation : arrêt brusque + eau uniforme doit redonner le calcul analytique
    print("\n--- Validation contre le calcul analytique (scénario 3b, eau immobile) ---")
    val = simulate(P, CONFIG, "uniform", 0.0)
    ana = freezing_times(P, CONFIG)
    for key, label in (("t50", "50 % gelé"), ("t_full", "100 % gelé")):
        err = 100 * (val[key] - ana[key]) / ana[key]
        print(f"  {label:<11}: simulation {val[key]/3600:6.1f} h   analytique {ana[key]/3600:6.1f} h"
              f"   écart {err:+.2f} %")

    plot_simulation(res, f"Scénario {CHOICE}")
    print(f"\nFigures sauvegardées dans : {c.results_folder()}")
    if c.SHOW_PLOTS:
        plt.show()
