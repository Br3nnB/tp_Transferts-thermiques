# Mandat 2.2 : fenêtre d'intervention en cas de défaillance

Combien de temps l'équipe d'entretien a-t-elle avant que la conduite gèle si
le chauffage (traçage ou chaudière) tombe en panne ?

Les paramètres sont les mêmes que dans `Mandat 2.1` : 25 mm de PUR,
k = 0,025 W/m.K, 1 m de sol, T_air = -35 °C.

**Choix retenus avec le professeur :**
- l'eau est à **T0 = 0 °C** au moment de la panne (pire cas : aucune chaleur
  sensible à retirer) ;
- l'eau qui **entre** dans la conduite est aussi à **T_source = 0 °C** (pire cas) ;
  la valeur réelle de 0,5 °C (`T_source_annexe`) sert seulement à l'annexe ;
- **critère :** t_max = temps pour que toute la section soit gelée, **sans
  facteur de sécurité** ;
- on reprend **les cas du 2.1** (`CAS_21` dans `commun.py`). Une fois le chauffage
  perdu, traçage ou chaudière ne change rien : il reste enfouie, hors sol, cas
  idéal et isolant endommagé (enfoui et hors sol) ;
- le refroidissement réel de 0,5 °C à 0 °C est seulement **discuté** (t1 = 0,7 %
  de t_max) ;
- le cas avec écoulement (eau brute à 0,5 °C, x0) passe **en annexe**.

## Fichiers

| Fichier | Ce qu'il fait |
|---|---|
| `commun.py` | **Tous les paramètres** (classe `Parametres`), les cas du 2.1 (`CAS_21`) et les fonctions communes : résistances, capacités, Biot, profil T(x). C'est le seul fichier à modifier pour changer une hypothèse. |
| `analytique.py` | Le calcul « à la main » du rapport : t_max pour les 5 cas, refroidissement préalable (t1) et x0 de l'annexe. Sort `m22_gel_vs_temps.png`. |
| `simulation.py` | Simulation de toute la conduite dans le temps (volumes finis + méthode enthalpique). Elle valide le calcul analytique et montre **où** la conduite gèle selon le scénario. |
| `sensibilite.py` | Fait varier un paramètre à la fois (T_air, k_PUR, isolant endommagé, épaisseur, sol, vent, T0), enfouie et hors sol. Sort `m22_sensibilite.png`. |
| `synthese.py` | Roule tous les scénarios pour les cas du 2.1 et sort le tableau `tab:m22_tmax` (CSV, PNG et LaTeX). |

Les figures et les tableaux sont écrits dans `Mandat 2.2/resultats/`.

## Pour rouler

Depuis le dossier `Mandat 2.2` :

```
python analytique.py
python simulation.py
python sensibilite.py
python synthese.py
```

Il faut `numpy`, `matplotlib` et `pandas`, comme pour le 2.1.

## Scénarios

| No | Scénario | Dans le code |
|---|---|---|
| 1 | Traçage en panne, pompage maintenu | `SCENARIOS["1"]` |
| 2 | Chaudière en panne, pompage maintenu | `SCENARIOS["2"]` |
| 3 | Chauffage en panne, débit qui diminue jusqu'à 0 (6 h) | `SCENARIOS["3"]` |
| 3b | Chauffage en panne, arrêt brusque de la pompe (eau immobile = calcul analytique) | `SCENARIOS["3b"]` |

Le tableau du rapport utilise le cas analytique (eau immobile) ; la simulation sert à le valider.

## Changer une hypothèse

- **Une valeur** (T_air, T0, isolant, débit, ...) : modifie-la dans `Parametres`, dans `commun.py`.
- **Un cas** : ajoute une ligne dans `CAS_21`, dans `commun.py`.
- **Un choix de modèle** : `INCLUDE_INSIDE_CONVECTION` et `INCLUDE_ICE_RESISTANCE`
  dans `commun.py`. Les deux sont à `False` par défaut, ce qui est conservateur.
- **Un scénario** : ajoute une ligne dans `SCENARIOS`, dans `simulation.py`.
- **Un paramètre à balayer** : ajoute une ligne dans `SWEEPS`, dans `sensibilite.py`.
- **Pas de fenêtres de graphiques** : `SHOW_PLOTS = False`, dans `commun.py`.

## Résultats (eau immobile à 0 °C, T_air = -35 °C)

| Cas | t_max (gel complet) | t1 si T0 = 0,5 °C |
|---|---|---|
| Enfouie, cas idéal | 117 h | 0,9 h |
| Enfouie, isolant intact | 86 h | 0,6 h |
| Hors sol, isolant intact | 75 h | 0,6 h |
| Enfouie, isolant endommagé (10 %) | 26 h | 0,2 h |
| Hors sol, isolant endommagé (10 %) | **16 h (pire cas)** | 0,1 h |

Garder la pompe en marche ne donne pas de temps de plus : avec une eau à 0 °C,
elle n'apporte aucune chaleur sensible, et la perte par mètre est la même qu'en
eau immobile.

## Hypothèses et limites

- La panne arrive par grand froid et T_air = -35 °C reste constant pendant toute la panne.
- L'eau est à 0 °C au moment de la panne (le refroidissement préalable est ignoré : conservateur).
- Le sol est en régime permanent : on néglige son inertie, ce qui est conservateur.
- La convection interne et la résistance de la glace sont négligées (conservateur).
  Avec la résistance de la glace, le gel complet arrive environ 1,5 h plus tard.
- La glace reste collée à la paroi. Le changement de volume eau → glace est négligé.
- Avec de l'isolant endommagé, Bi > 0,1 : la méthode LCM n'est plus strictement valide.
  Le résultat reste un bon ordre de grandeur, puisque la chaleur latente domine.
