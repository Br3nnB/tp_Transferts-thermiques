# Mandat 2.2 : fenêtre d'intervention en cas de défaillance

Combien de temps l'équipe d'entretien a-t-elle avant que la conduite gèle si
le chauffage (traçage ou chaudière) tombe en panne ?

Les paramètres sont les mêmes que dans `Mandat 2.1` : 25 mm de PUR,
k = 0,025 W/m.K, 1 m de sol, T_air = -35 °C.

## Fichiers

| Fichier | Ce qu'il fait |
|---|---|
| `commun.py` | **Tous les paramètres** (classe `Parametres`) et les fonctions communes : résistances, capacités, Biot, profil T(x). C'est le seul fichier à modifier pour changer une hypothèse. |
| `analytique.py` | Le calcul « à la main » du rapport (équations 2.1 à 2.9), pour la conduite enfouie et hors sol. |
| `simulation.py` | Simulation de toute la conduite dans le temps (volumes finis + méthode enthalpique). Elle valide le calcul analytique et montre **où** la conduite gèle selon le scénario. |
| `sensibilite.py` | Fait varier un paramètre à la fois : T_air, k_PUR, isolant endommagé, épaisseur, sol, vent, T0. |
| `synthese.py` | Roule tous les scénarios et sort le tableau final pour la section 2.2.3 (CSV, PNG et LaTeX). |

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

## Changer une hypothèse

- **Une valeur** (T_air, isolant, débit, ...) : modifie-la dans `Parametres`, dans `commun.py`.
- **Un choix de modèle** : `INCLUDE_INSIDE_CONVECTION` et `INCLUDE_ICE_RESISTANCE`
  dans `commun.py`. Les deux sont à `False` par défaut, ce qui est conservateur.
- **Un scénario** : ajoute une ligne dans `SCENARIOS`, dans `simulation.py`.
- **Un paramètre à balayer** : ajoute une ligne dans `SWEEPS`, dans `sensibilite.py`.
- **Le facteur de sécurité** de la fenêtre : `SAFETY_FACTOR`, dans `synthese.py`.
- **Pas de fenêtres de graphiques** : `SHOW_PLOTS = False`, dans `commun.py`.

## Résultats (cas de base, T_air = -35 °C)

| Configuration | 50 % gelé | Gel complet |
|---|---|---|
| Enfouie | 43 h | 86 h (3,6 j) |
| Hors sol | 38 h | 76 h (3,2 j) |
| Enfouie, 10 % d'isolant endommagé | 13 h | 27 h |
| Hors sol, 10 % d'isolant endommagé | 8 h | 16 h |

Garder la pompe en marche ne donne presque pas de temps de plus : l'eau
arrive à 0 °C à environ 1,3 km de la station, puis gèle au même rythme que
l'eau immobile.

## Hypothèses et limites

- La panne arrive par grand froid et T_air = -35 °C reste constant pendant toute la panne.
- On suit l'eau la plus froide (T0 = 0,5 °C, à la sortie).
- Le sol est en régime permanent : on néglige son inertie, ce qui est conservateur.
- La convection interne et la résistance de la glace sont négligées (conservateur).
  Avec la résistance de la glace, le gel complet arrive environ 1,5 h plus tard.
- La glace reste collée à la paroi. Le changement de volume eau → glace est négligé.
- Avec de l'isolant endommagé, Bi > 0,1 : la méthode LCM n'est plus valide pour
  la phase 1. Cette phase dure moins d'une heure, donc l'effet sur le résultat est faible.
