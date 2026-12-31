# Protocole 9 — indexation sur des diffractogrammes mesurés

Écrit le 31 décembre 2026, avant toute exécution de `src/xrdfit.py` sur ces fichiers.
Toute règle modifiée après la lecture des résultats est ajoutée en fin de fichier comme
amendement daté.

## Pourquoi

L'indexation et l'affinement de maille n'ont été validés que sur des motifs synthétiques
(`QC/xrd_fit_validation.txt`). Or un vrai échantillon contient souvent plusieurs phases,
et un vrai appareil décale les pics.

## Données

`data/reference/xrd_real/` : 25 diffractogrammes publiés par des tiers.

- **P, phase cubique connue et majoritaire** (≥ 60 % en masse, ou pure) : NiO 60 % + Bi2O3,
  NiO 70 % + La(OH)3 + ZnO, NiO 60 % + V2O5, chacun en 2 et 8 min ; MnO pur.
- **M, phase cubique connue et minoritaire** (10 à 40 %) : quatre mélanges à NiO, en 2 et
  8 min ; deux mélanges contenant MnO, de proportions non données.
- **N, témoins sans aucune des cinq structures cubiques** : huit mélanges, 8 min. Les
  mélanges à In2O3 sont exclus : la bixbyite est une surstructure de la fluorine.

Références, déjà dans `data/reference/lattice_measured.csv` : NiO 4,178 Å, MnO 4,446 Å.
Composition donnée à l'outil : le cation de la phase cubique (P, M) ; tous les cations du
mélange à parts égales (N). Longueur d'onde Cu, options par défaut.

## Critères

1. **P** : rocksalt classé premier des cinq prototypes, et annoncé (score ≥ 0,5, le seuil
   de la page), dans tous les cas.
2. **P** : maille affinée à moins de 0,10 % de la référence, dans tous les cas.
3. **M** : maille affinée en rocksalt à moins de 0,25 % de la référence, dans tous les cas.
4. **P et M, mélanges** : au moins un pic signalé comme non indexé, dans tous les cas.
5. **N** : aucune structure annoncée (score < 0,5), dans tous les cas.

Un critère manqué est publié tel quel. Si l'algorithme est corrigé ensuite, les fichiers
« 2 min » ne servent pas de jeu vierge : ce sont les mêmes échantillons.
