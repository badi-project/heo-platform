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

## Amendement A1 — 31 décembre 2026, après lecture du premier résultat

Premier passage : critère 1 atteint 6 fois sur 7, critère 2 5 fois sur 7, critères 3, 4 et 5
atteints ; incertitude affichée supérieure à l'écart réel dans 14 cas sur 17.

**Causes.** Dans le mélange NiO + Bi2O3, les pics sont décalés de 0,34° à 37° et de 0,26° à
79° : c'est la loi en cos θ d'un échantillon hors de l'axe, alors que l'affinement ne
connaissait qu'un décalage constant. Et la page n'annonce une structure que si elle
explique la moitié du signal : une phase lourde ou plusieurs phases la cachent.

**Corrections.**

- Les deux formes de décalage sont essayées. On garde celle qui indexe le plus de pics,
  puis celle qui laisse le plus petit résidu.
- L'incertitude affichée couvre l'écart de maille entre les deux formes. Sans décalage
  ajusté (moins de quatre raies), elle est d'au moins 0,25 %.
- Nouveau verdict « présente dans un mélange » : toutes les raies fortes retrouvées (au
  moins quatre), décalage ajusté d'au plus 0,5°, résidu d'au plus 0,02°.

Les critères 1 à 5 et leurs seuils ne changent pas. Les 25 fichiers ont servi aux
corrections : ils ne sont plus un jeu vierge.

**Jeu vierge** (`data/reference/xrd_real/vierge/`, produits de réactions entre deux poudres,
même source), choisi sur les noms de fichiers, écrit avant toute lecture :

- deux spinelles attendus en présence d'un excès de ZnO : ZnFe2O4 (8,4465 Å) et
  ZnCr2O4 (8,3291 Å) ;
- huit témoins dont aucun produit ni réactif attendu n'a l'une des cinq structures.

6. **Spinelles** : spinelle premier, annoncé (principal ou présent dans un mélange), maille
   à moins de 0,25 % de la référence.
7. **Témoins** : rien d'annoncé, ni principal ni présent dans un mélange, pour aucun des
   cinq prototypes.

## Résultat du jeu vierge, 31 décembre 2026

Critères 6 et 7 atteints au premier passage. Le critère 1 reste **non atteint** (6 / 7) : la
mesure de 2 min de NiO + Bi2O3 a un score de 0,47 ; elle est annoncée « présente dans un
mélange ».

Une retouche a suivi cette lecture : sur ZnFe2O4, le rocksalt était aussi annoncé « présent
dans un mélange », car ses raies sont un sous-ensemble de celles d'un spinelle de maille
double. Il ne l'est plus. Aucun chiffre de maille n'a changé. Ce jeu n'est donc plus vierge :
la prochaine vérification demande de nouvelles mesures, de préférence d'oxydes à haute
entropie.
