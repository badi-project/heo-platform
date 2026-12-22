# Comparer les mesures optiques d’une série de fluorites

Ouvrir [la page autonome](../app/kit_optics.html) après téléchargement. Elle fonctionne hors ligne. Choisir le parent, la température et l’étape. Cliquer sur une variante pour la prendre comme nouveau parent. Les écarts affichés proviennent des mesures. Chaque système désigne une liste de cations en proportions nominales égales. Les teneurs chimiques mesurées peuvent s’en écarter.

## Exemple à vérifier en laboratoire

À 700 °C sous air initial, Ce-La-Sm-Y-Zr présente un gap de 3,36 eV. En remplaçant Y par Pr, Ce-La-Pr-Sm-Zr présente un gap de 2,06 eV. Les deux systèmes sont signalés Fm-3m seuls dans S1. L’écart de −1,30 eV justifie une comparaison à préparation identique. Pour examiner une activité photocatalytique, mesurer une cinétique indépendante sous flux et spectre connus, avec témoins de photolyse et d’adsorption. Cette mesure manque dans cette série.

À 900 °C, le premier système est multiphasé. Le filtre de la page évite de confondre ce changement de phase avec un effet propre à Pr. Les phases initiales ne garantissent pas la structure aux étapes suivantes.

## Provenance

- M. Kumbhakar et al., [Advanced Energy Materials, 2023](https://doi.org/10.1002/aenm.202204337), [supplément](https://advanced.onlinelibrary.wiley.com/action/downloadSupplement?doi=10.1002%2Faenm.202204337&file=aenm202204337-sup-0001-SuppMat.pdf). Empreinte SHA-256 du PDF consulté `dd8bb869c479e307e3963e12a1c3522da0dd249748b4a94080f4cab5ec7415c5`.
- [Grille de 64 systèmes](../data/properties/kit2023.csv). Les tables S1 et S2 décrivent les phases à 700 et 900 °C. Deux phases Fm-3m distinctes comptent comme plusieurs phases. La première ligne de S1, sans groupe d’espace dans l’extraction, reste inconnue. Aucune maille douteuse de ces tables n’a servi de cible.
- [512 observations](../data/properties/kit_cycles.csv). Deux extractions du même PDF, par coordonnées des objets texte et par PDFKit, donnent les mêmes valeurs. La seconde lecture contrôle la transcription, sans apporter de réplication expérimentale. Les 128 gaps de S3 répètent les premières mesures de S4 et S5. Le tableau 2 arrondi du texte principal est également redondant.
- Le cycle comporte l’air initial, Ar, 10 % de H₂ dans Ar et le retour à l’air, dans cet ordre sur le même échantillon à température fixée. Les effets de l’ordre, du temps et de l’atmosphère sont confondus. Chaque température est considérée séparément.
- [Témoin indépendant de procédé](../data/properties/apl2020.csv), [APL Materials, tableau I](https://doi.org/10.1063/5.0007944). À composition constante Ce-La-Pr-Sm-Y, les six mesures vont de 1,93 à 3,21 eV, avec une imprécision annoncée de ±0,10 eV. Elles restent séparées du test KIT. Les valeurs 1,9 et 2,5 du résumé sont des arrondis des mêmes observations. Les mailles Ia-3 et Fm-3m diffèrent de convention.

## Validation interne

Le [rapport reproductible](../QC/kit_optics.md) teste la capacité à interpoler dans une seule étude, toutes phases confondues. Les huit valeurs d’un système sont retirées ensemble. Chaque étape a ses propres coefficients. La régression ridge utilise sept indicatrices de présence, leurs 21 paires et l’indicatrice Pr ou Tb. Pénalité fixée à 1 avec constante libre. Le modèle ignore la phase mesurée. Les trois références sont la moyenne d’entraînement, la moyenne des voisins de Jaccard les plus proches à égalité et la moyenne du groupe avec ou sans Pr/Tb. Si le groupe est absent, la règle utilise la moyenne globale d’entraînement.

Le rayon est le quantile empirique à 90 % des erreurs absolues obtenues en retirant successivement chaque système du jeu d’entraînement, arrondi au rang supérieur par NumPy. Le code calcule ces erreurs par la diagonale de la matrice de projection régularisée. Un test recalcule les ajustements explicitement. Les bornes prédiction ± rayon quantifient la dispersion interne. Elles ne garantissent aucune couverture sur une nouvelle étude.

Pour les 29 systèmes d’au moins cinq cations, le voisin obtient 0,204 eV d’erreur moyenne contre 0,211 pour ridge. L’écart est trop faible pour conclure à une supériorité générale. En air initial à 700 °C, la règle Pr/Tb atteint 0,072 eV. Les conditions réductrices sont plus difficiles. Le calcul qui exclut entièrement un cation montre les limites du transfert chimique. Ces analyses exploratoires ont été choisies après consultation des données. Elles ne modifient pas le test prospectif des usages.

## Reproduire

Les comparaisons de mesures utilisent la bibliothèque standard. Le rapport requiert NumPy 1.26 ou plus. Les tests de la page utilisent Node.js. Le contrôle de candidats attend des colonnes `id` et `parts`, par exemple `Ce20 La20 Sm20 Y20 Zr20`. Une correspondance des seuls éléments ne transfère aucun gap à d’autres proportions. Un système hors grille peut être publié ailleurs.

```sh
python tools/kit_optics.py --parent Ce-La-Sm-Y-Zr --single
python tools/kit_optics.py --parent Ce-La-Pr-Sm-Y --condition return_air_900_eV
python tools/kit_optics.py --candidates data/properties/candidates.csv
python tools/kit_optics.py --check
python -m pytest -q tests/test_kit_optics.py
```
