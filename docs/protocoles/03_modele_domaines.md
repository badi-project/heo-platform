# Protocole 3 — domaines d'application : étiquettes et modèle

Écrit le 9 décembre 2026, avant tout calcul, sur la base des étapes 1 et 2 (PR 7 et 8).

## 1. Question

Pour une composition donnée, dans quels domaines des compositions semblables ont-elles
été publiées comme utiles ? Le modèle apprend **où la communauté a trouvé un usage**,
pas une performance : un domaine absent peut être un domaine non essayé. Il sert à
orienter la recherche, et l'étape 4 juge s'il aurait anticipé des usages publiés plus tard.

## 2. Taxonomie, fixée avant la réétiquetage

Le champ `app` actuel mélange des usages (`thermal` réunit barrières thermiques et
thermoélectricité ; `battery` réunit électrodes et catalyseurs de batterie métal-air) et
compte 12,5 % d'erreurs (audit de l'étape 1). Il est remplacé par `domain` :

| `domain` | contenu |
|---|---|
| `battery` | électrode, électrolyte ou revêtement d'une batterie à ions (Li, Na, K, Zn), anode de conversion, séparateur, hôte de soufre |
| `oxygen_electrocatalysis` | OER, ORR, électrolyse de l'eau côté oxygène, catalyseur de cathode Li-O₂, Li-CO₂ ou Zn-air |
| `other_electrocatalysis` | HER, réduction des nitrates, du NO, du CO₂ ou de N₂, oxydations organiques électrochimiques |
| `thermal_catalysis` | catalyse hétérogène sans lumière ni courant : oxydation de CO ou de COV, reformage, hydrogénation, SCR, support de métal |
| `photocatalysis` | réaction pilotée par la lumière : dégradation, production de H₂, réduction du CO₂, photo-Fenton, photothermique |
| `magnetic` | ordre magnétique, magnétocalorique, spintronique |
| `dielectric` | diélectrique, ferroélectrique, piézoélectrique, électrocalorique, stockage d'énergie diélectrique |
| `thermal_protection` | barrière thermique, conductivité thermique basse, corrosion CMAS ou vapeur, émissivité infrarouge haute température |
| `fuel_cell` | électrode ou électrolyte de pile SOFC / PCFC, cellule réversible |
| `supercapacitor` | électrode de supercondensateur ou de redresseur électrochimique |
| `electromagnetic` | absorption ou blindage électromagnétique |
| `sensing` | capteur (gaz, humidité, électrochimiluminescence, photodétecteur) |
| `other` | autre usage nommé (luminescence, mécanique, thermoélectricité, supraconductivité, revêtement anticorrosion…) |
| `none` | étude de synthèse ou de structure sans usage nommé |

## 3. Réétiquetage

- `tools/label_domains.py` propose un domaine par règles de mots-clés écrites dans le
  script, appliquées au titre, à la phrase source et au champ de performance.
- La correspondance de l'ancien champ vers la taxonomie est écrite aussi dans le script.
- Quand la règle et l'ancien champ s'accordent, le domaine est retenu. Quand ils
  divergent ou que la règle ne conclut pas, la ligne est relue (Claude) et tranchée,
  avec une justification, dans `QC/domaines_relus.csv`.
- Contrôle : sur les lignes de domaine relues à l'étape 1, l'accord entre le domaine
  final et le verdict de l'audit est rapporté.

## 4. Modèle

- Unité : le système cationique. Un système est positif pour un domaine si au moins un
  article l'y rapporte. Plusieurs domaines par système sont possibles.
- Un classifieur binaire par domaine ayant au moins 20 systèmes positifs, sur les 134
  descripteurs (arbres boostés, mêmes hyperparamètres que le classifieur de famille,
  pondération équilibrée).
- Validation croisée en 20 plis groupés par composantes système + publication.
- Métriques par domaine : aire sous la courbe ROC et aire sous la courbe
  précision-rappel (PR-AUC), avec intervalle de confiance par bootstrap sur les groupes.
- Références : fréquence du domaine (hasard), système publié le plus proche (Jaccard sur
  les cations), régression logistique sur la seule présence des cations.

## 5. Critères, fixés d'avance

- Le modèle est déclaré utile pour un domaine si sa PR-AUC dépasse celle du système
  publié le plus proche, intervalle apparié à 95 % excluant zéro.
- La comparaison à la présence des cations est rapportée quel que soit son sens.
- Domaines où le critère n'est pas atteint : le modèle n'affiche pas de score pour eux.
- Aucun hyperparamètre n'est réglé sur ces résultats.

## Amendement A1 (9 décembre 2026, après le réétiquetage, avant tout calcul du modèle)

Précisions d'exécution, écrites avant d'entraîner quoi que ce soit :

- `none` n'est pas un domaine modélisé. Un système seulement `none` est négatif partout.
  `other` est modélisé comme les autres domaines, mais il est hétérogène : son résultat
  est rapporté sans être utilisé pour orienter des candidats.
- Descripteurs d'un système : moyenne des 134 descripteurs de ses lignes (les
  stœchiométries publiées d'un même système diffèrent peu).
- Composantes : graphe biparti système–DOI sur toutes les lignes, une composante par
  système (même construction qu'à l'étape 2).
- Référence « système publié le plus proche », rendue continue pour pouvoir calculer
  une PR-AUC : score = similarité de Jaccard maximale entre les cations du système testé
  et ceux d'un système d'entraînement positif pour le domaine. C'est la version la plus
  forte des deux lectures possibles, donc la plus exigeante pour le modèle. La version
  « étiquette moyenne des voisins à similarité maximale » est rapportée à titre indicatif.
- Régression logistique sur la présence des cations : variables binaires, une par
  cation présent dans la base, pondération équilibrée, C = 1.
- Bootstrap : 1000 tirages sur les composantes, graine 0 ; un tirage sans positif est
  écarté. Différence appariée = PR-AUC modèle − PR-AUC référence sur les mêmes tirages.
- Le script est `tools/domain_model.py`, rapport `QC/domain_model.txt`, mode `--check`.
