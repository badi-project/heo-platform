# Protocole 12 — fluorine ou pyrochlore : la règle des rayons

Écrit le 31 décembre 2026, après lecture du test externe (protocole 11), avant tout calcul de
la règle sur la base, sur le jeu externe et sur le jeu aveugle ci-dessous.

## Pourquoi

Sur 98 compositions inédites, le modèle se trompe 21 fois, dont 17 entre fluorine et
pyrochlore. Dans la base, 22 des 38 pyrochlores sont invérifiables (protocole 1) : apprendre
cette frontière sur ces étiquettes est fragile. Elle est connue autrement : un pyrochlore
ordonné demande r(A, VIII) / r(B, VI) ≥ 1,46. Ce seuil a été retrouvé sur 37 oxydes A2B2O7 à
haute entropie (Teng et al., *J. Eur. Ceram. Soc.*, 2021, lu en résumé).

## Règle

`src/radius_rule.py`. Elle ne s'applique que si le classifieur a déjà choisi fluorine ou
pyrochlore, et tranche entre les deux. **Aucun paramètre n'est ajusté** : seuil publié, rayons de
Shannon, sites de `features.ab_split`, valences usuelles. Le modèle n'est pas modifié.

## Jeux

- **Z**, aveugle : `data/external/fluorine_pyrochlore_2.csv`, compositions trouvées par deux
  nouvelles recherches, absentes de la base et du jeu externe, étiquetées dans les résumés par
  Claude avant tout calcul. Mêmes règles d'exclusion qu'au protocole 11. Les auteurs de ces
  articles ont parfois choisi leurs compositions avec cette même règle : elle est un peu avantagée.
- **X** : les 43 fluorines et pyrochlores du protocole 11. Leurs erreurs ont été vues : non aveugle.
- **B** : les fluorines et pyrochlores de la base, prédictions hors pli.

## Critères

1. **Z** : exactitude du modèle avec la règle supérieure à celle du modèle seul, intervalle
   apparié à 95 % (bootstrap par article) excluant zéro.
2. **Z** : exactitude avec la règle d'au moins 85 %.
3. **B** : la règle ne dégrade pas l'exactitude hors pli de plus d'un point.

La règle n'est intégrée que si les trois critères sont atteints.
