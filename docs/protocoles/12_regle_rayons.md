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

## Résultat, puis amendement A1 — 31 décembre 2026

**Résultat.** Les trois critères sont manqués ; la règle n'est pas intégrée. Sur Z, l'exactitude
passe de 0,45 à 0,74, intervalle de la différence [+0,000 ; +0,545]. Sur la base, elle baisse
(0,83 → 0,68 sur les deux familles). Les trois erreurs propres à la règle sur Z sont des solutions
solides MO2-δ, pas des A2B2O7. Les huit autres viennent du classifieur, qui choisit une troisième
famille.

**Correction.** Condition oubliée, de définition et non d'ajustement : un pyrochlore ordonné est un
A2B2O7, donc la charge moyenne de A plus celle de B vaut 7, à 0,1 près (tolérance choisie avant
calcul). Sinon : fluorine. Seuil de rayons inchangé.

**Jugement.** Z et X ont été vus : ils ne comptent plus. Nouveau jeu aveugle **W**
(`data/external/fluorine_pyrochlore_3.csv`), issu de nouvelles recherches, systèmes absents de la
base, de X et de Z. L'effet sur la base **B** n'a pas été calculé avec cette version. Critères :

1. **W** : exactitude avec la règle au moins égale à celle du modèle seul, et d'au moins 80 %.
2. **B** : gain ou perte sur les deux familles, hors pli ; perte d'au plus un point toutes familles.
3. **X + Z + W** réunis : amélioration, intervalle apparié à 95 % excluant zéro.

La règle est intégrée si les trois sont atteints.

## Résultat de l'amendement A1, 31 décembre 2026

Critères 2 et 3 atteints, critère 1 manqué : sur W, 0,24 → 0,43, loin des 0,80 demandés. **La règle
n'est donc pas intégrée à la décision.** Les douze erreurs sur W viennent toutes du classifieur, qui
choisit une troisième famille (pyrochlores au bismuth ou au plomb, presque absents de la base) ;
la règle ne s'y applique pas. Là où elle s'applique (84 compositions des trois jeux), elle a raison
77 fois, le modèle seul 47 fois. Elle est affichée comme second avis, à côté de la prédiction.
