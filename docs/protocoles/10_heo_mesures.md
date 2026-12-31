# Protocole 10 — vrais oxydes à haute entropie : maille prédite et diffractogrammes mesurés

Écrit le 31 décembre 2026. À cette date, la table des compositions a été lue ; aucune
prédiction n'a été calculée sur ces échantillons et aucun diffractogramme n'a été ouvert
au-delà de ses premières lignes.

## Données

`data/reference/kit2021/` : 106 échantillons (Y,Sm,La,Ce,Pr)Ox, composition mesurée,
structure, maille affinée publiée, diffractogramme.

**Échantillons retenus** : les cinq cations présents (nos 31 à 106), une seule phase à 100 %,
Fm-3m ou Ia-3. Écarté : le no 89, dont la maille et la taille de cristallite sont, au dernier
chiffre, celles du no 24 (probable erreur de recopie de la source). Pour Ia-3 (bixbyite, une
surstructure de la fluorine), la maille est divisée par deux.

**Antériorité.** La composition équimolaire de ce système figure déjà dans la validation du
modèle de maille (`FL11`, autre laboratoire), et la famille fluorine de ce modèle avait été
corrigée après lecture de résidus. Le test porte donc sur la généralisation à 70 autres
compositions du même système, pas sur une chimie nouvelle.

**Longueur d'onde.** Non donnée par le dépôt. Elle est choisie parmi Cu, Co, Mo, Cr et Fe
(`RADIATION`) sur les seuls oxydes simples CeO2 et PrOx (nos 4 et 5) : celle qui retrouve leur
maille publiée. Ces deux échantillons ne servent à rien d'autre.

## Critères

1. **Maille prédite par la composition seule** : écart absolu moyen à la mesure d'au plus 1 %.
2. **Sensibilité à la composition** : corrélation de rang entre mailles prédites et mesurées
   d'au moins 0,70. Référence donnée à côté : l'erreur d'une prédiction constante, égale à la
   moyenne de la série (elle connaît donc la réponse moyenne ; le modèle, non).
3. **Diffractogramme** : fluorine classée première et annoncée (principale ou présente dans un
   mélange) dans au moins 95 % des cas.
4. **Maille affinée** par `src/xrdfit.py` : écart absolu médian d'au plus 0,10 % à la maille
   publiée, et au plus 0,25 % dans 95 % des cas.
5. **Incertitude affichée** supérieure à l'écart réel dans au moins 90 % des cas.

## Amendement A1 — 31 décembre 2026, après le premier passage

Critères 1 et 2 atteints. Critères 3 à 5 : aucun diffractogramme indexé, car aucune des cinq
longueurs d'onde de laboratoire ne convient. Les raies de CeO2 et PrOx donnent environ 1,21 Å :
un rayonnement synchrotron, que l'outil ne savait pas traiter.

**Correction.** La longueur d'onde peut maintenant être donnée librement, sans raie Kα2. Ici elle
est ajustée, avec un décalage de zéro par échantillon, sur les seuls nos 4 et 5 et leurs mailles
publiées. Critères et seuils inchangés, écrits avant ce second passage.

## Amendement A2 — 31 décembre 2026

Second passage : fluorine reconnue dans 67 cas sur 72 (critère 3 manqué), écart médian de maille
0,27 % (critère 4 manqué), incertitude trop étroite (critère 5 manqué).

**Diagnostic, fait sur les seuls échantillons impairs.**

- Les pics sont larges. La position était lue sur trois points au sommet, qui suivent le bruit ;
  et les fenêtres de recherche, faites pour des pics fins, en perdaient.
- Il reste un écart systématique : l'échelle de la bibliothèque. Elle donne CeO2 à 5,3883 Å contre
  5,4135 Å (`RF08`), et la composition équimolaire à 5,4683 Å contre 5,5071 Å (`FL11`), d'autres
  mesures déjà dans le dépôt : -0,47 % et -0,70 %.

**Correction de l'outil.** Parabole ajustée sur tous les points au-dessus de 80 % du sommet ;
lissage, fond et fenêtres élargis quand le pic le plus fort dépasse 0,4° de largeur. Rien n'est
corrigé pour l'échelle : les critères 4 et 5 restent jugés contre les valeurs publiées.

**Jugement.** Les cinq critères, seuils inchangés, sont donnés à part pour les échantillons
**pairs**, qui n'ont pas servi à la mise au point.

## Amendement A3 — 31 décembre 2026

Troisième passage, après A2 : la dispersion des mailles affinées passe de 0,25 à 0,14 %, mais la
reconnaissance recule à 60 sur 72 (29 sur 36 pour les pairs). Cause, trouvée sur les impairs : le
seuil de détection supposait un signal fait surtout de fond. Avec des pics de 0,8 à 1° de large,
des raies à 32 % du maximum étaient rejetées. Le fond est maintenant estimé sur la moitié basse du
signal quand les pics sont larges. L'incertitude minimale affichée sur une mesure propre passe de
0,05 à 0,10 %, d'après les écarts constatés sur les mesures du protocole 9.

Les échantillons pairs n'ont servi à aucun de ces choix, mais leurs totaux ont été lus au passage
précédent : le jugement ci-dessous n'est donc plus tout à fait aveugle.

**Résultat après A3.** Pairs : fluorine 36 / 36, écart médian 0,16 %, 95e centile 0,57 %, incertitude
couvrante 25 / 36. Critères 1, 2 et 3 atteints ; 4 et 5 manqués.
