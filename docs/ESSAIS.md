# Proposition d’essai à un laboratoire

## Un test de photocatalyse avec trois compositions

**Question.** À fraction de Pr identique, le cation remplacé importe-t-il pour la vitesse de réaction sous lumière visible ? La comparaison principale oppose F03 à HEO-3. HEO-0 mesure l’effet global de l’ajout de Pr. Ce test peut réfuter l’intérêt de la substitution ciblée.

| Code | Fractions nominales des cations en % | Rôle |
|---|---|---|
| HEO-0 | Ce, Gd, Sm, Y, Zr à 20 chacun | Témoin sans Pr, gap publié 3,15 eV |
| HEO-3 | Ce, Gd, Sm, Y, Zr à 19 chacun et Pr à 5 | Témoin à dilution répartie, gap publié 1,99 eV |
| F03 | Ce, Gd, Sm, Zr à 20 chacun, Y à 15 et Pr à 5 | Substitution ciblée de Y, gap estimé 2,06 eV |

Les deux témoins proviennent de [Gels, 2025](https://doi.org/10.3390/gels11020117). Le modèle suggère une baisse de gap par rapport à HEO-0, avec une forte dépendance à l’étude utilisée. Rien n’indique qu’il distingue de façon fiable F03 de HEO-3. Les trois poudres doivent être préparées ensemble avec une voie, une température et une histoire d’atmosphère comparables. Les références publiées ne remplacent pas ces témoins.

1. Fixer avant mesure la vitesse initiale massique de disparition d’un substrat non coloré, par exemple le phénol suivi par chromatographie, en µmol g⁻¹ h⁻¹. Consigner spectre et flux photonique incident, réacteur, température, pH, volume, concentration, masse, agitation, durée d’adsorption et fenêtre d’ajustement. Définir avec le laboratoire la plage de quantification et la marge minimale utile.
2. Planifier au départ trois blocs de synthèse indépendants comprenant chacun les trois compositions. Randomiser les mesures et masquer les codes à l’analyste. Les répétitions instrumentales restent imbriquées dans chaque lot. Inclure photolyse sans catalyseur, obscurité, blanc de méthode et catalyseur de référence. Conserver les échecs et les résultats négatifs.
3. Mesurer les fractions cationiques, phases et limites de détection par DRX, surface BET, absorption diffuse avec méthode d’ajustement explicite, valences et teneur en oxygène si possible. Examiner position des bandes vis-à-vis de la réaction visée, séparation des charges, relargage et stabilité après cycles. Quantifier séparément le carbone organique total. Une phase secondaire empêche d’attribuer le résultat à la seule fluorite.
4. Calculer pour chaque bloc la différence de vitesse F03 moins HEO-3. Présenter chaque différence, leur moyenne et l’incertitude entre blocs. Ce pilote sert à dimensionner une confirmation indépendante. Fixer son effectif, la marge et les exclusions avant de la lancer. Pour conclure à un gain utile, exiger que la borne basse de l’intervalle à 95 % sur la différence dépasse la marge, avec témoins valides, composition et stabilité confirmées. Sinon rapporter l’incertitude ou l’échec.

**Pourquoi mesurer directement l’activité ?** Dans [Molecules, 2026](https://doi.org/10.3390/molecules31040598), Pr40 et Pr50 ont le même gap publié de 2,66 eV. La décoloration du bleu de méthylène en 30 minutes diffère de 40,26 points. La présence de H₂O₂ et l’irradiation à 376 nm rendent ce test distinct de l’essai proposé sous visible. Voir aussi les [limites des essais sur colorants](https://doi.org/10.3390/molecules20010088).

## Autres séries à tester indépendamment

- [Pilote hydrothermal](../data/properties/pilot.csv). Reproduire d’abord le parent [Ce-Gd-Hf-Pr-Zr](https://doi.org/10.1016/j.surfin.2024.104815) et confirmer ses ratios. Sur l’hypothèse équimolaire, comparer le parent à Tb-10 et Ho-10. Chacun remplace la moitié du Hf initial, soit 10 % du total des cations. Les neuf variantes sont des hypothèses structurales. Hf, Ho et Lu sont absents de l’apprentissage optique. Les substitutions complètes restent exploratoires même quand le cation non couvert disparaît.
- [Noyaux magnétiques](../data/properties/magnesium.csv). Comparer Mn₀․₂Co₀․₂Ni₀․₂Cu₀․₂Fe₂․₂₋ₓMgₓO₄ avec x de 0 à 0,20 par pas de 0,05. Les deux extrêmes ont été mesurés à 300 K dans [J. Eur. Ceram. Soc., tableau 3](https://doi.org/10.1016/j.jeurceramsoc.2024.116686). L’aimantation massique passe de 63 à 57 emu/g et la coercivité de 56 à 20 Oe. L’effet intermédiaire et l’occupation des sites restent inconnus. Les trois autres entrées [Molecules, tableau 1](https://doi.org/10.3390/molecules28083468) ont une température non confirmée dans la transcription. Elles sont écartées de la comparaison à 300 K.
- Pour une utilisation en électroaimant, comparer à un noyau de référence de géométrie et densité documentées. Fixer régime continu ou alternatif, fréquence, induction et température d’usage. À 300 K, mesurer boucles B-H, perméabilité, saturation volumique, pertes par cycle et échauffement. Contrôler la porosité et la taille des grains. Choisir le compromis selon le dispositif avant les essais.

## Conserver les résultats

Le [gabarit de mesures](../data/properties/lab_template.csv) est distinct de la [fiche structurale](../data/lab_results_template.csv). Relier lab_result_id à id. Utiliser une ligne par lot et condition, joindre les données brutes, les réglages et les critères d’exclusion via raw_data_uri. Conserver les résultats manquants vides avec le motif dans result_status. Archiver la prédiction avant le premier essai et figer les témoins. Réserver les essais de confirmation hors de tout réentraînement jusqu’au bilan.
