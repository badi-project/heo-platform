# Choisir une composition à tester

Une publication indique qu’une équipe a étudié un système. La prédiction de famille décrit sa structure plausible. Pour sélectionner un matériau fonctionnel, il faut encore mesurer une propriété dans des conditions définies. Ce module traite ces trois questions séparément.

## Reproduire

Depuis la racine, avec Python 3.12 et les versions de requirements-train.txt pour la reproduction complète.

```sh
python -m pip install -r requirements-train.txt -r requirements.txt
python tools/validate_kit.py
python tools/discover.py --check
python tools/discover.py --target 2.10 --out essai_01
python -m pytest tests -q
```

Le dossier de sortie doit être neuf. Il contient les CSV, le rapport, la grille des interventions admissibles et des cellules périodiques XYZ. Sans option, le script régénère les tables dérivées et le rapport du dépôt. Les fichiers d’entrée sont conservés. La cible de 2,10 eV est un choix de travail modifiable, sans optimum physique présumé. Les identifiants F01 à F10 sont locaux à une exécution. Toujours conserver aussi les fractions et la version du code.

## Données et critères

Les identifiants comme HEO-0 sont locaux à cette base. Dans [optics.csv](../data/properties/optics.csv), [magnets.csv](../data/properties/magnets.csv) et les résultats, `parts` donne des rapports nominaux de cations à normaliser par leur somme. La proportion d’oxygène reste indépendante. Une case vide signale une information absente. Une valeur de gap est une estimation expérimentale dépendante de la méthode d’extraction. La diversité des méthodes, des défauts et des préparations limite le transfert.

| Source | Observations | Usage |
|---|---|---|
| [Kumbhakar et al., supplément S1 à S5](https://doi.org/10.1002/aenm.202204337) | [64 systèmes](../data/properties/kit2023.csv), températures 700 et 900 °C, cycle air, Ar, H₂/Ar puis retour à l’air | 21 points à 700 °C sous air initial avec ≥ 5 cations et Fm-3m seul dans S1 |
| [APL Materials, tableau I](https://doi.org/10.1063/5.0007944) | Ce-La-Pr-Sm-Y à 750 °C, 1,93 eV dans l’air puis 2,47 eV après vide, imprécision publiée de 0,10 eV | air initial seulement |
| [Gels, tableau 1 et figure 2](https://doi.org/10.3390/gels11020117) | sept teneurs en Pr, base Ce-Gd-Sm-Y-Zr, 950 °C, 2 h | série de dose |
| [Molecules, tableaux 2 et 3](https://doi.org/10.3390/molecules31040598) | quatre teneurs en Pr, base Ce-Zr-Sm-Eu, 700 °C, 8 h | série de dose, décoloration conservée séparément |
| [JSSC, résumé](https://doi.org/10.1016/j.jssc.2026.126073) | deux oxydes RE₂Ce₂O₇ par pyrolyse en flamme. Ce représente la moitié des cations | contraste avec et sans Pr |
| [Surfaces and Interfaces, résumé](https://doi.org/10.1016/j.surfin.2024.104815) | CGHPZ, synthèse hydrothermale, 2,01 eV | fractions égales supposées pour le pilote, exclu de l’ajustement |

Les 512 mesures successives de S4 et S5 appartiennent à une étude unique. Les 128 valeurs de S3 en air initial sont vérifiées à l’identique. Les quatre références arrondies du tableau 2 dans optics.csv sont exclues du modèle. L’ordre des traitements et l’atmosphère restent confondus. Le code ne propage aucune phase initiale aux étapes ultérieures. Les 35 quaternaires sont hors du champ du modèle structural. Parmi les 29 autres systèmes à 700 °C, sept multiphasés et une bixbyite sont écartés. Une ligne quaternaire sans attribution claire reste inconnue. Les 21 retenus sont donc sélectionnés sur une phase connue, ce qui favorise les cas de synthèse réussie.

## Ce que mesure la validation

- [Prédictions hors étude](../data/properties/holdout.csv). Chaque pli retire une publication entière et supprime de l’apprentissage tous les systèmes ayant les mêmes éléments que le test, quelles que soient les fractions. Les scores agrègent d’abord les erreurs absolues par DOI, puis donnent le même poids aux cinq DOI. Les références utilisent les mêmes plis. La référence Pr/Tb prend la moyenne des échantillons ayant le même indicateur de présence d’au moins un des deux cations. En l’absence de correspondance, elle revient à la moyenne globale du pli.
- La distance de composition D est la demi-somme des écarts absolus des fractions. La régression à noyau utilise exp(−D/0,4 − somme des écarts absolus en Pr et Tb plafonnés individuellement à 0,05 puis divisés par 0,05). Constante libre, pénalité 0,025, poids total identique par étude. Ce choix de saturation est heuristique. Les séries ont servi au développement. Ces comparaisons rétrospectives ne valent pas une validation externe sur une étude encore inconnue.
- [Contrastes](../data/properties/contrasts.csv). On soustrait deux prédictions faites hors étude pour estimer Δgap. La comparaison porte sur des couples du même DOI, de même voie, température et atmosphère renseignées, avec au plus un élément entrant et un sortant. Les autres fractions peuvent varier. Plusieurs comparaisons partagent une mesure et les contrastes KIT dominent le décompte. Des conditions manquantes peuvent masquer des différences. L’erreur de signe ne tient pas compte de l’imprécision instrumentale.
- [Interpolation](../data/properties/dose.csv). Retirer un dosage intérieur à la fois, conserver une matrice de ratios fixes hors Pr et interpoler entre les deux voisins de la même série. Aucune extrapolation. [Test par cation](../data/properties/elements.csv) en retirant les publications entières contenant l’élément, témoins compris, si au moins deux études restent disponibles. Les plis se recoupent.
- [Budget de trois essais](../QC/discovery.md). Parmi les séries de plus de trois mesures, choisir les trois gaps prédits les plus faibles et relever le minimum observé. Le calcul énumère toutes les sélections possibles à égalité de score. Le noyau manque notamment le meilleur résultat KIT et y fait moins bien que le tirage aléatoire moyen. L’optimisation d’un gap minimal et la recherche d’une valeur cible sont deux exercices différents.

## Choix des variantes

Trois parents équimolaires, cinq éléments à remplacer, cinq entrants possibles par parent dans l’ensemble Ce, Eu, Gd, La, Nd, Pr, Sm, Tb, Y, Zr et cinq transferts de 2,5 à 20 points de pourcentage des cations. Les fractions nominales déjà mesurées sont exclues, y compris sous d’autres traitements. On demande une fluorite prédite avec score ≥ 0,80 dans le domaine structural et D ≤ 0,25 du corpus optique. Tous les enfants de cette grille sont mécaniquement proches de leur parent. Ce filtre ne démontre aucune capacité d’extrapolation. Le score structural ne renseigne ni le monophasage ni la stabilité.

Le calcul ajuste de nouveau le modèle sans chaque étude. Les extrêmes des gaps et des Δ obtenus testent la sensibilité, sans garantie de couverture. La colonne delta_without_parent retire toute l’étude du parent. Le Δ central compare deux valeurs modélisées. Les trois objectifs à minimiser sont la distance à la cible, l’étendue des prédictions au retrait des études et D au voisin le plus proche. On parcourt les fronts de Pareto, puis l’écart à la cible, l’étendue et la formule. On impose la présence de Ce ou Zr, un écart ≤ 0,30 eV, un exemplaire par système et au plus quatre par parent et par entrant. Ces seuils sont des choix exploratoires. Le résultat est un portefeuille d’expériences. Ni le rang ni les décimales exportées n’établissent une supériorité. La proximité d’une étude connue et une recherche bibliographique incomplète excluent toute affirmation de nouveauté.

## Préparer des calculs atomistiques

[Cellules](../data/properties/cells.csv) de 2 × 4 × 5 mailles fluorite conventionnelles, 160 cations et 320 sites anioniques. On utilise la maille structurale estimée, avec Ce, Hf et Zr à +4, les autres à +3 et deux scénarios limites pour Pr et Tb à +3 ou +4. Le nombre d’oxygènes à −2 assure une charge totale nulle. δ est le nombre de sites vacants divisé par 160 dans MO₂₋δ. Le témoin HEO-3 contient 19 % de chaque cation hôte, incompatible avec cette taille. Il reste dans les témoins sans arrondi de ses fractions.

Pour chaque graine 7, 31 et 83, la répartition cationique est figée. Jusqu’à douze échanges oxygène-lacune diminuent l’énergie électrostatique périodique d’Ewald par rapport au départ aléatoire. Les colonnes dE sont des variations par cation en unités de e²/(4πε₀a), comparables uniquement à composition, maille et valences fixes. Le test retrouve la constante de Madelung de NaCl et contrôle la convergence numérique. Des cations de même charge sont indiscernables dans cette approximation. Les structures restent idéales, sans relaxation, polarisation ni électronique. Aucun calcul DFT de gap, d’énergie de formation ou de stabilité n’est revendiqué. Pour poursuivre, comparer des configurations indépendantes après relaxation, contrôler les valences et le magnétisme et inclure les phases concurrentes avec le même protocole de calcul.
