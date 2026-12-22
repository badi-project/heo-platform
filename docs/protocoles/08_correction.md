# A1 • Amendement du 12 décembre 2026

Les protocoles 4, 5 et 7, la base et les suggestions du 9 décembre restent archivés.
Les modifications suivantes ont été décidées après examen des résultats initiaux.
La [version antérieure](https://github.com/badi-project/heo-platform/tree/a7f487bb7c7998e84982006873e8aee213dad706)
reste la référence pour reproduire les scores historiques.

## Usages publiés

La moyenne des descripteurs incorporait les publications postérieures à la coupure.
Sur 71 systèmes présents de part et d’autre de 2024, 23 présentent après 2024 des
fractions absentes de leur historique. Le vocabulaire des indicatrices dépendait
également de la base complète.

- Les fractions et le choix des 30 indicatrices sont désormais calculés sur les articles
  parus au plus tard en 2024. Pour les nouveaux systèmes A, fixer les fractions
  équimolaires avant de calculer les descripteurs. Ce choix représente une requête
  sans information de dosage et peut pénaliser les structures à plusieurs sites.
- Le test B utilisait des systèmes vus comme négatifs par le même modèle.
  Assigner chaque système à un des cinq plis par composante historique
  système-publication. Évaluer uniquement les candidats du pli tenu à l’écart.
  Les scores entre plis peuvent avoir des échelles différentes. Test B exploratoire.
- Le rappel au seuil compte l’espérance sous rupture aléatoire des égalités.
  AP désigne average precision, moyenne des précisions pondérées par les gains de rappel.
  Les intervalles restent appariés sur les groupes de publications du test A.
  La liste des systèmes du test et la sélection des domaines évaluables sont connues.
  L’évaluation reste rétrospective et conditionnelle au choix de publier.
- Le passage de 0,407 à 0,289 cumule ces changements. Il ne mesure pas séparément
  la contribution de la fuite temporelle. Refaire avec les commandes ci-dessous.

```sh
python tools/check_chronology.py
python tools/retro_discovery.py --check
python tools/physical_descriptors.py --check
python tools/blind_test.py --pools
```

## Test futur

Contrôler le SHA-256 de la liste. Conserver la première date publique ISO, obligatoire
pour l’année du gel et l’année en cours. Toute antériorité retrouvée exclut le couple.
Le seuil de cinq porte sur l’union distincte des couples des espaces ayant une liste
non vide. Un même système proposé pour deux usages compte deux fois, pour un même
usage une seule fois. Pour éviter une p-valeur nulle, utiliser (1 + dépassements
ou égalités) / 10 001 et afficher aussi la valeur initiale. Aucun essai prospectif réel
avant le 1er janvier 2028. Une publication ultérieure n’établit pas une performance.
