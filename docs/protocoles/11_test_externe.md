# Protocole 11 — familles : test externe, modèles concurrents, ensembles garantis

Écrit le 31 décembre 2026, après l'étiquetage du jeu externe et avant toute prédiction
sur lui.

## Jeu externe

`data/external/heo_externe.csv` : compositions publiées dont **le système cationique est absent
de la base** (brute et curée), trouvées par six recherches Consensus (1 092 articles
uniques, dont environ 80 avec une formule lisible et une structure nommée). Étiquette lue dans
le résumé ou le titre par un modèle de langue (Claude), article par article, **avant** toute
prédiction ; elle n'a pas été relue par un chimiste.

Écartés à la lecture : structures hors des six familles, mélanges de phases, structure qui
change avec la température dans le même article, composition ambiguë. Une composition par
système. « Fluorine défectueuse » compte comme fluorine ; les pérovskites déformées comme
pérovskites. Quand une série est donnée, un seul membre est retenu, dans le domaine annoncé
monophasé. Quand l'article contredit l'usage (un zirconate de petites terres rares dit
pyrochlore), l'étiquette de l'article est conservée.

Limites connues d'avance : peu de spinelles et presque pas de rocksalt (la base les contient
déjà) ; beaucoup de zirconates, qui sont le point faible du modèle.

## Modèles

- **A** : modèle publié (`app/heo_model.json`), inchangé.
- **B** : régression logistique sur les 134 descripteurs, réglages de `tools/train_model.py`.
- **C** : 1 000 arbres « extra-trees », `min_samples_leaf=1`, `class_weight="balanced"`.
- **D** : moyenne des probabilités calibrées de A, B et C.
- Références : système publié le plus proche ; arbres sur la présence des cations.

Chaque modèle est calibré par une température ajustée hors pli. Le **candidat** est celui de
B, C, D qui a la plus faible log-vraisemblance négative en validation croisée sur la base
(20 plis, groupes système + publication). Le jeu externe ne sert pas à le choisir.

## Critères

1. **Le chiffre annoncé tient-il ?** 92,4 % est dans l'intervalle à 95 % de l'exactitude de A sur
   le jeu externe (bootstrap par article).
2. **A est utile** : exactitude supérieure à celle du système le plus proche, intervalle apparié
   excluant zéro.
3. **Remplacement** : le candidat n'est proposé pour remplacer A que si sa log-vraisemblance est
   meilleure en validation croisée (intervalle apparié excluant zéro) **et** meilleure sur le jeu
   externe.
4. **Ensembles garantis** : un ensemble de familles au niveau 90 % (prédiction conforme, seuil
   calculé sur les probabilités hors pli de la base) contient la bonne famille dans au moins
   90 % des cas externes. Leur taille moyenne est publiée.

Les résultats sont donnés par famille. Tout critère manqué est publié tel quel. Le modèle gelé
du protocole 7 (test aveugle de 2028) n'est pas modifié.

## Résultat, 31 décembre 2026

Critères 1, 3a et 4 manqués ; 2 et 3b atteints. Le modèle publié donne 78,6 % [68,2-88,7] : les
92,4 % de la validation croisée ne se retrouvent pas sur ces compositions. Le modèle D (moyenne)
n'est pas proposé, faute de gain démontré en validation croisée. Les ensembles à 90 % se réduisent
presque toujours à une seule famille et n'ont pas la couverture promise : la base et les nouvelles
publications ne sont pas échangeables. Ils ne sont pas affichés.
