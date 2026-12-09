# Protocole 2 — évaluation de niveau publication

Écrit le 9 décembre 2026, avant tout calcul, sur la base auditée (étape 1, PR 7).

## 1. Ce qui manque

Les métriques du classifieur sont publiées sans intervalle de confiance, et chaque
échantillon compte une fois : un système très étudié, comme (CoCrFeMnNi)₃O₄ ou
(MgCoNiCuZn)O, pèse des dizaines de fois plus qu'un système publié une seule fois. La
validation croisée groupe par système cationique, mais deux systèmes d'un même article
peuvent tomber dans des plis différents.

## 2. Ce qui est ajouté à `tools/train_model.py`

1. **Groupage système + publication** : composantes connexes du graphe qui relie un
   système à chaque article qui le rapporte. Validation croisée en 20 plis sur ces
   composantes, mêmes hyperparamètres.
2. **Intervalles de confiance** : bootstrap sur les groupes (1 000 tirages, graine 0)
   pour l'exactitude et la F1 macro de chaque validation (groupée, temporelle, chimie
   inédite) et de chaque référence.
3. **Une voix par système** : exactitude où chaque système cationique pèse 1, quel que
   soit son nombre d'échantillons.
4. **Comparaison appariée aux références** : bootstrap apparié par groupe de la
   différence d'exactitude modèle − référence, avec son intervalle.
5. **Courbe de fiabilité** des probabilités calibrées : 10 classes de confiance, effectif,
   confiance moyenne et exactitude observée de chacune.

## 3. Critères, fixés d'avance

- Aucune métrique n'est retirée ni remplacée ; les nouvelles s'ajoutent au rapport.
- Le chiffre mis en avant dans le README est **le plus prudent** des deux groupages,
  avec son intervalle.
- Le modèle est déclaré meilleur qu'une référence seulement si l'intervalle à 95 % de
  la différence appariée exclut zéro.
- Le modèle exporté, sa température et le jeu de contrôle ne changent pas : cette étape
  mesure, elle ne réentraîne rien. La parité doit rester nulle.
- Réussite : rapport régénéré, `--check` et tests verts.
