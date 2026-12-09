# Protocole 4 — test de découverte rétrospectif

Écrit le 9 décembre 2026, avant tout calcul de cette étape et avant d'avoir lu les
résultats du modèle de domaine de l'étape 3 (son calcul tournait pendant la rédaction).

## 1. Question

Un modèle entraîné uniquement sur ce qui était publié jusqu'à fin 2024 aurait-il classé
en tête les systèmes cationiques dont un usage a été publié pour la première fois en
2025-2026 ? C'est le test le plus proche de l'usage visé : proposer des familles avant
que quelqu'un les essaie.

## 2. Données

- Base nettoyée de l'étape 3 (1043 lignes, colonne `domain`). Année = année de l'article.
- Entraînement : lignes d'année ≤ 2024. Un système est positif pour un domaine s'il y est
  publié avant fin 2024.
- Test A (nouveaux systèmes) : systèmes dont la première apparition est en 2025 ou
  après. Pour chaque domaine, positif = au moins un article 2025+ dans ce domaine.
- Test B (nouveaux usages de systèmes connus) : systèmes connus avant fin 2024 et non
  positifs pour le domaine à cette date ; positif = premier article dans ce domaine en
  2025+. Environ 65 couples seulement : rapporté, hors critère.
- Les deux lignes datées 2027 (articles en ligne avant leur numéro) comptent en 2025+.

## 3. Modèles comparés (tous ré-entraînés sur ≤ 2024 seulement)

- Modèle de l'étape 3 : arbres boostés, 134 descripteurs moyennés par système, mêmes
  hyperparamètres, aucun réglage.
- Système positif le plus proche : similarité de Jaccard maximale avec un système
  positif publié avant fin 2024.
- Logistique sur la présence des cations (C = 1, pondération équilibrée).
- Fréquence du domaine (équivaut au hasard pour le classement).

## 4. Métriques

- Par domaine ayant au moins 10 systèmes positifs en entraînement et au moins 5 dans le
  test A : PR-AUC, ROC-AUC, rappel dans les 10 % premiers du classement.
- Agrégat : moyenne des PR-AUC sur ces domaines (macro), `other` exclu (hétérogène).
- Intervalles : bootstrap (1000 tirages, graine 0) sur les composantes
  système + publication du test ; le même tirage sert à tous les domaines et à tous les
  modèles (différences appariées).

## 5. Critère, fixé d'avance

- Succès si la PR-AUC macro du modèle dépasse celle du système positif le plus proche,
  intervalle apparié à 95 % excluant zéro, sur le test A.
- La comparaison à la logistique sur les cations et les résultats par domaine sont
  rapportés quel que soit leur sens.
- Un échec est publié tel quel dans le rapport et le README ; il ne déclenche pas de
  réglage. L'étape 5 (descripteurs physiques) est jugée sur ce même test, avec le même
  critère, contre le modèle de l'étape 3.

## 6. Limites connues, écrites d'avance

- Les systèmes testés sont ceux que quelqu'un a choisi de publier : le test mesure la
  capacité à ordonner des systèmes plausibles, pas à trier tout l'espace chimique.
- Un domaine absent n'est pas un échec du matériau, seulement une absence de publication.
- La base est issue de résumés et de textes extraits : l'audit de l'étape 1 estime à
  environ 12 % les erreurs de domaine avant réétiquetage.

Script : `tools/retro_discovery.py`, rapport `QC/retro_discovery.txt`, mode `--check`.
