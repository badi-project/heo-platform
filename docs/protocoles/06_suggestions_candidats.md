# Protocole 6 — suggestions d'ajout d'éléments et liste de candidats horodatée

Écrit le 9 décembre 2026, après les étapes 3 à 5 et avant tout calcul de cette étape.

## 1. Ce que produit l'étape

Pour chaque domaine validé, deux listes figées, publiées avec leur empreinte SHA-256 :

1. **Nouveaux systèmes** : compositions jamais publiées que le modèle place en tête pour
   le domaine.
2. **Ajouts et substitutions** : pour un système déjà publié dans le domaine, l'élément
   à ajouter (S + e) ou à échanger (S − a + e) qui augmente le plus le score du domaine.

Le score dit « ressemble aux systèmes où cet usage a été publié », pas « sera
performant ». Une suggestion d'ajout se lit donc : « cet élément rapproche ce système de
ceux que la communauté a trouvés utiles dans ce domaine ».

## 2. Domaines

Seulement ceux qui ont atteint le critère de l'étape 3 **et** dont la PR-AUC du modèle
dépasse celle du système positif le plus proche au test rétrospectif de l'étape 4 :
batteries, barrières thermiques, diélectriques, photocatalyse, piles SOFC/PCFC.
Magnétisme, électrocatalyse de l'oxygène, catalyse thermique et les autres n'ont pas de
liste : le modèle n'y a pas fait ses preuves.

## 3. Modèles

- Arbres boostés de l'étape 3 (134 descripteurs, mêmes hyperparamètres), réentraînés sur
  les 535 systèmes, toutes années.
- Logistique sur la présence des cations, réentraînée de même : l'étape 4 ne permet pas
  de la distinguer des arbres, elle sert de second avis.

## 4. Espaces explorés

- Nouveaux systèmes : les 4 030 candidats équimolaires non publiés de
  `data/heo_candidats.csv` (déjà dans le domaine d'applicabilité du classifieur de
  famille).
- Ajouts et substitutions : pour chaque système publié positif dans le domaine, tous les
  S + e et S − a + e équimolaires, e parmi les 54 cations de la base, sans système déjà
  publié, au plus 8 cations.

## 5. Filtres, fixés d'avance

- Domaine d'applicabilité du classifieur de famille respecté (distance ≤ seuil exporté).
- Probabilité de la famille prédite ≥ 0,8 (zone où elle est fiable, étape 2).
- **Consensus** : la composition est dans les 10 % premiers de son espace pour les
  arbres **et** pour la logistique.
- Ajouts et substitutions : gain de score des arbres > 0 et famille prédite identique à
  celle du système parent (on améliore un matériau sans changer sa structure).
- Classement final par score des arbres (nouveaux systèmes) ou par gain (ajouts) ; 20
  lignes par domaine et par liste au plus ; au plus 3 suggestions par système parent.

## 6. Gel et test futur

- Fichier `data/candidats_domaines.csv`, daté du 9 décembre 2026, empreinte SHA-256
  écrite dans `QC/candidats_domaines.txt`. L'historique Git public fait foi de la date.
- Test aveugle (étape 7) : à partir de 2027, compter les couples système/domaine publiés
  après cette date et comparer le taux de candidats confirmés à celui d'un tirage au
  hasard dans les mêmes espaces, avec le même filtre de famille. Ce test est décrit ici
  pour qu'il ne puisse pas être choisi après coup.
- Les scores des arbres équilibrés ne sont pas des probabilités calibrées : ils servent
  à classer, pas à annoncer une chance de succès.

Script : `tools/domain_candidates.py`, mode `--check`.

## Amendement A1 (9 décembre 2026, après une première exécution, avant publication de toute liste)

La première exécution comparait le score d'un système parent **vu à l'entraînement** au
score de systèmes enfants **jamais vus**. Les arbres ajustent presque parfaitement leurs
exemples d'entraînement : le gain était biaisé (nul pour les parents bien ajustés, énorme
pour ceux dont la stœchiométrie publiée diffère de l'équimolaire). Ce biais rend la liste
d'ajouts ininterprétable ; il ne s'agit pas d'un réglage sur un résultat.

Correction : le gain d'un ajout ou d'une substitution est calculé avec le modèle du pli
(20 plis groupés par système et publication, ceux de l'étape 3) qui **n'a pas vu** le
système parent ; parent et enfant sont notés par ce même modèle. Le filtre de consensus
et la liste des nouveaux systèmes ne changent pas. Tout le reste du protocole est
inchangé. La première exécution (143 lignes, SHA-256
c2e1452498c843f97cade904c41487b325fa9b25e3e178214ed44219997bd548) n'est pas publiée.
