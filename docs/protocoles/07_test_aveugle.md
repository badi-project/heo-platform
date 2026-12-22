# Protocole 7 — gel du modèle et test aveugle sur la littérature future

Écrit le 9 décembre 2026, avant toute donnée postérieure au gel.

## 1. Gel

- Modèle gelé : le code et les données du commit qui ajoute ce protocole. La liste
  `data/candidats_domaines.csv` (SHA-256
  b61ee5ec3c09406b225ca4e19fc255155e4435002f432b800499a31849bbc7d0) et le code qui la
  régénère ne changent plus. Toute version ultérieure du modèle est un autre modèle et
  ne peut pas revendiquer ce test.
- Date de gel : 9 décembre 2026. L'historique public de GitHub fait foi ; un dépôt
  Zenodo de ce commit (DOI) est recommandé pour un horodatage indépendant.

## 2. Données du test

- Date d'évaluation : pas avant le 1er janvier 2028 (au moins un an de littérature).
- Corpus : articles parus après le 9 décembre 2026, récoltés et extraits par la même
  chaîne que la base (`data/heo_corpus.jsonl` → extraction → `tools/clean_database.py`),
  domaines attribués par `tools/label_domains.py` **sans** regarder la liste figée
  pendant la relecture (relecture faite avant de croiser avec la liste).
- Un **succès** est un couple (système, domaine) de la liste figée publié pour la
  première fois dans ce domaine après la date de gel.

## 3. Références au hasard, fixées d'avance

Pour chaque domaine et chaque type de liste, l'espace de tirage est celui où la liste a
été choisie, avec les mêmes filtres de famille mais **sans** le classement du modèle :

- nouveaux systèmes : candidats de `data/heo_candidats.csv` non publiés au gel, dans le
  domaine d'applicabilité, famille p ≥ 0,8 ;
- ajouts et substitutions : enfants des systèmes parents du domaine, non publiés au gel,
  même famille que le parent, p ≥ 0,8, dans le domaine d'applicabilité.

`tools/blind_test.py --pools` régénère ces espaces depuis le commit gelé.

## 4. Statistique et critère

- Statistique : nombre de couples (système, domaine) **distincts** de la liste figée qui
  sont des succès, tous domaines et listes confondus (un système présent dans les deux
  listes d'un domaine compte une fois).
- Référence : 10 000 jeux de listes tirées au hasard, de même taille dans chaque espace
  (graine 0), comptés de la même façon ; valeur p unilatérale = part des tirages ayant au moins autant de succès.
- **Succès du test** si p < 0,05. Les taux de succès par domaine sont rapportés quel que
  soit le résultat, ainsi que le nombre de couples nouveaux dans chaque espace (la
  puissance du test en dépend).
- Si moins de 5 couples nouveaux tombent dans l'ensemble des espaces, le test est
  déclaré **non concluant** et reporté d'un an, sans changement de la liste.
