# Fiche de données — `data/heo_database.csv`, gel du 9 décembre 2026

## Contenu

- 1 043 échantillons d'oxydes à haute entropie publiés, 860 DOI, 535 systèmes cationiques,
  54 cations, articles de 2015 à 2027 (deux articles en ligne avant leur numéro).
- Par ligne : DOI, titre, revue, année, formule telle qu'écrite, fractions cationiques,
  famille structurale (`proto`), phase, domaine d'application (`domain`, 14 classes),
  phrase source (`evidence`) et provenance des fractions.

## Collecte

- Notices récoltées dans EuropePMC, Crossref et arXiv (`data/heo_corpus.jsonl`, 2 189
  notices), extraction automatique (`data/heo_extracted.jsonl`), curation scriptée
  (`tools/clean_database.py`) à partir de la base brute v1.0, jamais modifiée.
- Niveau de source : 670 lignes extraites du résumé, 373 du titre seul.

## Qualité, mesurée

- Audit d'un tirage aléatoire de 318 lignes (protocole 1, `QC/audit_etiquettes.txt`) :
  familles fausses 1,3 % [0,4-4,7], inutilisables 4,7 % [2,3-9,3] ; domaines faux 12,5 %
  [5,9-24,7] avant réétiquetage. 22 pyrochlores sur 38 invérifiables (pyrochlore ou
  fluorine défectueuse).
- Réétiquetage des domaines (protocole 3) : 742 lignes par règle concordante, 301 relues
  avec justification (`QC/domaines_relus.csv`) ; accord avec l'audit 229/246.
- Doublons préprint / revue fusionnés.

## Limites

- Une ligne dit qu'un usage a été publié, pas qu'il est performant.
- Les échantillons non publiés, les résultats négatifs et la littérature non anglophone
  sont absents.
- Certaines formules décrivent une série ; seule la première variante est lue.

## Licence

Données CC BY 4.0 ; seules les métadonnées bibliographiques et les valeurs extraites
sont redistribuées.
