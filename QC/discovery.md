# Criblage expérimental des fluorites et des spinelles

Rapport produit par `python tools/discover.py`. [Méthode et limites](../docs/DECOUVERTE.md).

## Transfert du gap optique

35 points de 5 publications. Chaque test retire un DOI et tous ses systèmes cationiques.
Erreur absolue moyenne par étude puis moyenne des études, en eV.

| Estimateur | Erreur |
|---|---:|
| Régression à noyau | 0.347 |
| Moyenne | 0.411 |
| Plus proche voisin | 0.351 |
| Présence de Pr ou Tb | 0.281 |

Le modèle de dose reste exploratoire. Le repère Pr/Tb obtient ici la plus faible erreur moyenne.
Sens du changement retrouvé pour 86/119 contrastes non nuls (2 égalités mesurées).
Les paires partagent des échantillons et les très petits écarts peuvent être du bruit.

### Budget de trois essais

Plus petit gap mesuré parmi trois choix, sur les seules séries de plus de trois points. Les égalités sont moyennées sur tous les tirages. Une valeur basse est favorable ici uniquement.

| DOI | Noyau | Moyenne | Voisin | Pr/Tb | Hasard | Minimum possible |
|---|---:|---:|---:|---:|---:|---:|
| 10.1002/aenm.202204337 | 2.140 | 2.094 | 2.200 | 2.091 | 2.094 | 2.050 |
| 10.3390/gels11020117 | 1.870 | 1.913 | 1.870 | 1.888 | 1.913 | 1.870 |
| 10.3390/molecules31040598 | 2.630 | 2.635 | 2.635 | 2.635 | 2.635 | 2.630 |

### Teneur en Pr dans une matrice déjà mesurée

- 10.3390/gels11020117 — erreur moyenne 0.097 eV sur 5 points intérieurs retirés un à un.
- 10.3390/molecules31040598 — erreur moyenne 0.005 eV sur 2 points intérieurs retirés un à un.

## Hypothèses à comparer aux parents

375 substitutions, 17 déjà mesurées dans le corpus, 0 écartées par le filtre structural et 0 par la distance optique. 358 essais admissibles avant diversification.
Cible de travail 2.10 eV. Le portefeuille retient au plus dix variantes avec Ce ou Zr à moins de 0,30 eV de la cible. Les bornes indiquent la sensibilité du gap au retrait de chaque étude. Elles ne couvrent pas toutes les erreurs possibles.

| ID | Parent | Remplacement en % des cations | Gap calculé (eV) | Bornes (eV) | Δ calculé (eV) | Système repéré¹ |
|---|---|---|---:|---|---:|---|
| F01 | HEO-0 | Ce → Pr (20 %) | 2.10 | 2.05 à 2.35 | -0.98 | inconnu |
| F02 | KIT-CeLaSmYZr-700-air | Zr → Pr (5 %) | 2.10 | 2.06 à 2.20 | -0.99 | oui |
| F03 | HEO-0 | Y → Pr (5 %) | 2.06 | 2.03 à 2.39 | -1.03 | oui |
| F04 | HEO-0 | Sm → Pr (20 %) | 2.11 | 2.07 à 2.36 | -0.97 | inconnu |
| F05 | KIT-CeLaSmYZr-700-air | Zr → Tb (15 %) | 2.27 | 2.25 à 2.66 | -0.83 | oui |
| F06 | Pr20 | Eu → La (15 %) | 2.30 | 2.12 à 2.35 | -0.29 | inconnu |
| F07 | Pr20 | Eu → Gd (20 %) | 2.19 | 2.03 à 2.41 | -0.40 | inconnu |
| F08 | Pr20 | Eu → Y (15 %) | 2.25 | 2.05 à 2.38 | -0.34 | inconnu |
| F09 | Pr20 | Eu → Tb (10 %) | 2.33 | 2.22 à 2.56 | -0.26 | inconnu |
| F10 | HEO-0 | Gd → Tb (15 %) | 2.36 | 2.33 à 2.72 | -0.72 | inconnu |

¹ Mêmes éléments dans la base structurale ou la grille KIT, indépendamment des proportions. Aucune revendication de nouveauté, de monophasage ou de gain photocatalytique.

Les variantes [Tb, Ho et Lu du pilote](../data/properties/pilot.csv) sont séparées. Le modèle optique s’abstient pour ces substitutions.

## Noyaux magnétiques à 300 K

| Référence | Ms (emu/g) | Hc (Oe) | Famille estimée |
|---|---:|---:|---|
| RFS-Fe | 63 | 56 | spinel |
| RFS-Mg | 57 | 20 | spinel |

Les deux références présentent un compromis entre aimantation et coercivité. Les pertes, la perméabilité et la réponse en fréquence restent à mesurer. Aucune régression magnétique à ce stade.

La [série proposée](../data/properties/magnesium.csv) remplace progressivement Fe par Mg. Les trois lots intermédiaires ne portent aucune valeur magnétique imputée.
