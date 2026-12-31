# Fiche modèle — heo-platform, gel du 9 décembre 2026

## Deux modèles

| | classifieur de famille | modèle de domaine d'application |
|---|---|---|
| question | quelle famille structurale pour cette composition cationique ? | des systèmes semblables ont-ils été publiés comme utiles dans ce domaine ? |
| unité | échantillon publié (805 étiquetés) | système cationique (535) |
| entrée | 134 descripteurs (`src/features.py`) | les mêmes, moyennés sur les échantillons du système |
| algorithme | arbres boostés (HistGradientBoosting, 250 itérations, 15 feuilles, pondération équilibrée), calibration par température | idem, un modèle binaire par domaine, sans calibration |
| sortie | probabilité calibrée de 6 familles | score de classement par domaine (non calibré) |

## Performances (intervalles à 95 %, bootstrap sur groupes système + publication)

- Famille : exactitude 92,4 % [87,2-95,1] ; meilleur que le système publié le plus proche
  et que la présence des cations ; pas distinguable de 9 descripteurs classiques ni d'une
  logistique (`QC/training_report.txt`, protocole 2).
- **Famille, test externe** (98 compositions absentes de la base, `QC/external_test.txt`) : 78,6 %
  [68,2-88,7]. Fluorine 0,56, pyrochlore 0,50 ; les quatre autres familles : 54 sur 55. Pour
  fluorine et pyrochlore, lire aussi la règle des rayons (`QC/radius_rule_test.txt`).
  Six étiquettes « pyrochlore » de la base sont fausses (`QC/relecture_pyrochlores.csv`) ; corrigées,
  elles portent ce score à 87,8 % [80,6-93,9], dans un modèle non publié.
- Domaine, validation croisée (`QC/domain_model.txt`, protocole 3) : critère atteint pour
  batteries, barrières thermiques, diélectriques, photocatalyse, SOFC/PCFC (de justesse) ;
  non atteint pour électrocatalyse de l'oxygène, magnétisme, catalyse thermique,
  supercondensateurs, autre électrocatalyse, autres usages.
- Test rétrospectif corrigé A1, voir [le protocole](protocoles/08_correction.md).
  Précision moyenne macro des arbres 0,289 [0,258 à 0,371], de la logistique 0,345
  et du voisin positif 0,181. Ces valeurs remplacent le score historique de 0,407.

## Usage prévu

Orienter le choix de compositions à synthétiser : familles probables, domaines où des
systèmes semblables ont trouvé un usage, éléments qui rapprochent un système de ceux
publiés dans un domaine. Les candidats de `data/candidats_domaines.csv` sont des
hypothèses à tester.

## Usages hors champ

- Prédire une performance (activité, capacité, conductivité, aimantation) : aucun des deux
  modèles n'en a appris.
- Conclure qu'un domaine absent est inutile : il peut n'avoir jamais été essayé.
- Domaines sans liste (magnétisme, électrocatalyse de l'oxygène, catalyse thermique…) :
  le modèle n'y a pas fait ses preuves.
- Compositions hors du domaine d'applicabilité, ou à moins de 5 cations.

## Biais connus

- La base reflète ce que la communauté publie : domaines à la mode, familles faciles à
  synthétiser, sur-représentation des spinelles et des pérovskites.
- 36 % des lignes sont extraites du seul titre ; erreurs de domaine estimées à 12,5 %
  avant le réétiquetage (audit, protocole 1).
- Valences fixées par une table, pas mesurées.

## Reproductibilité

Chaque rapport `QC/*.txt` est régénéré et comparé en CI (`--check`). Versions figées :
scikit-learn 1.9.1, numpy 2.5.3. Protocoles écrits avant calcul dans `docs/protocoles/`.
Test aveugle prévu en 2028 (protocole 7, `tools/blind_test.py`).
