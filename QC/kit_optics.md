# Gaps optiques selon le traitement thermique

[Kumbhakar et al.](https://doi.org/10.1002/aenm.202204337) · [Données](../data/properties/kit2023.csv) · [Méthode](../docs/KIT.md)

Un système retiré à la fois avec ses huit mesures. Les 35 quaternaires participent à l’apprentissage.
Les erreurs absolues moyennes et les demi-largeurs sont en eV. La couverture est observée sur les systèmes retirés.

| Test | Ridge | Pr ou Tb | Voisin | Moyenne | Rayon moyen | Couverture |
|---|---:|---:|---:|---:|---:|---:|
| Tous | 0.239 | 0.248 | 0.237 | 0.312 | 0.467 | 89.5% |
| ≥ 5 cations | 0.211 | 0.221 | 0.204 | 0.259 | 0.469 | 91.4% |
| air_700 | 0.107 | 0.072 | 0.082 | 0.158 | 0.285 | 89.7% |
| Ar_700 | 0.229 | 0.316 | 0.259 | 0.293 | 0.430 | 89.7% |
| H2Ar_700 | 0.349 | 0.384 | 0.342 | 0.354 | 0.685 | 93.1% |
| return_air_700 | 0.114 | 0.081 | 0.102 | 0.165 | 0.241 | 89.7% |
| air_900 | 0.099 | 0.075 | 0.113 | 0.158 | 0.253 | 93.1% |
| Ar_900 | 0.161 | 0.204 | 0.157 | 0.205 | 0.391 | 86.2% |
| H2Ar_900 | 0.336 | 0.376 | 0.306 | 0.391 | 0.704 | 96.6% |
| return_air_900 | 0.297 | 0.262 | 0.270 | 0.350 | 0.763 | 93.1% |

## Transfert à un cation absent des données d’apprentissage

Chaque ligne exclut toutes les compositions contenant ce cation. Les tests se recoupent.
Les erreurs portent sur les systèmes à cinq cations ou plus, toutes conditions réunies.

| Cation | Systèmes testés | Ridge | Pr ou Tb | Voisin | Moyenne |
|---|---:|---:|---:|---:|---:|
| Ce | 22 | 0.285 | 0.268 | 0.300 | 0.273 |
| La | 22 | 0.205 | 0.234 | 0.199 | 0.263 |
| Pr | 22 | 0.358 | 0.224 | 0.404 | 0.388 |
| Sm | 22 | 0.206 | 0.242 | 0.203 | 0.272 |
| Tb | 22 | 0.330 | 0.239 | 0.382 | 0.369 |
| Y | 22 | 0.197 | 0.228 | 0.182 | 0.255 |
| Zr | 22 | 0.254 | 0.256 | 0.254 | 0.280 |

## Écarts observés à composition nominale fixe

Les écarts après retour à l’air comparent le dernier au premier traitement. Le seuil de 0,20 eV est descriptif.

- À 700 °C, amplitude médiane sur les quatre étapes de 1.11 eV. Écart absolu au retour supérieur à 0,20 eV pour 0/29 systèmes.
- À 900 °C, amplitude médiane sur les quatre étapes de 1.28 eV. Écart absolu au retour supérieur à 0,20 eV pour 7/29 systèmes.

## Comparaisons avec le parent Ce-La-Pr-Sm-Y

Air initial, 700 °C. Le changement de phase peut expliquer une partie des différences.

| Retrait | Ajout | Système | Phase initiale | Gap (eV) | Δ (eV) |
|---|---|---|---|---:|---:|
| La | Tb | Ce-Pr-Sm-Tb-Y | Fm-3m | 2.05 | +0.06 |
| Y | Zr | Ce-La-Pr-Sm-Zr | Fm-3m | 2.06 | +0.07 |
| Sm | Tb | Ce-La-Pr-Tb-Y | Fm-3m | 2.06 | +0.07 |
| Y | Tb | Ce-La-Pr-Sm-Tb | Fm-3m | 2.08 | +0.09 |
| — | Tb | Ce-La-Pr-Sm-Tb-Y | Fm-3m | 2.09 | +0.10 |
| Ce | Tb | La-Pr-Sm-Tb-Y | Fm-3m | 2.11 | +0.12 |
| Pr | Tb | Ce-La-Sm-Tb-Y | Fm-3m | 2.13 | +0.14 |
| Ce | Zr | La-Pr-Sm-Y-Zr | Fm-3m | 2.14 | +0.15 |
| — | Zr | Ce-La-Pr-Sm-Y-Zr | Fm-3m | 2.18 | +0.19 |
| Sm | Zr | Ce-La-Pr-Y-Zr | Fm-3m | 2.20 | +0.21 |
| La | Zr | Ce-Pr-Sm-Y-Zr | multi | 2.21 | +0.22 |
| Pr | Zr | Ce-La-Sm-Y-Zr | Fm-3m | 3.36 | +1.37 |

Les résultats décrivent une publication et son protocole. Ils ne mesurent ni transfert entre laboratoires, ni activité photocatalytique.
