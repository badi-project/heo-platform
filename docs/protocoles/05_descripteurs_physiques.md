# Protocole 5 — descripteurs physiques par domaine

Écrit le 9 décembre 2026, après les résultats de l'étape 4 et avant tout calcul de
cette étape.

## 1. Question

Des descripteurs de structure électronique, choisis pour leur lien physique connu avec
un domaine, améliorent-ils le test de découverte rétrospectif de l'étape 4 ? À l'étape 4,
le modèle ne se distingue pas d'une simple présence des cations : un descripteur
physique utile devrait creuser cet écart, surtout là où le modèle échoue (magnétisme).

## 2. Descripteurs, fixés d'avance (11)

Calculés pour chaque cation à partir de `data/reference/element_properties.json`
(numéro atomique, groupe, période, valence par défaut `ox`), puis moyennés selon les
fractions cationiques. Aucune valeur numérique nouvelle n'est introduite, sauf
l'électronégativité de Mulliken de l'oxygène (énergie d'ionisation 13,618 eV, affinité
électronique 1,461 eV, NIST).

| nom | définition | domaine visé, raison |
|---|---|---|
| `d_count_mean`, `d_count_std` | électrons d : groupe − valence pour les métaux de transition (groupes 3 à 12, hors lanthanides) ; 0 sinon | magnétisme, électrocatalyse (remplissage d, Suntivich 2011) |
| `unpaired_mean`, `unpaired_std` | électrons non appariés : 3d haut spin ; 4d et 5d bas spin octaédrique ; 4f règle de Hund, f = Z − 54 − valence | magnétisme |
| `spin_moment_mean` | moyenne de √(n(n+2)), moment de spin seul | magnétisme |
| `frac_magnetic` | fraction de cations ayant au moins un électron non apparié | magnétisme (chemins de super-échange) |
| `frac_d0` | métaux de transition d⁰ (Ti⁴⁺, Nb⁵⁺, W⁶⁺, Sc³⁺, Y³⁺…) | photocatalyse (classe d⁰ d'Inoue) |
| `frac_d10` | cations d¹⁰ : groupes 11-12, et p à partir de la période 4 avec valence = groupe − 10 | photocatalyse (classe d¹⁰) |
| `frac_lone_pair` | cations ns² : bloc p avec valence = groupe − 12 (Bi³⁺, Pb²⁺) | photocatalyse dans le visible (BiVO₄) |
| `frac_f_open` | lanthanides à couche 4f partiellement remplie | magnétisme, luminescence |
| `chi_compound` | électronégativité de Butler et Ginley (1978) : moyenne géométrique des électronégativités de Mulliken, (EI + AE)/2, de tous les atomes, oxygène compris (valence/2 par cation) | position des bords de bande : photocatalyse, électrocatalyse |

Conventions assumées : la valence par défaut est celle de la table (pas d'équilibre de
charge), Pd²⁺ est traité en octaédrique bas spin, et le moment des lanthanides est le
moment de spin seul.

## 3. Test

- Même test que l'étape 4 (entraînement ≤ 2024, test A sur les systèmes 2025+, mêmes 8
  domaines, mêmes tirages bootstrap), avec un seul changement : les arbres boostés
  reçoivent les 134 descripteurs **plus** les 11 descripteurs physiques.
- Comparaison appariée : PR-AUC macro du modèle augmenté − PR-AUC macro du modèle de
  l'étape 4, sur les mêmes tirages.

## 4. Critère, fixé d'avance

- Les descripteurs sont **conservés** si cette différence a un intervalle à 95 %
  excluant zéro. Sinon ils sont **écartés** du modèle de domaine, et le résultat est
  rapporté tel quel.
- Rapporté quel que soit le sens : la différence par domaine, en particulier magnétisme
  et photocatalyse, et la différence contre la logistique sur la présence des cations.
- Aucun sous-ensemble des 11 descripteurs n'est essayé après coup pour franchir le seuil.

Script : `tools/physical_descriptors.py`, rapport `QC/physical_descriptors.txt`,
mode `--check`.
