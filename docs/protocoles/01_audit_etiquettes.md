# Protocole 1 — audit des étiquettes de famille et de domaine

Écrit le 9 décembre 2026, avant tout calcul de l'audit. Toute règle modifiée après la
lecture des résultats est ajoutée en fin de fichier comme amendement daté, et le
rapport (`QC/audit_etiquettes.txt`) le signale.

## 1. Pourquoi

Les étiquettes `proto` (famille structurale) et `app` (domaine d'application) de
`data/heo_database.csv` ont été produites par un modèle de langue lisant un résumé
(65 % des lignes) ou un titre seul (35 %). Les deux audits manuels existants
(`QC/audit_stoechiometrie*.csv`) portent sur la stœchiométrie, pas sur ces étiquettes.
Une exploration préalable (8 décembre 2026, sans correction) a montré au moins trois
défauts : un placeholder de site non résolu (`(Mg0.2Co0.2Ni0.2Cu0.2Zn0.2)B2O4`), un
fluorure (`KCoMnNiMgZnF₃`), un mélange rocksalt + spinelle étiqueté rocksalt.

## 2. Contrôles automatiques (toute la base)

`tools/audit_labels.py` signale, sur chaque ligne étiquetée :

- **A1 non-oxyde** : la formule contient un anion autre que O (F, Cl, S, N, Se, P, H en
  hydroxyde/oxyhydroxyde) en proportion stœchiométrique, ou un composé non oxyde
  (sulfure, fluorure, nitrure, MOF) est le matériau principal ;
- **A2 placeholder non résolu** : un symbole de la formule qui n'est pas un élément
  réel, ou une lettre de site (A, B, M, Me, RE, TM) écrite comme un élément ;
- **A3 multiphasé** : `phase = multi` avec une famille attribuée ;
- **A4 famille non attestée** : ni le titre, ni la phrase source, ni la formule ne
  nomment la famille attribuée ou un synonyme (liste de mots fixée dans le script) ;
- **A5 famille contredite** : le titre ou la phrase source nomme une autre famille et
  pas celle attribuée.

## 3. Relecture manuelle

- **Tirage** : graine 20261209, 25 lignes tirées au hasard par famille (toutes si moins
  de 25), plus 60 lignes par tirage stratifié sur les domaines pour l'étiquette `app`.
- **Plus** : toutes les lignes signalées par A1 à A5.
- **Source de vérité** : titre, phrase source (`evidence`), formule écrite, et le résumé
  public (Crossref ou Europe PMC) quand ces trois éléments ne suffisent pas.
- **Verdicts** : `correct`, `faux` (étiquette contredite par la source), `non_oxyde`,
  `multiphase`, `invérifiable` (la source disponible ne dit pas la famille). Chaque
  verdict porte une phrase de justification.
- **Relecteur** : Claude (modèle de langue), décision par décision, traçable dans
  `QC/audit_etiquettes.csv`. Un second relecteur humain relit 20 lignes tirées au
  hasard dans l'audit, sans voir les verdicts ; l'accord est rapporté.

## 4. Critères, fixés d'avance

- Taux d'erreur de famille estimé sur le tirage aléatoire, repondéré par la taille des
  familles, avec intervalle de Wilson à 95 %. `invérifiable` est compté à part, pas
  comme correct.
- Si la borne haute dépasse **5 %**, l'audit est étendu à toute la strate la plus
  touchée (famille ou `tier`) avant correction.
- Règles de correction, appliquées dans `tools/clean_database.py` (la base reste une
  sortie de la chaîne) :
  - `non_oxyde` → ligne écartée ;
  - placeholder non résolu → ligne écartée ;
  - `multiphase` → famille mise à `unk` (la composition reste dans la base, pas dans
    l'entraînement du classifieur), sauf si la source désigne une phase majoritaire ;
  - `faux` → étiquette corrigée selon la source, avec la raison ;
  - `invérifiable` → étiquette conservée et comptée dans le rapport.
- Après correction : réentraînement, comparaison avant / après de l'exactitude et de la
  F1 macro en validation groupée, rapportée **quel que soit le sens** de l'écart.
- Réussite de l'étape : rapport régénéré, tous les contrôles `--check` et la suite de
  tests verts, parité Python / JavaScript intacte.

## Amendements

Ajoutés pendant la relecture, avant toute correction de la base et tout réentraînement.

- **A1 (9 décembre 2026) — seuil des non-oxydes.** Une substitution anionique d'au plus
  10 % des sites d'oxygène (Na₀.₈₅…O₁.₉F₀.₁) est un oxyde dopé, conservé. Au-delà
  (Li₀.₅…Al₂O₃.₅F₀.₅, 12,5 %) ou pour un fluorure, la ligne est `non_oxyde`. Le
  dopage par un non-métal (S, P) en surface ou en faible quantité reste un oxyde.
- **A2 (9 décembre 2026) — attestation par la formule.** Quand ni le titre ni la phrase
  source ne nomment la famille, la formule suffit dans quatre cas sans ambiguïté
  pratique : M₃O₄ → spinelle, MO → rocksalt, MO₂ au cérium ou au zirconium → fluorine,
  ABO₃ → pérovskite (sauf si la source dit hexagonal). Une formule A₂B₂O₇ ou RE₃BO₇
  ne départage pas pyrochlore et fluorine défectueuse : la ligne est `invérifiable`.
  Les cuprates et pérovskites de Ruddlesden-Popper restent dans `layered`, comme le
  fait déjà la base.
- **A3 (9 décembre 2026) — doublons entre versions.** Préprint et article publié (arXiv,
  Research Square, SSRN, ChemRxiv), ou même article en deux langues, comptent une seule
  fois. Règle automatique dans `tools/clean_database.py` : même titre et même formule
  normalisés → une ligne, en préférant un DOI de revue, puis un DOI de préprint, puis
  l'absence de DOI. Les doublons que la règle ne voit pas (traduction) sont marqués
  `doublon` dans l'audit et écartés.
- **A4 (9 décembre 2026) — extension.** La borne haute du taux d'étiquettes
  inutilisables (faux, non-oxyde, multiphasé, placeholder) dépasse 5 %. Les strates
  `layered` (2 faux sur 25) et `pyrochlore` (17 invérifiables sur 25) sont relues en
  entier, conformément à la section 4.
