# Protocole 13 — relecture à la source des 38 pyrochlores

Écrit le 31 décembre 2026, avant d'ouvrir un seul des articles concernés.

## Pourquoi

Le protocole 1 a jugé les étiquettes sur le titre et une phrase. Sur 38 lignes « pyrochlore »,
22 sont restées invérifiables. On remonte maintenant à l'article.

## Lignes relues

- Les 38 lignes « pyrochlore » de la base avant l'audit (`QC/audit_etiquettes.csv`), y compris
  celles déjà jugées correctes ou écartées.
- Par symétrie, les lignes « fluorite » de formule A2B2O7 ou RE3BO7 : ne relire que les
  pyrochlores déplacerait la frontière dans un seul sens.

## Niveaux de preuve

- **A** : l'article lui-même dit la structure de cette composition (texte, résumé, titre).
- **B** : un autre article dit la structure de la même composition, mêmes cations et mêmes
  fractions, à l'état d'équilibre comparable (poudre ou céramique frittée).
- **C** : aucune source ne la dit. Le rapport des rayons n'est **jamais** une preuve : l'utiliser
  ici rendrait circulaire le test de la règle (protocole 12).

Un texte de moteur de recherche ne suffit pas : la phrase doit venir de la page de l'article, de
son résumé ou d'un autre article identifié. Le lien et la lecture (texte intégral ou résumé)
sont notés ligne par ligne.

## Verdicts

- `pyrochlore`, `fluorite` (fluorine défectueuse, sans ordre à longue distance), `multiphase`
  (deux phases ou plus dans l'échantillon principal), `autre` (weberite, monoclinique...),
  `inverifiable` (niveau C, ou sources du niveau B en contradiction).
- Un pyrochlore exige que l'article le nomme ou montre les raies de surstructure (111, 311, 331)
  ou l'ordre par Raman ou TEM. « A2B2O7 » seul ne suffit pas.
- En cas de contradiction entre A et B, A l'emporte, et la contradiction est notée.

## Effet sur le modèle

La base et le modèle publiés sont gelés (protocole 7) : un modèle réentraîné est un autre modèle.
Trois entraînements, même code, mêmes réglages :

- **M0** : étiquettes actuelles ;
- **M1** (principal) : verdicts A et B appliqués, invérifiables conservés ;
- **M2** : comme M1, invérifiables retirés de l'apprentissage.

Jugement sur les trois jeux externes (161 compositions, systèmes absents de la base). Leurs
erreurs ont déjà été vues, mais aucune étiquette de la base n'est choisie d'après eux.

1. **M1 contre M0**, fluorines et pyrochlores externes : gain d'exactitude, intervalle apparié à
   95 % (bootstrap par article) excluant zéro.
2. Autres familles externes : perte d'au plus un point.

M1 n'est proposé comme prochain modèle que si les deux sont atteints. Si le gain est nul,
l'hypothèse « ces étiquettes sont la racine du problème » est fausse, et c'est écrit ainsi.
