# heo-platform — conception assistée d'oxydes à haute entropie

[![CI](https://github.com/badi-project/heo-platform/actions/workflows/ci.yml/badge.svg)](https://github.com/badi-project/heo-platform/actions/workflows/ci.yml)

Un **oxyde à haute entropie** (HEO) mélange au moins cinq métaux dans un même cristal. Les
combinaisons se comptent par centaines de milliers, et la structure obtenue décide en grande partie
des usages possibles. Ce projet aide à choisir **lesquelles valent la peine d'être synthétisées**.

On saisit une formule, par exemple `(FeCoNiCrMn)3O4`. La page répond avec :

- la **famille structurale** probable (spinelle, pérovskite, rocksalt, fluorine, pyrochlore,
  lamellaire), sa probabilité, et un avertissement si la composition sort du domaine connu ;
- la **maille** et la **densité** attendues, avec leur incertitude ;
- le **diffractogramme** simulé, à comparer directement à une mesure de laboratoire ;
- les compositions publiées les plus proches.

Tout tient dans un fichier, [`app/heo_designer.html`](app/heo_designer.html), qui fonctionne sans
installation ni connexion.

## Comment ça marche

1. **Une base de données** : 1 043 échantillons de 859 publications, dont la composition est relue dans
   la formule écrite par les auteurs.
2. **Un modèle** : 134 descripteurs de la composition (rayons, charges, électronégativités...)
   entraînent des arbres de décision à reconnaître la famille.
3. **De la physique** : la maille vient des rayons de Shannon ou d'un potentiel atomique (CHGNet), et
   une règle publiée sur les rayons donne un second avis entre fluorine et pyrochlore.
4. **Un criblage** : 740 853 compositions examinées, pour proposer des essais.
5. **Des contrôles** : les critères de réussite sont écrits avant chaque calcul, dans
   [`docs/protocoles/`](docs/protocoles), et les échecs sont publiés comme les succès.

## Ce que ça vaut vraiment

| Question | Réponse mesurée |
|---|---|
| Quelle famille, pour une composition jamais vue ? | juste **78,6 %** du temps sur 98 compositions publiées [68,2-88,7] ; 92,4 % en validation interne |
| Où se trompe-t-il ? | surtout entre fluorine et pyrochlore ; 54 réponses justes sur 55 pour les autres familles |
| La maille prédite est-elle bonne ? | écart moyen de 0,54 % sur 72 oxydes (Y,Sm,La,Ce,Pr)Oₓ mesurés |
| Sait-il lire une vraie mesure de DRX ? | fluorine reconnue sur ces 72 oxydes ; maille affinée à 0,16 % près (0,10 % visé, non atteint) |
| Prédit-il une activité catalytique ? | **non**, et il ne prétend pas le faire |

## Nouveautés (décembre 2026)

- **Premier test sur des compositions jamais vues.** Il ramène le score de 92,4 à 78,6 %, et montre où
  le modèle se trompe ([protocole 11](docs/protocoles/11_test_externe.md)).
- **Pyrochlores relus à la source.** Sept des 22 étiquettes douteuses étaient des fluorines. Corrigées,
  elles portent le score à **87,8 %** dans un modèle réentraîné, pas encore publié : la version en ligne
  reste gelée pour un [test aveugle en 2028](docs/protocoles/07_test_aveugle.md)
  ([protocole 13](docs/protocoles/13_relecture_pyrochlores.md)).
- **Règle des rayons** affichée en second avis entre fluorine et pyrochlore
  ([protocole 12](docs/protocoles/12_regle_rayons.md)).
- **Vrais diffractogrammes** : 35 mesures d'oxydes simples et 72 d'oxydes à haute entropie. Les pics
  larges, le décalage de hauteur et les longueurs d'onde de synchrotron sont maintenant pris en charge
  ([protocole 9](docs/protocoles/09_drx_reelle.md), [protocole 10](docs/protocoles/10_heo_mesures.md)).
- **Page lisible sur téléphone.**

À savoir : les étiquettes ajoutées ou relues l'ont été par un modèle de langue, souvent sur le seul
résumé des articles. Elles attendent la validation d'un chimiste. Le détail est dans le
[journal des modifications](CHANGELOG.md) et les [limites](#limites-à-lire-avant-usage).

## Choisir les prochains essais

- [Comparer les substitutions et les traitements hors ligne](app/kit_optics.html) · [512 mesures de gap](docs/KIT.md) · [validation par système](QC/kit_optics.md)
- [Filtrer les données micro-ondes par fréquence, épaisseur et température](docs/MICROONDES.md)

- [Résultats et dix compositions proposées](QC/discovery.md) · [fractions, références et sensibilité](data/properties/candidates.csv)
- [Méthode et sources](docs/DECOUVERTE.md) · [proposition pour un laboratoire](docs/ESSAIS.md)
- [Correction du test temporel et du comptage prospectif](docs/protocoles/08_correction.md)

Sur 35 mesures de cinq publications, le modèle de gap optique atteint 0,347 eV
d’erreur absolue moyenne par étude, contre 0,281 eV pour la règle Pr/Tb.
Le classement des substitutions sert à construire des expériences. Une amélioration
de l’activité photocatalytique ou des pertes magnétiques reste à démontrer.

```sh
python -m pip install -r requirements.txt
python tools/discover.py --check
python tools/discover.py --target 2.1 --out essai_01
```

## Résultats détaillés (v1.2)

| Sortie | Statut | Performance mesurée |
|---|---|---|
| Famille structurale (6 classes) | opérationnel | exactitude 92,4 % [IC 95 % 87,2-95,1], F1 macro 0,866 [0,757-0,906] (validation groupée par système et publication, étiquettes auditées) |
| — sur des systèmes publiés après l'entraînement | opérationnel | 88,7 % [82,8-93,8] sur 186 systèmes inédits de 2025-2027 (présence des cations seule : 72,0 %) |
| — sur des familles chimiques entières retirées | opérationnel | 90,8 % [86,5-94,4] (système publié le plus proche : 55,9 %) |
| — **sur 98 compositions publiées, absentes de la base** (test externe) | à lire en premier | **78,6 % [68,2-88,7]** ; 54 / 55 hors fluorine et pyrochlore, 23 / 43 pour ces deux familles |
| Fluorine ou pyrochlore, règle des rayons | second avis affiché | 77 / 84 sur des compositions jamais vues, quand elle s'applique (modèle : 47 / 84) ; critères d'intégration non tous atteints |
| Pérovskite ou non | opérationnel | 98,9 % (règle de Goldschmidt optimisée sur la base : 95,0 %) |
| Calibration des probabilités | opérationnel | erreur 0,055 → 0,028 (température ajustée sur d'autres systèmes) |
| Paramètre de maille des spinelles (CHGNet) | opérationnel, ± 0,5 % | 0,35 % sur 13 spinelles HEO de maille mesurée ; échantillon interne +0,24 % |
| Paramètre de maille, autres familles (rayons de Shannon par valence et coordinence) | opérationnel, ± 0,2 à 1,2 % selon la famille | 0,53 % sur 63 HEO mesurés des cinq familles (modèle précédent : 1,99 %) ; rocksalt 1,18 %, **critère de 1 % non atteint** |
| Rocksalt ou spinelle, cation inconnu du modèle | complément, hors domaine | 78,6 % → 81,8 % avec l'enthalpie d'oxydation calculée ; aucun gain dans le domaine |
| Monophasage des rocksalt (Sivak et al.) | démonstration, 8 systèmes | 7 / 8 en un-contre-tous |
| Énergie de lacune d'oxygène | descripteur validé, activité non prédite | suit la réductibilité mesurée de 9 oxydes binaires (corrélation de rang 0,93) ; §12 du rapport |
| Choix des prochaines synthèses | opérationnel | 43 % de synthèses en moins que le hasard [IC 30-53 %] (banc rétrospectif, critère 25 %) ; 3 propositions à la frontière rocksalt / spinelle |
| Diffractogramme simulé | opérationnel | positions et intensités validées contre `pymatgen` |
| Domaine d'applicabilité | opérationnel | seuil au 95ᵉ centile des distances d'entraînement |
| Monophasé / multiphasé | peu fiable | 391 monophases contre 47 multiphases et 605 cas inconnus (biais de publication) |
| Propriétés catalytiques | non implémenté, délibérément | le petit échantillon hétérogène ne justifie pas de prédiction (corrélation intraclasse 0,00) — §6 et §12 du rapport |

La confusion dominante reste **rocksalt ↔ spinelle** (19 rocksalt prédits spinelle,
10 l'inverse) : les mêmes cations 3d donnent l'une ou l'autre structure selon la
température et la pression d'oxygène, information que la composition seule ne porte
pas.

Base curée : **1 043 échantillons**, 859 publications identifiées par DOI, 535 systèmes
cationiques distincts, 54 cations. Criblage : **243 385** compositions dans le domaine
d'applicabilité, dont **243 180** absentes de la base.

![Validation du classifieur](figures/fig4_validation.png)

### Ce que la v1.1 a corrigé

La v1.0 calculait tous les descripteurs sur un mélange équimolaire de l'ensemble de
cations choisi par le modèle de langue d'extraction. Cet ensemble perdait régulièrement
un site cristallographique entier — (Na₀.₂Bi₀.₂Ba₀.₂Sr₀.₂Ca₀.₂)TiO₃ était stocké sans Ti,
38 pérovskites sur 240 n'avaient aucun cation de site B — et certaines entrées « titre
seul » portaient des cations que le titre ne nomme pas.

La v1.1 relit la stœchiométrie dans la formule écrite (`src/formula.py`, miroir
JavaScript vérifié sur les 1 086 formules de la base et des tests) :

- 142 ensembles de cations corrigés, dont 121 où un site oublié est restitué ;
- 59 entrées écartées, chacune avec sa raison (`QC/database_cleaning.txt`) : cations
  non attestés dans le texte source, stœchiométrie illisible pour une structure à
  plusieurs sites, moins de cinq cations dans la formule lisible, rejets manuels ;
- deux audits manuels de la stœchiométrie relue (`QC/audit_stoechiometrie.csv`,
  n = 50 ; `QC/audit_stoechiometrie_2.csv`, n = 60 dont 40 parmi les formules les plus
  difficiles) : 0 erreur résiduelle significative, 3 lectures ambiguës telles
  qu'écrites ;
- la chaîne d'entraînement est dans le dépôt (`tools/train_model.py`) et régénère le
  modèle publié au bit près ;
- les résumés d'éditeurs ont été retirés de `data/heo_corpus.jsonl` (seules leurs
  longueurs restent).

**La stœchiométrie écrite ne « souffle » pas la réponse** : un modèle qui ne voit que
les fractions triées, sans aucune identité chimique, plafonne à 29,1 % ; restreint aux
437 compositions équimolaires (aucun indice de stœchiométrie), le modèle complet garde
92,7 % d'exactitude.

### Audit des étiquettes (décembre 2026)

Les familles et les domaines d'application venaient d'un modèle de langue lisant un
résumé ou un titre, et n'avaient jamais été vérifiés. Un protocole écrit et publié avant
le calcul (`docs/protocoles/01_audit_etiquettes.md`) a fixé les contrôles, le tirage et
les critères ; 318 lignes ont été relues contre le titre, la phrase source et la formule
(`QC/audit_etiquettes.csv`, une justification par ligne ; `QC/audit_etiquettes.txt`).

- Familles, tirage aléatoire de 150 lignes : 1,3 % d'étiquettes fausses [0,4-4,7 %],
  4,7 % inutilisables [2,3-9,3 %] en comptant non-oxydes, multiphasés, placeholders et
  doublons. Strates `layered` et `pyrochlore` relues en entier.
- **Pyrochlore** : 22 lignes sur 38 étaient invérifiables sur le titre et la phrase source. Relues
  à la source (protocole 13), 9 sont confirmées, 7 sont des fluorines, 6 restent ouvertes. La base
  gelée garde ses étiquettes d'origine ; les verdicts sont dans `QC/relecture_pyrochlores.csv`.
- Domaines, tirage stratifié de 48 lignes : **12,5 % faux** [5,9-24,7 %].
- Corrections appliquées par `tools/clean_database.py` : 4 non-oxydes (fluorures,
  oxyhalogénures) et 3 placeholders de site écartés, 13 multiphasés sans famille,
  7 familles et 13 domaines corrigés (dont 5 disilicates de terres rares classés à tort
  lamellaires ou pyrochlores, et un ABO₃ hexagonal), 24 doublons préprint / revue ou
  traduction retirés.
- Effet : exactitude 91,6 → 93,2 %, F1 macro 0,848 → 0,875. Les références montent
  autant (système le plus proche 73,8 → 75,5 %) : le gain vient surtout d'un jeu de test
  moins bruité, pas d'un meilleur modèle.

### Incertitudes et comparaison aux références (protocole 2)

Chaque chiffre du classifieur porte maintenant un intervalle de confiance à 95 %
(bootstrap sur les groupes, `QC/training_report.txt`, §4 ; protocole
`docs/protocoles/02_evaluation_ic.md`). Regrouper aussi les systèmes d'un même article
coûte 0,8 point (93,2 → 92,4 %) ; c'est ce chiffre, le plus prudent, qui est mis en avant.
Quand chaque système ne compte qu'une fois, l'exactitude est de 91,2 %.

Comparé à ses références par bootstrap apparié, le modèle est **meilleur** que le
système publié le plus proche (+17,6 points [+4,9 ; +35,9]) et que la seule présence
des cations (+6,6 [+3,6 ; +10,7]). Il n'est **pas distinguable** d'arbres entraînés sur
9 descripteurs classiques (+1,0 [−0,6 ; +2,6]) ni d'une régression logistique (+2,2
[−0,4 ; +6,6]) : les 134 descripteurs n'apportent pas de gain démontré sur ces
données. Les probabilités au-dessus de 0,8 sont fiables (585 prédictions à 0,977 de
confiance moyenne, 95,9 % justes) ; entre 0,4 et 0,7, la confiance surestime un peu
l'exactitude.

### Domaines d'application : où la communauté a publié un usage (protocole 3)

Chaque entrée porte maintenant un domaine d'application relu (`domain`, 14 classes,
`docs/protocoles/03_modele_domaines.md`) : 742 par règle concordante, 301 relues à la main
avec justification (`QC/domaines_relus.csv`). Pour chaque domaine ayant au moins 20
systèmes publiés, un classifieur dit si un système cationique ressemble à ceux qui y ont
été publiés (`tools/domain_model.py`, rapport `QC/domain_model.txt`, 535 systèmes,
20 plis groupés par système et publication).

Critère fixé d'avance : battre le système publié le plus proche (Jaccard sur les
cations) en PR-AUC, intervalle apparié à 95 % excluant zéro.

| domaine | systèmes | PR-AUC modèle | plus proche | présence cations | critère |
|---|---|---|---|---|---|
| batteries | 88 | 0,62 | 0,44 | 0,48 | **atteint** |
| barrières thermiques | 69 | 0,53 | 0,13 | 0,40 | **atteint** |
| diélectriques | 36 | 0,41 | 0,24 | 0,26 | **atteint** |
| piles SOFC/PCFC | 22 | 0,32 | 0,20 | 0,29 | atteint de justesse (borne basse +0,00003) |
| photocatalyse | 55 | 0,28 | 0,15 | 0,28 | **atteint** |
| électrocatalyse de l'oxygène | 82 | 0,44 | 0,36 | 0,48 | non |
| magnétisme | 56 | 0,29 | 0,24 | 0,24 | non |
| catalyse thermique | 59 | 0,27 | 0,18 | 0,26 | non |
| supercondensateurs | 23 | 0,13 | 0,11 | 0,11 | non |
| autre électrocatalyse | 25 | 0,04 | 0,07 | 0,09 | non |
| autres usages | 59 | 0,13 | 0,12 | 0,13 | non |

Le modèle apprend **où un usage a été publié**, pas une performance : un domaine absent
peut être un domaine jamais essayé. En photocatalyse et en électrocatalyse de l'oxygène,
la seule présence des cations fait aussi bien que les 134 descripteurs. Les domaines où
le critère n'est pas atteint n'auront pas de score dans les étapes suivantes. Ce résultat
est une validation croisée sur des systèmes publiés ; le test qui compte pour la
découverte (prédire des usages publiés après 2024) est l'étape 4.

### Test de découverte rétrospectif (protocole 4)

Le [protocole corrigé A1](docs/protocoles/08_correction.md) utilise les données
jusqu’en 2024 pour entraîner les modèles sur 296 systèmes. Le test A classe 239
systèmes apparus ensuite en donnant seulement la liste de leurs cations.

| Classement des usages publiés | Précision moyenne macro sur 8 domaines | IC 95 % |
|---|---:|---:|
| Régression logistique sur la présence des cations | 0,345 | 0,291–0,453 |
| Arbres boostés | 0,289 | 0,258–0,371 |
| Voisin positif (Jaccard) | 0,181 | 0,156–0,228 |
| Score constant | 0,092 | 0,082–0,101 |

Les arbres battent le voisin positif. Leur différence avec la logistique
vaut −0,056 [−0,138 à +0,024]. En photocatalyse, le rappel des arbres dans
le premier décile est de 33 %. En magnétisme, le voisin positif fait mieux.
Le test B, pour un nouvel usage d’un système connu, donne 0,131 pour les arbres
et 0,141 pour la logistique. Voir [les résultats par domaine](QC/retro_discovery.txt).
Les absences de publication restent des négatifs incertains.

### Descripteurs physiques par domaine (protocole 5)

Les 11 descripteurs électroniques supplémentaires portent la précision moyenne
à 0,313. Le gain apparié de 0,025 [−0,012 à +0,058] reste incertain.
Ils restent exclus du modèle figé. [Détail des comparaisons](QC/physical_descriptors.txt).

### Candidats par domaine et suggestions d'ajout, figés le 9 décembre 2026 (protocole 6)

Pour les cinq domaines retenus avant la correction A1 (batteries,
barrières thermiques, diélectriques, photocatalyse, piles SOFC/PCFC),
`tools/domain_candidates.py` publie dans `data/candidats_domaines.csv` (157 lignes,
empreinte SHA-256 dans `QC/candidats_domaines.txt`) :

- **des systèmes absents du corpus**, classés en tête à la fois par les arbres et
  par la logistique sur les cations, dans le domaine d'applicabilité et avec une famille
  prédite à p ≥ 0,8 ;
- **des ajouts et substitutions d'éléments** sur des systèmes déjà publiés dans le
  domaine, qui augmentent le score sans changer la famille prédite. Le gain est calculé
  par un modèle qui n'a pas vu le système parent (amendement A1).

Exemples : ajouter ou substituer Li dans les spinelles Cr-Fe-Mg-Mn-Ni et
Co-Cr-Cu-Fe-Mn-Ni (batteries) ; remplacer Hf par Tb ou Ho dans la fluorine Ce-Gd-Hf-Pr-Zr
(photocatalyse) ; ajouter Zr ou Nb à Er-Gd-Lu-Y-Yb (barrières thermiques). Aucun ajout ne
passe les filtres en diélectriques ; en SOFC les gains sont faibles (≤ 0,05).

Le score signifie « ressemble aux systèmes où cet usage a été publié ». Ces listes sont
des hypothèses à tester, pas des prédictions de performance. Elles sont figées pour un
test aveugle : à partir du 1er janvier 2028, les couples système/domaine publiés après le
9 décembre 2026 seront comparés à un tirage au hasard dans les mêmes espaces.

### Gel du modèle et test aveugle (protocole 7)

Le modèle et la liste de candidats sont gelés au 9 décembre 2026
(`docs/protocoles/07_test_aveugle.md`). À partir de 2028, `tools/blind_test.py` comptera
les couples système/domaine de la liste publiés après le gel et les comparera à 10 000
listes tirées au hasard dans les mêmes espaces (critère : p < 0,05 ; non concluant sous
5 couples nouveaux). Fiches : `docs/FICHE_MODELE.md`, `docs/FICHE_DONNEES.md` ; plan
d'article : `docs/PLAN_ARTICLE.md`.

### Couche physique et boucle de décision (étapes 1 à 3)

Le classifieur dit ce que la littérature *rapporte*. Trois prolongements ajoutent ce
qu'elle ne peut pas dire, chacun jugé sur des mesures avec un critère écrit avant le
calcul (rapport, §11 à §13) :

1. **Thermodynamique calculée** (`thermo/`, potentiel interatomique universel CHGNet) :
   enthalpie d'oxydation rocksalt → spinelle sur 80 systèmes de la base (AUC 0,95 entre
   systèmes rapportés rocksalt et spinelle), maille des spinelles calibrée sur 17
   binaires, descripteur de monophasage de Sivak et al. Le critère initial — améliorer
   le classifieur dans son domaine — **n'est pas atteint** : le calcul ne sert qu'hors du
   domaine, où il évite par exemple de tomber au hasard quand Zn est inconnu du modèle.
2. **Réductibilité** : la variance des surpotentiels OER publiés est mesurée (la
   composition en explique 0 % [0-16 %]) ; à la place, l'énergie de formation d'une lacune d'oxygène est calculée : elle suit la réductibilité mesurée de 9 oxydes binaires (corrélation de rang 0,93, critère 0,70) et classe les substitutions de (CoCrFeMnNi)₃O₄ dans l'ordre attendu de leur chimie redox. Elle reste à confronter à des mesures OER à protocole constant — une série de substitutions est proposée pour cela.
3. **Apprentissage actif** (`tools/active_learning.py`) : rejouée sur la base, la sélection des synthèses les plus informatives atteint la même exactitude avec 43 % de synthèses en moins que le hasard [IC 30-53 %] sur la base auditée (27 % avant l'audit, critère atteint de justesse) ; la meilleure des trois stratégies est choisie après coup, ce qui flatte un peu le chiffre. Trois compositions inédites sont proposées, à la frontière rocksalt / spinelle, chacune avec la prédiction du classifieur et celle du calcul (`data/next_experiments.csv`). Les résultats
   de laboratoire, échecs compris, entrent par `data/lab_results.csv`.

La page affiche ces résultats dans une carte « Thermodynamique calculée ».

### Test externe : ce que le modèle vaut sur du nouveau (protocoles 10 à 13)

Tous les critères ont été écrits et enregistrés avant les calculs.

- **Familles** (`docs/protocoles/11_test_externe.md`) : 98 compositions de 62 articles, dont le
  système cationique est absent de la base. Le modèle tombe de 92,4 % à **78,6 %** ; le chiffre de la
  validation croisée n'est pas confirmé. 17 des 21 erreurs opposent fluorine et pyrochlore, dont les
  étiquettes sont fragiles dans la base (22 pyrochlores sur 38 invérifiables). Une moyenne de trois
  modèles fait mieux (83,7 %), mais son gain en validation croisée n'est pas démontré : le modèle
  publié est gardé. Les ensembles « garantis à 90 % » n'en contiennent que 78,6 %.
- **Règle des rayons** (`docs/protocoles/12_regle_rayons.md`) : seuil publié de 1,46, sans paramètre
  ajusté. Sur 106 fluorines et pyrochlores inédits, l'exactitude passe de 44 à 73 %
  (+28 points [+14 ; +43]). Un critère sur trois est manqué : la règle est un second avis.
- **Étiquettes relues** (`docs/protocoles/13_relecture_pyrochlores.md`) : réentraîné avec six
  pyrochlores rendus aux fluorines, le modèle passe de 44 à **71 %** sur les 106 fluorines et
  pyrochlores inédits (+26 points [+13 ; +40]) et de 78,6 à 87,8 % sur les 98 compositions. Seules
  les fluorines y gagnent. Ce modèle n'est pas publié : la version en ligne reste gelée (protocole 7).
- **Maille prédite** (`docs/protocoles/10_heo_mesures.md`) : sur 72 oxydes (Y,Sm,La,Ce,Pr)Ox mesurés
  (Velasco et al., 2021), écart moyen de 0,54 %, corrélation de rang 0,84. L'écart est presque tout
  entier un décalage constant ; la bibliothèque donne aussi CeO₂ 0,47 % plus petit que la référence
  du dépôt.

Limites : étiquettes externes lues dans des résumés par un modèle de langue, sans relecture par un
chimiste ; beaucoup de zirconates, un seul rocksalt.

## Application

`app/heo_designer.html` est un fichier unique sans dépendance réseau : il embarque la
base, le modèle exporté, le calcul des descripteurs, la lecture des formules et la
simulation DRX. Ouvrir par double-clic, ou cloner puis servir le dossier `app/` :

```bash
git clone https://github.com/badi-project/heo-platform.git
cd heo-platform/app && python -m http.server 8000   # puis http://localhost:8000/heo_designer.html
```

On y saisit une formule comme dans un article — `La(CrMnFeCoNi)O3`,
`(Na0.2Bi0.2Ba0.2Sr0.2Ca0.2)TiO3`, `(FeCoNiCrMn)3O4` — ou l'on choisit les cations.

Le portage JavaScript des descripteurs, du modèle et de la lecture des formules est
vérifié contre Python à chaque commit : écart maximal de probabilité 1,1 × 10⁻¹⁶, 0 écart
sur les 1 055 formules (`QC/parity_check.txt`).

Depuis l'étape « outil de travail » (voir le journal des modifications), la page fait aussi :

- **un lot de formules** : coller une liste ou charger un CSV, obtenir le tableau des
  prédictions et l'exporter ;
- **des exports** : la prédiction (.csv), le profil de diffraction simulé (.xy), la liste
  des réflexions avec leurs distances interréticulaires ;
- **le paramètre de maille** de la phase prédite, avec l'incertitude mesurée pour sa
  famille (± 0,23 à 1,18 %) et ce que le calcul a supposé : valences, lacunes d'oxygène,
  rayons estimés, et un avertissement pour les rocksalt à gros cation (Sr, K, Na) ;
- **la densité théorique** (rayons X) de la phase prédite ;
- **la confrontation à un diffractogramme mesuré** : le fichier (deux colonnes 2θ,
  intensité, ou .xrdml) est indexé sur chacun des cinq prototypes cubiques, la maille est
  affinée par moindres carrés, les pics qu'aucune réflexion n'explique sont signalés, et
  une ligne prête pour `data/lab_results.csv` peut être exportée. Ce n'est pas un
  affinement de Rietveld.

## Prédire sans navigateur

`src/predict.py` reproduit en Python, avec la bibliothèque standard, tout ce que calcule
la page ; `tools/heo_predict.py` en est la ligne de commande.

```bash
python tools/heo_predict.py "(FeCoNiCrMn)3O4" --peaks              # rapport lisible + réflexions
python tools/heo_predict.py "La(CrMnFeCoNi)O3" --json              # sortie complète
python tools/heo_predict.py --csv formules.csv --out predictions.csv   # tout un fichier
python tools/heo_predict.py "(FeCoNiCrMn)3O4" --xy motif.xy         # profil simulé
python tools/heo_predict.py "(FeCoNiCrMn)3O4" --measured scan.xy    # indexer une mesure
```

```python
import sys; sys.path.insert(0, "src")
from predict import Predictor
r = Predictor().predict("(FeCoNiCrMn)3O4")
r["family"], r["probability"], r["in_domain"], r["lattice"]["a"], r["lattice"]["density_g_cm3"]
```

Les deux moteurs sont comparés à chaque commit sur les 1 238 compositions de la base et
du jeu de contrôle, sur les lignes de tableau des 1 055 formules (caractère pour
caractère), sur l'indexation de sept motifs synthétiques et de 41 diffractogrammes mesurés, et sur le modèle de
maille seul dans 6 322 cas — chaque composition sous chacun des cinq prototypes, plus les
oxydes de référence : écart nul, remarques identiques au caractère près
(`QC/parity_check.txt`).

| Contrôle | Résultat | Rapport |
|---|---|---|
| Densité avec la maille mesurée de 4 oxydes de référence | écart maximal 0,71 % (critère 1 %) | `QC/density_validation.txt` |
| Densité avec la maille prédite, spinelles (CHGNet), 13 HEO mesurés | écart moyen 1,1 % (critère 2 %) | idem |
| Densité avec la maille prédite, modèle géométrique, 50 HEO mesurés | écart moyen 1,6 % (critère 6 %), maximum 12,6 % (rocksalt au Sr) | idem |
| Maille prédite, 48 oxydes simples de référence | écart moyen 0,23 à 0,44 % selon la famille (porte : 1 %) | `QC/lattice_validation.txt` |
| Maille prédite, 63 HEO de maille mesurée, protocole écrit avant le calcul | 0,53 % ; pyrochlore 0,23, fluorine 0,27 (validation non aveugle), pérovskite 0,48, spinelle 0,70, rocksalt 1,18 (**non atteint**) | idem |
| Correction apprise de la maille (biais, ridge, gradient boosting), hors échantillon par groupe de sources | 0,53 → 0,49 % : gain de 0,04 point, **sous le seuil de 0,1 point ; non intégrée** | `QC/lattice_correction.txt` |
| Dispersion entre laboratoires sur une même composition | 0,02 à 0,14 % en moyenne ; jusqu'à 1,5 % d'étendue pour (CoCrFeMnNi)₃O₄ | `QC/lattice_dataset.txt` |
| Maille affinée sur motifs synthétiques propres (jeu vierge, 6 cas) | écart maximal 0,017 % (critère 0,05 %) | `QC/xrd_fit_validation.txt` |
| Idem, motifs bruités | écart maximal 0,14 % (critère 0,25 %) | idem |
| Maille affinée sur diffractogrammes **mesurés**, NiO ou MnO majoritaire (7 mesures) | écart maximal 0,04 % (critère 0,10 %) | `QC/xrd_real_validation.txt` |
| Idem, NiO à 10 à 40 % ou MnO en proportion inconnue (10 mesures) | écart maximal 0,21 % (critère 0,25 %) | idem |
| Idem, jeu vierge : deux spinelles, huit témoins sans phase cubique | 2 / 2 reconnus, 0,02 et 0,01 % ; aucune fausse annonce | idem |
| Phase majoritaire annoncée comme structure principale | 5 / 7 : **critère non atteint** (NiO masqué par Bi₂O₃, annoncé « présent dans un mélange ») | idem |
| Raies d'une phase étrangère signalées | 4 / 4, aucune fausse alerte | idem |

L'onglet « Candidats criblés » montre les **4 030 candidats exportés** — un
sous-ensemble plafonné à 700 par prototype. Le criblage intégral est dans
`data/screening_all.csv.gz`, pas dans l'application.

## Organisation du dépôt

```
app/        application autonome (HTML + JS + modèle exporté)
src/        features.py — les 134 descripteurs ; formula.py — lecture des formules ;
            predict.py — prédiction complète ; xrdfit.py — indexation d'une mesure ;
            radii.py — rayons de Shannon ; lattice.py — modèle de maille
data/       base brute v1.0 et base curée, descripteurs, candidats, criblage, corpus
data/reference/  tables élémentaires, prototypes DRX, rayons de Shannon, règles du modèle
            de maille, mailles mesurées sourcées et protocole de validation
figures/    fig1 à fig6
docs/       rapport méthodologique et note de faisabilité
thermo/     calculs par potentiel interatomique appris (CHGNet) et leurs analyses
data/thermo/  résultats de ces calculs et références thermochimiques sourcées
tools/      chaîne de production (voir ci-dessous), apprentissage actif et contrôles
tests/      suite pytest exécutée en intégration continue
QC/         rapports régénérés : nettoyage, entraînement, criblage, parité, audits,
            maille, densité, affinement DRX
```

| Fichier | Contenu |
|---|---|
| `data/heo_database_raw.csv` | base v1.0 telle que publiée, jamais modifiée (entrée du nettoyage) |
| `data/heo_database.csv` | 1 043 échantillons curés, fractions relues, étiquettes auditées, DOI et phrase source |
| `data/heo_features.csv` | matrice des 134 descripteurs |
| `data/domain_oof.csv` | scores de domaine hors pli, par système (protocole 3) |
| `data/candidats_domaines.csv` | candidats et suggestions d'ajout par domaine, figés le 9 décembre 2026 (protocole 6) |
| `data/heo_candidats.csv` | 4 030 candidats absents du corpus, avec voisin publié le plus proche |
| `data/screening_all.csv.gz` | les 740 853 compositions criblées |
| `data/heo_corpus.jsonl` | 2 189 notices récoltées (EuropePMC, Crossref, arXiv), sans résumé |
| `data/heo_extracted.jsonl` | sortie brute d'extraction, avant curation |
| `app/heo_model.json` | modèle exporté, métriques, domaine d'applicabilité, jeu de contrôle |
| `data/reference/shannon_radii.json` | rayons de Shannon (1976) par valence, coordinence et spin, 58 cations |
| `data/reference/lattice_measured.csv` | 132 mailles mesurées, 32 sources, une source par ligne |
| `data/reference/lattice_protocol.md` | protocole de validation du modèle de maille, écrit avant le calcul, amendements datés |
| `data/reference/lattice_rules.json` | valences, sites et relations du modèle de maille, lus par Python et par la page |

## Chaîne de production

```bash
pip install -r requirements-train.txt   # numpy, scikit-learn, matplotlib (versions figées)
python tools/clean_database.py          # base brute -> base curée (QC/database_cleaning.txt)
python tools/train_model.py             # descripteurs, validations, export (QC/training_report.txt)
python tools/screen.py                  # criblage (QC/screening_report.txt)
python tools/make_figures.py            # figures 4 et 5
python tools/build_app.py               # données et textes de la page, puis ré-inlining du JS
python tools/lattice_dataset.py         # mailles mesurées : contrôle, dispersion (QC/lattice_dataset.txt)
python tools/validate_lattice.py        # modèle de maille (QC/lattice_validation.txt)
python tools/learn_lattice_correction.py  # correction apprise de la maille (QC/lattice_correction.txt)
python tools/validate_density.py        # densité théorique (QC/density_validation.txt)
python tools/validate_xrd_fit.py        # affinement de maille (QC/xrd_fit_validation.txt)
python tools/validate_xrd_real.py       # idem, diffractogrammes mesurés (QC/xrd_real_validation.txt)
python tools/validate_kit2021.py        # 72 vrais HEO : maille et diffractogrammes (QC/kit2021_validation.txt)
python tools/external_test.py           # familles sur 98 compositions inédites (QC/external_test.txt)
python tools/radius_rule_test.py        # fluorine ou pyrochlore (QC/radius_rule_test.txt)
python tools/pyrochlore_review.py       # pyrochlores relus à la source (QC/relecture_pyrochlores.txt)
python tools/parity_check.py            # parité Python / JavaScript (nécessite node >= 20)
python -m pytest tests -q
```

Les calculs CHGNet (`pip install -r requirements-thermo.txt`, plusieurs heures sur deux
cœurs) et leur ordre d'exécution sont décrits dans [`thermo/README.md`](thermo/README.md) ;
leurs résultats sont versionnés dans `data/thermo/`, si bien que la chaîne ci-dessus et
les tests n'ont pas besoin de les relancer.

Chaque étape a un mode `--check` exécuté par la CI : la base, la page et les contrôles
publiés doivent être exactement la sortie de la chaîne.

## Méthode, en bref

- **Corpus** : EuropePMC (561), Crossref (1 527), arXiv (101), filtrage par expression
  exacte sur titre et résumé, déduplication par DOI.
- **Extraction** : modèle de langue sous schéma JSON imposé, phrase source conservée.
- **Curation** : stœchiométrie relue dans la formule écrite (groupes, fractions,
  variables, placeholders, composites), au moins cinq cations à ≥ 1 % de la somme
  cationique.
- **Modèle** : arbres de décision boostés par histogramme, 250 itérations, 15 feuilles,
  pondération équilibrée des classes. Trois validations : 20 plis groupés par système
  cationique ; temporelle (≤ 2024 → 2025-2027) ; chimie inédite (20 familles de systèmes
  retirées tour à tour). Probabilités calibrées par mise à l'échelle de température.
- **Maille** : pas de régresseur. Rayons de Shannon (1976) à la valence et à la
  coordinence de chaque site ; valences par électroneutralité dans un ordre fixé ; sites
  par classe chimique (pérovskite, pyrochlore) ou préférence de site (spinelle) ; une
  relation publiée par prototype — contact (rocksalt), contact avec lacunes en sphères
  dures (fluorine), Ubic 2007 (pérovskite), O'Neill et Navrotsky 1983 (spinelle), Mouta et
  al. 2013 (pyrochlore). Aucune constante ajustée. CHGNet pour les spinelles qu'il
  couvre. Une correction apprise a été jugée hors échantillon et n'apporte pas assez
  pour être intégrée.

Le détail complet, les contrôles physiques et les pièges de portage sont dans
[`docs/RAPPORT_plateforme_HEO.md`](docs/RAPPORT_plateforme_HEO.md).

## Limites à lire avant usage

- La probabilité affichée est celle d'une **famille structurale**, jamais d'une
  performance catalytique ni d'un monophasage.
- 53 % des compositions énumérées dans le domaine sont prédites pérovskite :
  l'énumération combinatoire sur un vivier riche en terres rares et alcalino-terreux
  produit massivement des compositions à gros cations. La liste de candidats se lit par
  famille chimique, pas ligne à ligne.
- Une formule décrivant une série (`(M0.2La0.2…)CrO3 (M = Dy, Ho, Er)`) est lue sur sa
  première variante ; les variables x, y, z valent 0,1.
- Le modèle de maille est validé sur 63 oxydes à haute entropie de maille mesurée, mais
  inégalement : 9 pérovskites (dont 6 d'un même article), 10 pyrochlores (9 zirconates).
  Les titanates, stannates et hafnates pyrochlores, les pérovskites à site A alcalin et
  toute composition éloignée de ces séries restent peu ou pas vérifiés.
- **Rocksalt : critère de 1 % non atteint** (1,18 %). Les compositions contenant Sr²⁺,
  K⁺ ou Na⁺ ont la maille de la matrice sans ce cation : le modèle prédit une dilatation
  que la mesure ne montre pas (+4,6 % pour Sr, +2,6 % pour K, +0,8 % pour Na). La page et
  la ligne de commande le signalent, sans corriger.
- **Fluorine : validation non aveugle.** La correction des lacunes d'oxygène a été ajoutée
  après la lecture des résidus (amendement A1 du protocole) ; sans elle, l'erreur est de
  1,40 %. Les fluorines au manganèse sont sous-estimées de 0,6 % (valence supposée).
- Les valences sont déduites de l'électroneutralité dans un ordre fixé, pas mesurées ;
  l'occupation des sites du spinelle suit une échelle de préférence, pas une mesure.
- Pour une même composition nominale, deux laboratoires trouvent des mailles différentes
  — jusqu'à 1,5 % pour (CoCrFeMnNi)₃O₄. Aucun modèle de composition seule ne descend
  sous cet écart.
- La densité théorique suppose le sous-réseau d'oxygène complet ; une fluorine riche en
  cations trivalents est plus légère (jusqu'à environ 4 %).
- L'indexation d'un diffractogramme est validée sur des motifs synthétiques, 35 mesures d'oxydes
  simples et de mélanges (`docs/protocoles/09_drx_reelle.md`) et 72 vrais oxydes à haute entropie,
  **tous des fluorines d'un même système**. Sur ces derniers, la maille affinée n'atteint pas le
  critère de 0,10 % (médiane 0,16 %) et l'incertitude affichée est trop étroite une fois sur quatre.
  Elle ne lit que la position des pics, sur
  des prototypes cubiques. Dans un mélange, une phase cubique à 30 % en masse
  ou moins n'a pas été annoncée (elle l'est à 40 %).
- Les grandeurs calculées (`thermo/`) viennent d'un potentiel appris, pas de la DFT ;
  ses erreurs redox brutes atteignent 0,7 eV/O et ne sont corrigées que pour Co, Fe et
  Mn (rapport, §11.2).
- Le modèle de domaine dit si un système **ressemble à ceux publiés dans un domaine**,
  pas s'il y sera performant. Il hérite des biais de la littérature (domaines à la mode,
  familles faciles à synthétiser). Électromagnétisme et capteurs (moins de 20 systèmes)
  ne sont pas modélisés.

## Licence

Code (`src/`, `app/`, `tools/`) : MIT, voir [LICENSE](LICENSE).
Données (`data/`) et figures : CC BY 4.0. Les notices bibliographiques sources restent
soumises aux conditions de leurs éditeurs respectifs ; seules les métadonnées (titre,
revue, année, DOI) et les valeurs extraites sont redistribuées ici.
