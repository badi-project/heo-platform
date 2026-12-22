# Plan d'article (brouillon)

**Titre de travail :** Anticiper les usages des oxydes à haute entropie à partir de la
littérature : un modèle pré-enregistré, testé rétrospectivement et figé pour un test
aveugle.

Chaque affirmation renvoie à un rapport régénéré en CI.

1. **Introduction.** Espace combinatoire des HEO ; les modèles existants prédisent la
   phase, rarement l'usage ; besoin d'une évaluation honnête (fuite entre articles,
   références simples, pré-enregistrement).
2. **Données.** Base de 1 043 échantillons, audit des étiquettes avec intervalles,
   taxonomie des domaines (fiche de données ; `QC/audit_etiquettes.txt`,
   `QC/domaines.txt`).
3. **Méthodes.** Descripteurs, arbres boostés, validation groupée système + publication,
   bootstrap apparié, trois références ; protocoles 1 à 7 datés avant calcul.
4. **Résultats.**
   - 4.1 Famille structurale : 92,4 % [87,2-95,1] ; pas de gain sur des modèles simples
     (`QC/training_report.txt`).
   - 4.2 Domaines en validation croisée : 5 domaines sur 11 (`QC/domain_model.txt`).
   - 4.3 Test rétrospectif : A1 postérieure au premier calcul, AP 0,289 contre 0,181 et 0,345 (`QC/retro_discovery.txt`).
   - 4.4 Résultat négatif : gain des descripteurs électroniques incertain
     (`QC/physical_descriptors.txt`).
   - 4.5 Candidats et suggestions d'ajout figés (`QC/candidats_domaines.txt`).
5. **Discussion.** Ce que le modèle apprend (où la communauté publie) et n'apprend pas
   (performance) ; la présence des cations explique l'essentiel du signal ; magnétisme et
   électrocatalyse de l'oxygène hors de portée avec ces données ; pistes : propriétés
   mesurées, négatifs, DFT.
6. **Test aveugle.** Protocole 7, évaluation en 2028.

**Reste à faire par l'auteur :** dépôt Zenodo du commit gelé (DOI), fichier
`CITATION.cff` avec les noms des auteurs, choix de la revue (par exemple Digital
Discovery ou npj Computational Materials), relecture d'un chimiste du solide sur les
candidats avant toute proposition à un laboratoire.
