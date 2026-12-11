# Absorption micro-ondes des ferrites

[Tableau 2 de Molecules 28, 3468](https://doi.org/10.3390/molecules28083468) · [Données](../data/properties/microwave.csv)

Le minimum de perte par réflexion RL et la largeur de bande efficace EAB concernent un composite contenant 50 % en masse de poudre dans la paraffine. Les auteurs utilisent les propriétés électromagnétiques mesurées entre 2 et 18 GHz pour calculer la réponse à différentes épaisseurs. On retient −27,9 dB pour Zn suivant le tableau 2 et le corps du texte. Le résumé arrondit différemment à −27,8 dB.

Pour chercher un minimum publié entre 13 et 14 GHz à une épaisseur maximale de 9,1 mm, le premier appel ci-dessous renvoie HEO-Cu. Le second impose une mesure explicitement documentée à 300 K. Aucun échantillon de ce tableau ne satisfait ce dernier filtre.

```sh
python tools/microwave.py --low 13 --high 14 --max-mm 9.1
python tools/microwave.py --temperature 300
```

Le filtre porte sur la fréquence du minimum, sans reconstituer la bande à partir de sa largeur. Un pic plus profond à une autre fréquence ou à une autre épaisseur ne démontre aucun gain en conditions identiques. Une aimantation à saturation mesurée à 300 K ne suffit pas pour déterminer les pertes en GHz.

Pour tester les variantes Zn, Cu et Mn, fixer une seule fréquence et une seule épaisseur avant comparaison. Préparer des lots indépendants avec la même fraction massique, quantifier la densité et la porosité, conserver les spectres complexes de permittivité et de perméabilité, la calibration et la température. Valider ensuite les pertes sur les composites à épaisseur fixée. Les trois références d’une seule étude ne permettent pas d’évaluer un modèle interlaboratoires.
