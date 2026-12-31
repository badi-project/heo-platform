# Diffractogrammes mesurés (données de tiers)

Fichiers copiés sans modification, sous licence MIT (textes joints).

| Fichiers | Source | Commit |
|---|---|---|
| `*.xrdml` : mélanges de poudres pesés, Cu Kα, 2 ou 8 min | [CederGroupHub/dara](https://github.com/CederGroupHub/dara), `dataset/precursor_mixture`, article [10.1021/acs.chemmater.5c02820](https://doi.org/10.1021/acs.chemmater.5c02820) | `1fd9bed` |
| `*.xy` : MnO et mélanges contenant MnO | [njszym/XRD-AutoAnalyzer](https://github.com/njszym/XRD-AutoAnalyzer), `Example/Spectra` | `bf32082` |

Le nom du fichier donne les phases et, pour les `.xrdml`, leur fraction massique
(`0p6007` = 0,6007). Aucun de ces échantillons n'est un oxyde à haute entropie.
Utilisés par `tools/validate_xrd_real.py`, protocole `docs/protocoles/09_drx_reelle.md`.
