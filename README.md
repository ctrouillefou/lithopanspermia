# LITHOPANSPERMIA — MELANIN-DNA (Article 2)

Préservation de l'intégrité moléculaire de l'ADN par une matrice organique de
type mélanique (« melanin-like »), éventuellement associée à des minéraux
météoritiques, sous contraintes thermiques de rentrée atmosphérique.
Suite du projet REENTRY-BIO (Article 1) — segment thermique de l'entrée ;
le segment spatial (transit : radiation, vide) est hors périmètre numérique.

Question de travail : « Can a melanin-like organic matrix (biological melanin
proxies; meteoritic IOM analog), possibly associated with meteoritic minerals,
preserve the molecular integrity of DNA under thermal stresses relevant to
atmospheric re-entry? »

## Structure du dépôt
- `article2/` : paramètres et scripts de l'Article 2
  - `params_melanin_dna.md` : paramètres consolidés (cadrage Phase 1)
  - scripts à venir : `melanin_dna_level1.py`, `melanin_dna_1d.py`, …
  - `results/` : sorties CSV/JSON reproductibles
- Référence Article 1 (LECTURE SEULE, jamais modifiée) : dépôt local
  `/home/cmtro/reentry-bio/` (`thermal_conventions_v2.md` v2.3, `level2_v2/`,
  `level3/`). Toute dépendance = citation, pas copie de valeurs.

## Conventions
- Forçages et conventions thermiques hérités de `thermal_conventions_v2.md`
  v2.3 (Article 1) : réutilisation de la MÉTHODOLOGIE (Robin grise, L1/L2,
  convergence, bilan), jamais des valeurs numériques de matériaux.
- Cinétique ADN ≠ pyrolyse globale de l'Article 1 (deux grandeurs, deux
  cinétiques : M_matrix ≠ S_DNA).
- Extrapolation Arrhenius au-delà du domaine validé toujours signalée.
- L1/L2 = « cross-verification », jamais « validation ».
- « Conservateur » toujours défini par rapport à une grandeur précise.
- Documents de travail (journal, cadrage, manuscrit) : dans
  `/home/cmtro/lithopanspermia_paper/` (NON poussé).

## Auteur
C. M. Trouillefou (Lycée Français Blaise Pascal, Lubumbashi, RDC).
Commits : agent DS3000 ; push : auteur.

## Licence
MIT — voir `LICENSE` (Copyright © 2026 Christophe Marcel Trouillefou).

## Citation
Dépôt associé à l'Article 2 (MELANIN-DNA). Version archivée et citable : **Zenodo**
(métadonnées `.zenodo.json` ; DOI permanent attribué au premier dépôt — à compléter
après publication du dépôt public). Citer : Trouillefou, C.M., "lithopanspermia:
MELANIN-DNA scripts and data", Zenodo, doi:10.5281/zenodo.XXXXX.
