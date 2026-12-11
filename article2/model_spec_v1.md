# MELANIN-DNA (Article 2) — Spécification du modèle — v1 (Phase 2, 2026-12-11)
# Statut : à valider par l'utilisateur (décisions D1–D6 en §10).
# Socle LECTURE SEULE : /home/cmtro/reentry-bio/thermal_conventions_v2.md (v2.3) et scripts verrouillés.
# Règles permanentes : cinétiques ADN ≠ pyrolyse Article 1 ; M_matrix ≠ S_DNA ;
# « conservateur » défini par rapport à une grandeur précise ; extrapolation Arrhenius signalée.

## 0. Objectif et sorties
Calculer S_DNA(x, q, ε, composition) — fraction d'amplicons intacts de longueur L_amp —
dans une matrice organique de type mélanique (seule ou avec minéraux), sous le forçage
thermique verrouillé de l'Article 1. Sorties primaires : S_100bp, S_1kb, fronts d50,
Δd50 (gain marginal vs témoin inerte), PF(T). Sorties secondaires : T_max(x), dose λ(x),
M_matrix(x,t) (couplage pyrolyse, L2+).

## 1. Bloc 1 — Matrice protectrice
Compositions (fractions volumiques) et propriétés :
| Matrice | k (W/m/K) | ρc_p (MJ/m³/K) | α (m²/s) | Source |
|---|---|---|---|---|
| M0 témoin inerte thermiquement apparié (TMA) | 0,106 | 0,357 | 2,96e-7 | construit = (k,ρc_p) de la mélanine (chimie neutre) |
| M1 mélanine (eumélanine, pellet électropolymérisé) | 0,106 ± 0,002 | 0,357 | 2,96e-7 | [V] Albuquerque 2005 APL 87:061920 |
| M2 DHN-mélanine (allomélanine) | = M1 (hyp.) | = M1 (hyp.) | idem | propriétés thermiques non mesurées → M1 par défaut, signalé |
| M3 mélanine + montmorillonite (50/50 vol., nominal) | bornes série/parallèle : [0,19 ; 0,35] | ≈ 1,2 | ≈ 2e-7 | mélange effectif (voir ci-dessous) |
| M3b mélanine + CM2 (50/50) | bornes [0,17 ; 0,65] | ≈ 1,15 | ≈ 2,5e-7 | idem |
| M4 analogue IOM (organique sur minéral) | = M3b | = M3b | idem | hypothèse de travail |
| M5 minéral seul (montmorillonite / CM2) | 0,5–1,2 (CM2) ; ~0,5–1 (montmo.) | 1,5–1,9 (CM2) ; ~1,5–2 (montmo.) | 2,6e-7–6,2e-7 | [V] Opeil 2020 (CM2) ; montmorillonite = valeur par défaut à confirmer [B] |

- CM2 : ρ = 2040–2320 kg/m³, c_p(300 K) = 681–859 J/kg/K [V Opeil 2020, fits Table 3].
- Mélange effectif : ρc_p,eff = Σ f_i ρc_p,i (additivité exacte) ; k_eff encadré par les
  bornes de Wiener (série = borne inf, parallèle = borne sup) ; Maxwell–Eucken pour
  inclusions dispersées (option). Le MC échantillonne k_eff dans les bornes.
- Porosité : φ ∈ [0 ; 0,26] (bornes porosité CM2 [V]) → k_eff réduit (correction simple
  φ : facteur (1−φ) ; raffinements en sensibilité).
- État hydrique : SEC nominal (intérieur du fragment — hérité Article 1) ; HUMIDE borne.
- Mode d'incorporation de l'ADN : couche mince à profondeur x_DNA derrière une épaisseur
  x_M de matrice (G1, nominal) ; inclusions dispersées (G2) et film adsorbé sur grain
  minéral (G3) en sensibilité.

## 2. Bloc 2 — Thermique (méthode Article 1, propriétés nouvelles)
- Équation : ρc_p,eff ∂T/∂t = ∂/∂x (k_eff ∂T/∂x), x ∈ [0, L].
- CL surface (Robin grise, verrouillée) : −k ∂T/∂x = ε q_inc(t) − εσ(T_s⁴ − T_amb⁴) ;
  q_inc gaussien (q_peak ∈ [100, 500] kW/m², t_peak = 45 s, σ_t = 15 s, t ∈ [0, 90 s]) ;
  ε = 0,8 référence ; T_amb = 293,15 K.
- CL arrière : adiabatique. CI : T = 293,15 K.
- Ablation NON modélisée (limite affichée : sur-estime T_int → sous-estime S_DNA).
- L1 (référence analytique) : convolution semi-infinie pilotée par ε·q_inc, propriétés
  constantes — T_L1 ≥ T_L2 à vérifier champ par champ sur le domaine de comparaison
  (protocole 3B de l'Article 1) ; S_L1 ≤ S_L2 sur ce domaine.
- L2 (numérique) : implicite tridiagonale NumPy + FiPy (Picard T⁴), cross-verification
  ≤ 0,1 % ; bilan d'énergie (clôture relative + résidu absolu J/m²).
- Convergence : maillage 100/200/400/800 ; dt ∈ [0,01 ; 0,1] s (matrices à faible α) ;
  domaine L ∈ {20, 40, 60} mm avec critère L ≥ 3×d50 ; stabilité du front ≤ 0,01 mm.
  Note : pénétration thermique estimée δ ≈ √(4α·90 s) ≈ 10 mm (mélanine) → L = 20 mm
  plausible, à confirmer par l'étude de domaine.
- Couplage pyrolyse de la MATRICE (L2+, propriétés quasi-constantes d'abord) :
  M_matrix(x,t) = exp(−∫ k_pyr(T) dt) ; k_pyr = A_pyr exp(−Ea_pyr/RT), paire exploratoire
  calibrée sur l'étape TGA majeure (perte ≈ 20,8 % centrée sur 224–377 °C, pic 319,72 °C,
  [V El-Naggar 2026]) — chaîne causale : cinétique 1er ordre reproduisant l'étape TGA
  principale ; Ea_pyr ∈ [100, 200] kJ/mol, ln A corrélé (compensation). Résidu char :
  χ_char ∈ [0,15 (air, 1000 °C, Rudrappa) ; 0,32–0,37 (N₂, 800 °C)] → k, ρc_p interpolés
  entre vierge et char (char : k ×2–5, ρc_p ×0,7 — valeurs par défaut à confirmer [B]).
  Implémentation initiale à propriétés constantes (direction conservative documentée).

## 3. Bloc 3 — Dégradation covalente de l'ADN (Tm exclu)
- λ(x,t) = ∫₀ᵗ k_depur(T(x,t')) dt'  [lésions/base].
- Branche HUMIDE (pH 7,4, tampon physiologique Mg²⁺) — borne supérieure aqueuse :
  k_w(T) = A_w exp(−Ea_w/RT) ; A_w = k_ref exp(Ea_w/(R·T_ref)) ;
  k_ref = 4×10⁻⁹ s⁻¹ à T_ref = 343,15 K ; Ea_w = 129,7 kJ/mol nominal.
  [V Lindahl & Nyberg 1972 ; recoupé Marrone 2010 : 129,7 ± 8,4 et 121,3 ± 12,6 kJ/mol
  selon tampon → échantillonnage MC corrélé (Ea_w, ln A_w) sur ces deux ancres].
  Sensibilité pH : ×95 à pH 5,0 [V] — scénario « acide », pas de distribution pondérée.
  A_w ≈ 2,2×10¹¹ s⁻¹ (dérivé, présenté en k(T) dans les figures).
- Branche SEC (nominale) : paire (Ea_d, A_d) propre — Ea_d = 79,5 kJ/mol nominal
  (19 kcal/mol, état sec in vacuo, [V Greer & Zamenhof 1962] ; Ea solution = 28 kcal/mol)
  ; A_d échantillonnée corrélée pour passer par l'ancre Marrone 2010 : taux SSB par base
  à 65 °C ∈ [4×10⁻¹⁰, 4×10⁻⁹] s⁻¹ (t½ duplex sec 40 bp = 24 ± 2 j) et l'ancre Vilenchik
  1989 (dépuration ADN séché sous vide, Arrhenius 97–180 °C) en bornes. Le croisement
  k_sec/k_humide vs T est une SORTIE du modèle (pas un facteur constant).
- Facteurs multiplicatifs (rôles chimiques) :
  F_ads (adsorption ADN–matrice/minéral) ∈ [10⁻³, 1] — bornes (littérature = protection
  contre DNase, PAS thermique [Cai 2006] → hypothèse affichée) ;
  F_hyd,mel (hygroscopie de la mélanine → hydratation locale) ∈ [1, 10] — délétère,
  borne supérieure par défaut (conservateur pour S_DNA) [V qualitatif Di Mauro 2021 +
  El-Naggar étape eau 7,94 % < 90 °C] ;
  f_purine = 0,5 (fraction purique des cibles de dépurination).
- Sorties : S_amp(x) = exp(−λ(x)·L_amp) ; L_amp = 100 bp (qPCR courte) et 1 kb
  (long-amplicon) ; fronts d50 interpolés (même définition que l'Article 1).
- Domaine de validité : données ≤ ~100 °C (humide) / ≤ ~180 °C (sec) ; au-delà =
  extrapolation Arrhenius FLAGGÉE ; toutes les cartes l'affichent.

## 4. Bloc 4 — Intégrité biologique (niveaux verrouillés)
- (i) détectable : S_100bp ≥ LOD, LOD ∈ {10⁻⁶, 10⁻⁴} (sweep).
- (ii) chimiquement intact : S_1kb > 0,5 ET fraction de bases intactes exp(−λ) > 0,999
  (⇔ λ ≲ 10⁻³ lésions/base) — les deux critères sont du même ordre ; retenir λ < 10⁻³.
- (iii) réparable / (iv) viable : QUALITATIFS uniquement ; cohérence externe avec
  Thiel et al. 2014 (53 % récupéré / 35 % fonctionnel, 118–130 °C internes, 780 s)
  à vérifier en ordre de grandeur — jamais présentée comme validation.

## 5. Bloc 5 — Protocole expérimental prospectif (Discussion/Future work)
Plan factoriel : matrices {M0, M1, M3, M5} × {chauffé, contrôle} × {sec, humide} ;
chauffage 90 s à 100/130/200 °C (rampe contrôlée) ; lectures : qPCR courte + long-amplicon,
gel, LC-MS/MS (bases modifiées, produits d'oxydation), FTIR, TGA/DSC, EPR ; témoins de
récupération. Routes de synthèse : eumélanine (Sepia/synthétique), pigments enzymatiques
MelC (Krishnan 2026), hybrides sol-gel mélanine–silice (Fontenele-Sampaio 2025).
Calibration du modèle uniquement par chaîne causale documentée.

## 6. Scénarios (P7)
- Forçage : q_peak ∈ {100, 300, 500} kW/m² (nominal) ; MC log-uniforme [100, 500].
- ε : 0,8 ; MC triangular(0,5, 0,8, 0,95).
- Géométrie G1 nominale : couche de matrice d'épaisseur x_M ∈ [0, 20] mm devant le
  plan ADN (x_DNA = x_M) ; L ≥ max(20 mm, 3×d50). Composite (lithopanspermie) :
  blindage acier d_S ∈ {0, 5, 10} mm (propriétés Article 1, méthode seulement) +
  poche matricielle derrière — l'Article 1 fournit les gradients métalliques, le
  gain de la matrice y est quantifié localement (pas de double comptage, règle (c)).
- Hydratation : sec nominal ; humide en borne. pH : 7,4 nominal ; 5,0 en borne.

## 7. Tests discriminants (P6) — matrice de tests
| Test | Comparaison | Rôle isolé | Métrique |
|---|---|---|---|
| T1 | M1 vs M0 (k,ρc_p identiques) | effet chimique total (R3+R4) | Δd50, PF(T) |
| T2 | M1 vs M2 (mêmes propriétés, chimie différente) | spécificité de la chimie mélanine | Δd50 |
| T3 | M1 vs M3 vs M5 | rôle thermique du minéral + adsorption | Δd50 ; F_ads on/off |
| T4 | M3 vs M5 à (k,ρc_p) égalisés | gain MARGINAL de la mélanine | Δd50 (métrique clé) |
| T5 | balayage ε ∈ [0,3 ; 0,9] à matrice fixée | R1 couplage radiatif | d50(ε) |
| T6 | pyrolyse matrice ON/OFF | R2 carbonisation | Δd50, T_max |
| T7 | F_hyd,mel ∈ {1, 10} × F_ads ∈ {1, 10⁻²} | R4 décomposition (délétère vs protecteur) | S_DNA |
| T8 | branche sec vs humide | état hydrique | cartes S_DNA |

## 8. Monte-Carlo et conventions (héritage Article 1)
- Échantillonnage : ε triangular ; q log-uniforme ; (Ea_w, ln A_w) corrélés sur 2 ancres ;
  (Ea_d, ln A_d) corrélés sur ancres Marrone/Greer/Vilenchik ; F_ads log-uniforme borné ;
  k_eff dans les bornes de Wiener ; pH en scénarios (pas de pondération non documentée).
- Trois états explicites pour d50 (0 / front / censuré) ; statistiques conditionnelles ;
  erreur d'interpolation de la surface de réponse vérifiée sur calculs L2 indépendants.
- Cohérence dose (contrôle 3A) ; hiérarchie L1/L2 (contrôle 3B) ; terminologie
  « cross-verification » ; aucune « validation ».

## 9. Fichiers Phase 3 (à créer dans article2/)
melanin_dna_level1.py ; melanin_dna_1d.py ; melanin_dna_mc.py ; melanin_dna_scenarios.py ;
results/ (CSV/JSON). Dépendance Article 1 : IMPORT des scripts verrouillés interdits en
modification ; réimplémentation sur le même protocole avec les propriétés du §1.

## 10. Décisions ouvertes pour l'utilisateur (D1–D6)
- D1 : témoin M0 = matrice inerte à (k,ρc_p) de la mélanine — OK ?
- D2 : géométrie nominale G1 (couche de matrice devant le plan ADN) — OK ? G2/G3 en sensibilité.
- D3 : composition nominale M3 = mélanine + montmorillonite 50/50 vol. — OK ? (balayage 25–75 %)
- D4 : phase minérale = montmorillonite ET analogue CM2 (M3b) — OK ?
- D5 : pH 5,0 en borne seulement (pas de pondération) — OK ?
- D6 : LOD = 10⁻⁶ référence (sweep 10⁻⁶/10⁻⁴) — OK ?
