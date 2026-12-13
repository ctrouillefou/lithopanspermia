# MELANIN-DNA (Article 2) — Spécification du modèle — v3 (2026-12-13, arbitrage GPT3000 fin de Phase 3)
# Statut : décisions D1–D6 validées ; hiérarchie cinétique dry_b = référence ;
# F_ads/F_hyd = exploratoires hors nominal ; vocabulaire Monte-Carlo verrouillé.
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
| M0 témoin inerte thermiquement apparié (TMA) — témoin NUMÉRIQUE contrefactuel, pas un matériau réel | 0,106 | 0,357 | 2,96e-7 | construit = (k,ρc_p) de la mélanine (chimie neutre) |
| M1 mélanine (eumélanine, pellet électropolymérisé) | 0,106 ± 0,002 | 0,357 | 2,96e-7 | [V] Albuquerque 2005 APL 87:061920 |
| M2 DHN-mélanine (allomélanine) | = M1 (hyp.) | = M1 (hyp.) | idem | propriétés thermiques non mesurées → M1 par défaut, signalé |
| M3 mélanine + montmorillonite (50/50 vol., nominal) | bornes série/parallèle : [0,19 ; 0,35] | ≈ 1,2 | ≈ 2e-7 | mélange effectif (voir ci-dessous) |
| M3b mélanine + CM2 (50/50) — composite EXPLORATOIRE, PAS un analogue de chondrite (double comptage organique assumé et affiché) | bornes [0,17 ; 0,65] | ≈ 1,15 | ≈ 2,5e-7 | idem |
| M4 analogue IOM = fraction minérale CM2 + IOM natif (fraction organique ~1–3 % masse, ordre à confirmer [drapeau]) — PAS de mélanine ajoutée | bornes CM2 | ≈ CM2 | ≈ CM2 | hypothèse de travail |
| M5 minéral seul (montmorillonite / CM2) | 0,5–1,2 (CM2) ; ~0,5–1 (montmo.) | 1,5–1,9 (CM2) ; ~1,5–2 (montmo.) | 2,6e-7–6,2e-7 | [V] Opeil 2020 (CM2) ; montmorillonite = valeur par défaut à confirmer [B] |
| M5b CM2 ENTIÈRE (matériau naturel global, IOM natif inclus — pas un « minéral pur ») | 0,5–1,2 | 1,5–1,9 | 2,6e-7–6,2e-7 | [V] Opeil 2020 |

- CM2 : ρ = 2040–2320 kg/m³, c_p(300 K) = 681–859 J/kg/K [V Opeil 2020, fits Table 3].
- Mélange effectif : ρc_p,eff = Σ f_i ρc_p,i (additivité exacte) ; k_eff encadré par les
  bornes de Wiener (série = borne inf, parallèle = borne sup) ; Maxwell–Eucken pour
  inclusions dispersées (option). Le MC échantillonne k_eff dans les bornes.
- Porosité : φ ∈ [0 ; 0,26] (bornes porosité CM2 [V]) → k_eff réduit (correction simple
  φ : facteur (1−φ) ; raffinements en sensibilité).
- Montmorillonite–eau : la montmorillonite interagit fortement avec l'eau (gonflement) ;
  dans le cadre à propriétés constantes, ce couplage n'est PAS modélisé — la borne humide
  s'applique uniformément à toutes les matrices (simplification affichée).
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

## 3. Bloc 3 — Dégradation covalente de l'ADN (Tm exclu) — v3 (arbitrage fin de Phase 3)
Hiérarchie de présentation (GPT3000, 2026-12-13) : **dry_b = branche de RÉFÉRENCE**
(fronts 147–165 °C, régime documenté Vilenchik 97–180 °C ; PAS une loi universelle
de l'ADN sec) ; wet = sensibilité (extrapolée au-delà de ~100 °C aqueux) ; dry_a =
sensibilité secondaire (extrapolation intégrale, Ea différente).
Deux familles de lésions DISTINCTES, jamais calibrées l'une sur l'autre :
- K1 DÉPURINATION (perte de base purique) :
  * branche HUMIDE (pH 7,4, tampon physiologique Mg²⁺) : k_w(T) = A_w exp(−Ea_w/RT) ;
    A_w = k_ref·exp(Ea_w/(R·T_ref)) ; k_ref = 4×10⁻⁹ s⁻¹ PAR PURINE à T_ref = 343,15 K ;
    Ea_w = 129,7 kJ/mol nominal [V Lindahl & Nyberg 1972 ; Marrone 2010 : 129,7 ± 8,4 /
    121,3 ± 12,6 kJ/mol selon tampon → MC corrélé (Ea_w, ln A_w)].
    Sensibilité pH : ×95 à pH 5,0 [V] — appliqué UNIQUEMENT à la branche humide
    (pas de pH défini à l'état sec).
  * branche SEC : paire (Ea_d, A_d) — Ea_d = 79,5 kJ/mol nominal (19 kcal/mol, libération
    de purines à sec in vacuo [V Greer & Zamenhof 1962]) ; A_d faiblement contrainte par
    Greer (3,3×10⁻² mol% adénine par période à 81 °C — durée de période à préciser) et
    Vilenchik 1989 (Arrhenius 97–180 °C, valeurs non extraites).
    STATUT : paire (Ea_d, A_d) NON CONSOLIDÉE → échantillonnage corrélé large, résultats
    en bande d'incertitude (jamais présentée comme cinétique validée).
- K2 CASSURES SIMPLE BRIN (SSB) : famille complémentaire — ancre Marrone & Ballantyne
  2010 : t½ = 24 ± 2 j à 65 °C pour un duplex SEC de 40 bp → taux SSB par base
  ≈ 4,2×10⁻⁹ s⁻¹ (dérivé, ordre de grandeur). La conversion dépurination → SSB dépend
  du traitement/des conditions : PAS une identité cinétique ; la contrainte Marrone
  s'applique à la SOMME des dégâts secs (e_AP·K1 + K2), pas à K1 seul.
- Comptage EXPLICITE des cibles (correction f_purine, revue GPT3000) :
  λ_base(x,t) = f_purine·∫₀ᵗ k_depur(T) dt′ + ∫₀ᵗ k_SSB(T) dt′   [lésions/BASE]
  f_purine = 0,5 ; L_amp en paires de bases → S_amp = exp(−L_amp·λ_base).
- Efficacité de blocage de l'amplicon : un site abasique ne bloque pas toujours la
  polymérase (Taq ; conversion alcaline en cassure lors de l'extraction) → e_AP ∈
  [0,1 ; 1] (hypothèse de modèle, chaîne causale = biochimie qPCR) ; SSB : efficacité 1.
  λ_damage = e_AP·f_purine·∫k_depur dt + ∫k_SSB dt ; S_amp = exp(−L_amp·λ_damage).
- Facteurs multiplicatifs (rôles chimiques) : F_ads ∈ [10⁻³, 1] (adsorption, littérature
  DNase [Cai 2006] — hypothèse affichée) ; F_hyd,mel ∈ [1, 10] (hygroscopie mélanine,
  délétère, borne supérieure par défaut — conservateur pour S_DNA) — appliqués aux deux familles.
- R1 (screening optique) : représenté UNIQUEMENT par ε de surface ; le modèle de conduction
  à CL grise ne contient PAS de transport radiatif interne → aucune affirmation de
  « screening interne » possible (hors périmètre ; discussion qualitative au plus).
- Espèces réactives issues de la pyrolyse de la matrice (pro-oxydant potentiel) : NON
  paramétrées (aucune ancre) — discussion qualitative uniquement (règle : pas de
  calibration sans chaîne causale).
- Sorties : S_100bp, S_1kb, fronts d50 interpolés (définition Article 1) ; croisement
  k_sec/k_humide vs T = SORTIE du modèle (pas un facteur constant).
- Domaine de validité : données ≤ ~100 °C (humide) / ≤ ~180 °C (sec) ; au-delà =
  extrapolation Arrhenius FLAGGÉE, affichée sur toutes les cartes.

## 4. Bloc 4 — Intégrité biologique (niveaux verrouillés)
- (i) détectable : S_100bp ≥ SEUIL CONVENTIONNEL de détectabilité moléculaire ∈
  {10⁻⁶, 10⁻⁴} (balayage) — PAS une LOD expérimentale (la LOD qPCR réelle dépend du
  nombre de copies initial et du rendement d'extraction ; fixée par le protocole Bloc 5).
- (ii) chimiquement intact : S_1kb > 0,5 ET fraction de bases intactes exp(−λ_base) >
  0,999 (⇔ λ_base ≲ 10⁻³ lésions/base).
- (iii) réparable / (iv) viable : QUALITATIFS uniquement ; cohérence d'ordre de grandeur
  avec Thiel et al. 2014 (53 % récupéré / 35 % fonctionnel, 118–130 °C internes, 780 s)
  — jamais présentée comme validation.
- TROIS types de protection distingués dans toutes les analyses (revue GPT3000) :
  thermique passive (champ T via k/ρc_p) ; chimique (vitesses de dégradation à T donné) ;
  structurale (environnement protecteur maintenu pendant décomposition/carbonisation —
  test T6). Chaque gain se rapporte à UN type, sans double comptage.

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
  plan ADN ; CONVENTION EXPLICITE : x_DNA = x_M (épaisseur de matrice = distance
  surface–ADN) ; G1 = géométrie de référence pour isoler les mécanismes, PAS une
  représentation générale de la structure des chondrites. L ≥ max(20 mm, 3×d50).
  Composite (lithopanspermie) :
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
| T5 | balayage ε ∈ [0,3 ; 0,9] à matrice fixée | R1 via ε de surface UNIQUEMENT (pas de transport radiatif interne dans le modèle) | d50(ε) |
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

## 10. Décisions D1–D6 — VALIDÉES (revue croisée DS3000 + GPT3000, 2026-12-11)
- D1 VALIDÉE : témoin M0 = matrice inerte à (k,ρc_p) de la mélanine, présenté comme
  témoin NUMÉRIQUE contrefactuel (pas un matériau réel).
- D2 VALIDÉE : géométrie nominale G1, convention x_DNA = x_M explicite ; G2/G3 en sensibilité.
- D3 VALIDÉE : M3 = mélanine + montmorillonite 50/50 vol. = SCÉNARIO exploratoire, PAS une
  composition représentative d'une chondrite ; balayage 25–75 % ; couplage
  montmorillonite–eau non modélisé (bornes hydriques uniformes).
- D4 VALIDÉE AVEC PRÉCISION (GPT3000) : la CM2 contient déjà de l'IOM natif → PAS de
  double comptage : M5b = CM2 entière ; M4 = fraction minérale + IOM natif (fraction
  organique ~1–3 % masse à confirmer) ; M3b = composite exploratoire explicite.
- D5 VALIDÉE : pH 5,0 = borne UNIQUEMENT en phase humide (pas de pH défini à sec),
  sans pondération probabiliste.
- D6 VALIDÉE AVEC MODIFICATION : seuils CONVENTIONNELS de détectabilité moléculaire
  (10⁻⁶/10⁻⁴) ; la LOD expérimentale dépend du nombre de copies → fixée par le protocole.

## 11. Consolidations issues de la revue GPT3000 (2026-12-11)- Priorité 1 — cinétiques ADN : K1 (dépuration) et K2 (SSB) = deux familles distinctes,
  jamais calibrées l'une sur l'autre ; comptage f_purine explicite ; paire (Ea_d, A_d)
  NON consolidée → bande d'incertitude. FAIT (§3 v2).
- Priorité 2 — pas de double comptage organique dans les composites CM2. FAIT (§1 : M4/M5b).
- Priorité 3 — séparation protection thermique passive / chimique / structurale. FAIT (§4).
- Stratégie de publication : article construit sur le NIVEAU 2 (résultat moléculaire à T
  identique), Niveau 1 = socle quantitatif, Niveau 3 = ouverture astrobiologique prudente.
  Question pivot : « Can organic matrices preserve molecular biological information
  during atmospheric re-entry? » — détection ≠ viabilité, jamais assimilées.

## 12. Arbitrage fin de Phase 3 (revue GPT3000, 2026-12-13) — VERROUILLÉ
- Q1 : dry_b = branche cinétique de référence ; wet et dry_a = sensibilités extrapolées
  (jamais « prédictions validées »). La pondération MC ne reflète PAS cette hiérarchie
  → ensemble conditionnel dry_b séparé (fait : ext5, M1 q50 = 8,38 [7,15, 9,41] mm ;
  M3 6,53 ; M3b 6,88).
- Q2 : dépendance géométrique = DOUBLE résultat principal ; réserve 1-D (pas de
  contournement 3-D) placée IMMÉDIATEMENT après le résultat, pas en note.
- Q3 : e_AP = 0,5 nominal conventionnel (pas une mesure de blocage) ; 0,1/1,0 en SI.
- Q4 : F_ads (littérature DNase) = hypothèse exploratoire, EXCLUE du nominal et des
  conclusions quantitatives centrales ; le gain −2,11 mm = borne conditionnelle.
  F_hyd (hygroscopie) = borne délétère exploratoire, même traitement.
- Q5 : Monte-Carlo = « ensemble de scénarios pondéré illustratif » ; fréquence simulée
  ≠ probabilité expérimentale ; présentation : (A) scénarios séparés, (B) enveloppe de
  sensibilité (pas un intervalle de confiance), (C) agrégation pondérée en SI.
- Q6 : T6 = « dans le modèle à géométrie fixe SANS ablation, la carbonisation augmente
  la profondeur létale sur toute la gamme testée » ; PAS de conclusion universelle ;
  détails Kissinger/balayages/bilan (clôture ~16 % non « satisfaisante », écart
  documenté ≈ enthalpie volatils) en SI.
- Q7 : 5 figures principales (1 framework/géométries ; 2 profils M1 vs M5b ; 3 cartes
  S_DNA ; 4 dalle vs poche ; 5 modes G1/G2/G3) + tableau synthétique texte principal ;
  SI-1..SI-10 ; valeurs S ≈ 1 rapportées NON arrondies avec T_plane (fait : M1
  S_1kb = 0,99999882 à T_plane = 323,1 K, q=500, d_S=0).
- Cross-check FiPy : « independent numerical cross-check with a documented residual
  discrepancy » (0,245 %), PAS « validation conforme au critère 0,1 % ».
- Message central (EN, pour Conclusions) : « Melanin-containing matrices are not
  universally effective thermal shields. Their protective performance depends strongly
  on geometry, thermal boundary conditions, and DNA incorporation mode. Although
  mineral-rich matrices perform better in semi-infinite configurations, melanin-rich
  pockets can provide substantial protection when embedded behind metallic shielding.
  Potential chemical protection through adsorption remains hypothetical, while matrix
  carbonization is detrimental in the present non-ablating model. »
