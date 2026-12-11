# MELANIN-DNA (Article 2) — Paramètres consolidés — v2 (2026-12-11, valeurs mesurées intégrées)
# Statuts : [V] vérifié / source primaire ; [S] scénario de cette étude ;
# [Vérif.] drapeau ouvert (PDF à consulter) ; [B] borne (pas de mesure directe).
# Règle : « Conservateur » toujours défini par rapport à une grandeur précise.
# Référence socle (LECTURE SEULE) : /home/cmtro/reentry-bio/thermal_conventions_v2.md (v2.3).

## 1. Forçage thermique — hérité de l'Article 1 (réutilisé en méthode et en convention, pas en valeurs de matériaux)
| Paramètre | Valeur | Statut |
|---|---|---|
| Flux incident effectif q_inc(t) | gaussien : q_peak·exp(−((t−45)/15)²), t ∈ [0, 90 s] ; q_peak ∈ [100, 500] kW/m² | [V] Article 1 |
| CL surface (Robin grise) | −k ∂T/∂x = ε·q_inc − εσ(T_s⁴ − T_amb⁴) ; ε = 0,8 ; T_amb = 293,15 K | [V] Article 1 |
| Ablation | non modélisée → sur-estime T_int → sous-estime S_DNA (direction conservative documentée) | [V] Article 1 |
| L1 / L2 | convolution semi-infinie / conduction implicite (NumPy+FiPy), cross-verification, bilan énergétique, convergence | [V] Article 1 (méthode) |
| Domaine | L = 60 mm nominal ; L ≥ 3×d50 maximal | [V] Article 1 (méthode) |

## 2. Matrice protectrice (mélanine / IOM-analogue / minéraux)
| Paramètre | Valeur / plage | Source | Statut |
|---|---|---|---|
| Mélanine électropolymérisée (pellet) : ρ = 1,43 g/cm³ ; k = 0,106 W/m/K ; c_p = 250 J/kg/K ; α = 2,96×10⁻⁷ m²/s | mesurés (Table I) | de Albuquerque et al. 2005, Appl. Phys. Lett. 87, 061920 (doi 10.1063/1.2009833) | [V] — cohérence k=ραc vérifiée (0,1058 ≈ 0,106) |
| ρc_p mélanine = 0,357 MJ/m³/K ; gap optique 1,70 eV | dérivé | idem | [V] |
| Mélanine Sepia / IOM : thermophysique non mesurée → Monte-Carlo autour des valeurs ci-dessus (±2–3× sur k et c_p) | bornes | — | [S] |
| CM2 (Murchison, Murray, Cold Bokkeveld, NWA 7309, Jbilet Winselwan) : κ(300 K) = 0,5 (Murchison) à <1,2 W/m/K (groupe) ; c_p(300 K) = 681–859 J/kg/K ; ρ = 2040–2320 kg/m³ ; porosité 15–26 % | mesurés (Fig. 3, Tables 1 et 3) | Opeil et al. 2020, MAPS, doi 10.1111/maps.13556 | [V] — c_p(300 K) calculés depuis les fits polynomiaux publiés (Table 3) |
| k_eff du composite | bornes Wiener série/parallèle ; Maxwell si inclusions dispersées | — | [S] |
| Composition (f_mel, f_min, porosité φ) | scénarios à définir (Phase 2, P6–P7) | — | [S] |
| État hydrique | sec (nominal, intérieur du fragment) ; humide (borne) | hérité Article 1 | [S] |
| Mode d'incorporation de l'ADN | couche superficielle / inclusions dispersées / film adsorbé sur minéral — à trancher Phase 2 | — | [S] |

Note d'Ischia et al. 2021 (PLR 37:65–93) : l'analogie IOM ↔ mélanine porte sur les **allomélanines** (non azotées, dérivées DHN/naphtols, bactéries/champignons), PAS sur l'eumélanine (azotée, dérivée tyrosine). Proxies de matrice à inclure : eumélanine synthétique (standard, bien caractérisée) ET DHN-mélanine fongique (plus proche de l'IOM).

## 3. Cinétique de dégradation de l'ADN (covalente ; la dénaturation Tm est EXCLUE — réversible)
| Paramètre | Valeur / plage | Source | Statut |
|---|---|---|---|
| k_depur (dsDNA, pH 7,4, 70 °C) | ≈ 4×10⁻⁹ s⁻¹ par résidu purique | Lindahl & Nyberg 1972, Biochemistry 11, 3610–3618 (doi 10.1021/bi00769a018) | [Vérif. valeurs sur PDF] |
| Ea dépuration | ≈ 130 kJ/mol (≈31 kcal/mol) | idem | [Vérif.] |
| Ancre 37 °C | ≈10⁴ purines/jour/génome mammifère | Lindahl 1993, Nature 362, 709–715 | [V] |
| État sec : SSB duplex | t½ = 24 ± 2 j à 65 °C ; Ea hydrolyse ≈ identique sec/humide | Hydrolysis of DNA and its molecular components in the dry state, Bioorg. Chem., PII S1872497309001367 | [Vérif. auteurs/année] |
| État solide : cassures 70–140 °C ≈ Arrhenius ; dépurination ADN séché sous vide Arrhenius 97–180 °C | — | Bonnet et al. 2010, Nucleic Acids Res. 38, 1531–1546 (doi 10.1093/nar/gkp1060) | [V] ancre ; réf. [38] interne à identifier |
| Facteur d'hydratation F_dry = k_sec/k_humide | balayage 10⁻²–10⁻⁶ (défaut) | à dériver des ancres sec/humide | [B] |
| Facteur d'adsorption minérale f_ads | bornes 10⁻¹–10⁻³ | Cai et al. 2006, Environ. Sci. Technol. 40, 2971–2976 (DNase, pas thermique) | [B] |
| Longueurs d'amplicon L_amp | 100 bp (qPCR courte) ; 1–10 kb (long-amplicon) | protocole prospectif (Bloc 5) | [S] |
| Limite de détection LOD | 10⁻⁶–10⁻⁴ (à fixer) | protocole prospectif | [S] |
| Domaine de validité cinétique | ≤ ~180 °C (sec) ; ≤ ~100 °C (humide) ; au-delà = extrapolation Arrhenius FLAGGÉE | littérature ci-dessus | [V] |

## 4. Thermochimie et rôles de la mélanine
| Paramètre | Valeur / plage | Source | Statut |
|---|---|---|---|
| TGA : début de dégradation | ~250–300 °C | revues d'Ischia ; TGA eumélanine S. glaucescens (Sci. Rep.) | [Vérif.] |
| Résidu carboné | ≈40–55 % à 800 °C | idem | [Vérif.] |
| Rôle radicalaire (antioxydant) | documenté en thermo-oxydation | Shanmuganathan et al. 2012, Macromolecules 45 (doi 10.1021/ma202170n) | [V] qualitatif |
| Rôles à départager (P6) | (i) screening optique ; (ii) thermophysique k/c_p/carbonisation ; (iii) piégeage de radicaux ; (iv) chimie de dégradation — y compris possiblement pro-oxydant | tests discriminants Phase 2 | [S] |

## 5. Métriques — VERROUILLÉES (validées utilisateur 2026-12-11)
- S_amp(d,t) = exp(−λ(t)·L_amp) ; λ = ∫ k_depur(T) dt [lésions/base] ; modèle de Poisson (1 lésion ⇒ amplicon non amplifiable).
- Niveaux : (i) détectable ⇔ S_amp(100 bp) ≥ LOD ; (ii) chimiquement intact ⇔ S_amp(1 kb) > 0,5 ET fraction de bases intactes > 0,999 (ordres à valider) ; (iii) réparable, (iv) viable : qualitatifs.
- Protection : PF(T) = k_inert/k_matrice à même T(x,t) ; Δd50 = d50(matrice) − d50(témoin inerte) à (q, blindage) fixés. Gain thermique passif ≠ gain chimique local (jamais additionnés).

## 6. Reste ouvert (drapeaux)
- ✅ P1 CLOS (2026-12-11) : aucune publication primaire « eumélanine dans les chondrites » n'existe (Crossref complet + filtre Nature Communications + communiqués CfA + couverture russe : rien). Annonce de presse jugée non fiable, NON citée. Formulation verrouillée : IOM « melanin-like » (d'Ischia et al. 2021, Phys. Life Rev. 37, 65–93, doi 10.1016/j.plrev.2021.03.002).
- 🟡 PDF restants à obtenir : Lindahl & Nyberg 1972 (Biochemistry 11:3610–3618) — confirmer k(70 °C) ≈ 4×10⁻⁹ s⁻¹ et Ea ≈ 130 kJ/mol ; un papier TGA de mélanine (début de dégradation ~250–300 °C, résidu carboné) ; optionnel : Greer & Zamenhof 1962 (J. Mol. Biol., pages exactes).
- 🟢 Monte-Carlo : corréler ln A vs Ea (compensation cinétique) ; distributions de F_dry, f_ads, ε, q.
