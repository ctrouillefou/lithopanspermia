# MELANIN-DNA (Article 2) — Paramètres consolidés — v3 (2026-12-11 : Lindahl confirmée, TGA mesurés, ancres expérimentales)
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
| k_depur (dsDNA NATIF, pH 7,4, 70 °C, tampon physiologique Mg²⁺) | 4×10⁻⁹ s⁻¹ par résidu purique | Lindahl & Nyberg 1972, Biochemistry 11, 3610–3618 (doi 10.1021/bi00769a018) — valeur de l'abstract/discussion, confirmée sur PDF source | [V] |
| Ea dépuration | 31 ± 2 kcal/mol ≈ 130 ± 8 kJ/mol | idem | [V] |
| Sensibilité pH | pH 5,0 (70 °C) → k ≈ 3,8×10⁻⁷ s⁻¹ (~95× plus rapide) | idem | [V] — borne « acide » du Monte-Carlo |
| ADN dénaturé (simple brin) | ~4× plus rapide que le duplex natif | idem | [V] — la dénaturation sèche réversible (Bonnet 2010) n'entre PAS dans ce facteur tant qu'aucune lésion covalente |
| Ancre 37 °C | ≈10⁴ purines/jour/génome mammifère | Lindahl 1993, Nature 362, 709–715 | [V] |
| État sec : SSB duplex | t½ = 24 ± 2 j à 65 °C ; Ea hydrolyse ≈ identique sec/humide | Marrone & Ballantyne 2010, Forensic Sci. Int. Genet. 4, 168–177 (doi 10.1016/j.fsigen.2009.08.007) | [V] |
| État solide : cassures 70–140 °C ≈ Arrhenius ; dépurination ADN séché sous vide Arrhenius 97–180 °C | — | Bonnet et al. 2010, Nucleic Acids Res. 38, 1531–1546 (doi 10.1093/nar/gkp1060) — source des données 97–180 °C : Vilenchik 1989 (Int. J. Radiat. Biol. 56, 685–689, réf. [38] de Bonnet) | [V] ancre |
| Dépuration par la chaleur, solution ET état sec in vacuo : ~30 purines/molécule libérées à l'état sec ; **Ea_sec ≈ 19 kcal/mol (~80 kJ/mol) vs 28 kcal/mol en solution** | mesurés | Greer & Zamenhof 1962, J. Mol. Biol. 4, 123–141 | [V] — l'état sec a SA PROPRE cinétique (Ea plus basse) |
| Facteur d'hydratation F_dry = k_sec/k_humide | balayage 10⁻²–10⁻⁶ (défaut) ; à réévaluer en croisant Ea_sec ≈ 80 kJ/mol (Greer 1962) et les ancres Marrone 2010 | à dériver des ancres sec/humide | [B] |
| Facteur d'adsorption minérale f_ads | bornes 10⁻¹–10⁻³ | Cai et al. 2006, Environ. Sci. Technol. 40, 2971–2976 (DNase, pas thermique) | [B] |
| Longueurs d'amplicon L_amp | 100 bp (qPCR courte) ; 1–10 kb (long-amplicon) | protocole prospectif (Bloc 5) | [S] |
| Limite de détection LOD | 10⁻⁶–10⁻⁴ (à fixer) | protocole prospectif | [S] |
| Domaine de validité cinétique | ≤ ~180 °C (sec) ; ≤ ~100 °C (humide) ; au-delà = extrapolation Arrhenius FLAGGÉE | littérature ci-dessus | [V] |

## 4. Thermochimie et rôles de la mélanine
| Paramètre | Valeur / plage | Source | Statut |
|---|---|---|---|
| TGA eumélanine microbienne (EuM-NPs, S. glaucescens) — 5 étapes 32,5→800 °C : −7,94 % (32,5–90,25 °C, eau adsorbée → confirme l'hygroscopie, pic 77,43 °C) ; −6,50 % (90,25–224,37 °C) ; **−20,77 % (224,37–377,11 °C, squelette polymérique, pic 319,72 °C)** ; −18,97 % (377,11–658,65 °C) ; −14,07 % (658,65–800 °C, décarboxylation) | mesurées | El-Naggar et al. 2026, Sci. Rep. 16, 27380 (doi 10.1038/s41598-026-65150-y) | [V] |
| Résidu à 800–1000 °C | 31,76 % à 800 °C (EuM-NPs) ; >37 % à 800 °C (pigments PC/4HPA-mélanine, vs eumélanine standard synthétique comparée) ; eumélanine (Streptomyces MR28) : −50 % à 692,5 °C, 15 % résidu à 1000 °C | idem ; Krishnan et al. 2026, J. Biol. Eng. 20, 126 (doi 10.1186/s13036-026-00710-4) ; Rudrappa et al. 2022, Microbiol. Res. 263, 127130 (réf. [62] d'El-Naggar) | [V] |
| Stabilité en solution | absorbance stable 20–100 °C (2–6 h) | El-Naggar et al. 2026 | [V] |
| Hygroscopicité de l'eumélanine | documentée → risque d'hydratation locale de l'ADN incorporé (effet potentiellement DÉLÉTÈRE sur la dépurination — à tester) | Di Mauro, Rho & Santato 2021, Nat. Commun. 12, 3167 (doi 10.1038/s41467-021-23227-4) | [V] qualitatif |
| Rôle radicalaire (antioxydant) | documenté en thermo-oxydation | Shanmuganathan et al. 2012, Macromolecules 45 (doi 10.1021/ma202170n) | [V] qualitatif |
| Rôles à départager (P6) | (i) screening optique ; (ii) thermophysique k/c_p/carbonisation ; (iii) piégeage de radicaux ; (iv) chimie de dégradation — y compris possiblement pro-oxydant | tests discriminants Phase 2 | [S] |

## 5. Métriques — VERROUILLÉES (validées utilisateur 2026-12-11)
- S_amp(d,t) = exp(−λ(t)·L_amp) ; λ = ∫ k_depur(T) dt [lésions/base] ; modèle de Poisson (1 lésion ⇒ amplicon non amplifiable).
- Niveaux : (i) détectable ⇔ S_amp(100 bp) ≥ LOD ; (ii) chimiquement intact ⇔ S_amp(1 kb) > 0,5 ET fraction de bases intactes > 0,999 (ordres à valider) ; (iii) réparable, (iv) viable : qualitatifs.
- Protection : PF(T) = k_inert/k_matrice à même T(x,t) ; Δd50 = d50(matrice) − d50(témoin inerte) à (q, blindage) fixés. Gain thermique passif ≠ gain chimique local (jamais additionnés).

## 6. Reste ouvert (drapeaux)
- ✅ P1 CLOS (2026-12-11) : aucune publication primaire « eumélanine dans les chondrites » n'existe (Crossref complet + filtre Nature Communications + communiqués CfA + couverture russe : rien). Annonce de presse jugée non fiable, NON citée. Formulation verrouillée : IOM « melanin-like » (d'Ischia et al. 2021, Phys. Life Rev. 37, 65–93, doi 10.1016/j.plrev.2021.03.002).
- 🟡 Sources non identifiées (ne PAS utiliser en l'état) : « étude brésilienne 2025 DOPA-mélanine (pic 200 °C, 95,41 % perte à 800 °C) » — sans référence primaire ; « BioNanoScience 2026 Sepia pharaonis » — abstract payant, PDF à obtenir.
- Ancres expérimentales intégrées (session 5) : Thiel et al. 2014 (PLoS ONE 9:e112979 — ADN plasmidique 53 % récupéré / 35 % fonctionnel après vol TEXUS-49, 118–130 °C internes) ; Onofri et al. 2018 (Life 8:23 — ADN de champignons mélanisés détectable par PCR après 1,5 an ISS — contexte radiatif, NON transposé au thermique).
- 🟢 Monte-Carlo : corréler ln A vs Ea (compensation cinétique) ; distributions de F_dry, f_ads, ε, q.
