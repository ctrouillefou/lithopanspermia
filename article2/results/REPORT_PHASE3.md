# MELANIN-DNA — Rapport Phase 3 (3A + 3B) — statut : résultats numériques vérifiés, NON validés par l'utilisateur
Généré 2026-12-11 — scripts : article2/melanin_dna_level1.py, melanin_dna_1d.py,
melanin_dna_phase3a.py, melanin_dna_phase3b.py. Sorties : results/phase3a_*.csv, phase3b_*.

## 1. Vérification (cohérence numérique — niveau 1 des conclusions)
- Chaîne cinétique : S_100bp(wet, 121 °C/90 s) = 0,9968 (attendu 0,997) ; S_1kb = 0,9682 (0,969).
- Hiérarchie L1/L2 : min ΔT = −0,01 K (T_L1 ≥ T_L2 vérifiée) ; L1 = borne LÂCHE pour les
  matrices à faible ρc_p (d50 L1 = 12,02 vs L2 = 8,26 mm) — L1 réservé aux références.
- Convergence : maillage 100–800 (d50 stable 0,01 mm), dt 0,01–0,1 s, domaine 20/40/60 mm
  (L = 20 mm validé, y compris front maximal 10,22 mm).
- Bilan d'énergie : clôture ~0 % (précision machine).
- Monte-Carlo : erreur d'interpolation de surface ≤ 0,08 mm (< bin d'histogramme).

## 2. Comportement du modèle (niveau 2)
### 2.1 Rôle thermique de la matrice (grille 3A, d50_1kb, mm, ε=0,8)
| q (kW/m²) | M0≡M1 mélanine | M5 montmorillonite | M5b CM2 | M3_ser mél+montmo (Wiener bas) | M3b_ser mél+CM2 |
|---|---|---|---|---|---|
| 100 | 6,41 | 2,66 | 2,74 | 3,82 | 3,95 |
| 300 | 8,26 | 6,92 | 7,47 | 5,59 | 5,77 |
| 500 | 8,96 | 8,27 | 8,99 | 6,20 | 6,39 |

→ La mélanine pure est le PLUS MAUVAIS bouclier thermique par épaisseur (ρc_p ≈ 0,36 MJ/m³/K :
surface ≈1450 K à 300 kW/m², 66–88 % du flux réémis, mais couche létale profonde).
→ Les composites à la borne de Wiener SÉRIE (k bas + ρc_p minéral) sont les meilleurs mélanges.
→ Témoin M0 ≡ M1 vérifié : le gain éventuel de la mélanine est à chercher dans la CHIMIE.

### 2.2 Branches cinétiques (d50_1kb, M1, mm)
| q | wet (Ea 129,7) | dry_a (Ea 79,5) | dry_b (Ea 129,7, ancré 65 °C) |
|---|---|---|---|
| 100 | 6,41 | 5,26 | 7,11 |
| 300 | 8,26 | 7,18 | 8,87 |
| 500 | 8,96 | 7,91 | 9,55 |

→ L'état sec n'est PAS uniformément protecteur : dry_a (Ea bas) = le plus létal ; dry_b ≈ humide.

### 2.3 Statut d'extrapolation (résultat d'honnêteté)
- Fronts humides : T_front ≈ 446–464 K → 100 % au-delà du domaine aqueux documenté (≤ ~100 °C).
- Fronts dry_a : 492–517 K → 100 % extrapolés.
- Fronts dry_b : 420–438 K (147–165 °C) → SEULE branche dans un régime cinétique documenté
  (dépuration ADN séché sous vide 97–180 °C, Vilenchik 1989).
→ Hiérarchie de présentation proposée : dry_b = principal (régime documenté) ; wet/dry_a =
scénarios de sensibilité extrapolés — symétrique de la hiérarchie wet/dry de l'Article 1.

### 2.4 Tests chimiques T1/T7 (M1, wet, q=300, référence d50_1kb = 8,26 mm)
| Facteur | Valeur | Δd50 (mm) |
|---|---|---|
| F_ads (adsorption) | 0,1 / 0,01 / 0,001 | −0,68 / −1,38 / −2,11 (protecteur, saturant) |
| F_hyd (hygroscopie) | 10 | +0,67 (délétère) |
| e_AP (blocage amplicon) | 0,1 / 1,0 | −0,47 / +0,20 (sensibilité faible) |

→ Le gain chimique POTENTIEL maximal (F_ads = 10⁻³ : −2,1 mm) est du même ordre que le
désavantage thermique de la mélanine vs minéral à q=300 (+0,8 mm) mais nettement inférieur
au désavantage à q=100 (−3,7 mm) : la protection chimique ne peut pas compenser partout le
coût thermique. Question Niveau 2 posée quantitativement.

### 2.5 Monte-Carlo (M1, N=20 000 ; ε~triang(0,5;0,8;0,95) ; q~logU[100,500] ; 5 scénarios
cinétiques corrélés pondérés 0,50/0,20/0,20/0,05/0,05 — poids DÉCLARÉS)
| Scénario | P(d50=0) | q50 [q5,q95] (mm) | Fronts extrapolés |
|---|---|---|---|
| A wet nominal | 0,000 | 7,78 [6,46, 8,81] | 100 % |
| B wet alt-tampon (Ea 121,3) | 0,000 | 7,55 [6,22, 8,62] | 100 % |
| C dry mix (K1/K2 50/50) | 0,000 | 8,16 [6,94, 9,22] | 0 % |
| D wet + adsorption (F_ads=10⁻²) | 0,000 | 6,39 [4,93, 7,50] | 100 % |
| E wet + hygroscopie (F_hyd=10) | 0,000 | 8,49 [7,23, 9,47] | 100 % |

→ P(d50=0) = 0 partout : dans le domaine (ε, q) exploré, une couche létale ≥ ~5 mm se
développe toujours dans la matrice mélanine pour l'amplicon 1 kb. La dispersion dominante
est le scénario cinétique (6,4–8,5 mm), puis ε/q (±1,2 mm). Analyse de scénarios, PAS une
propagation de probabilités expérimentales.

## 3. Plausibilité physique (niveau 3 — à discuter, pas validée)
- Cohérence avec Thiel et al. 2014 : leur ADN plasmidique (fonctionnel à 35 % après
  118–130 °C/780 s dans des rainures) est qualitativement compatible avec des fronts
  d'amplicon de l'ordre du mm derrière des micro-blindages, mais leur géométrie (film mince
  dans des rainures métalliques) n'est pas reproduite par le modèle — comparaison
  qualitative uniquement.
- Limites maintenues : ablation non modélisée (direction conservative), cinétiques
  extrapolées (cf. 2.3), F_ads/F_hyd = hypothèses bornées, propriétés thermophysiques des
  composites = bornes de Wiener (pas de mesures), pH 5 non inclus (borne à part).

## 4. Prochaines étapes
- Fig. 2 (profils T(x,t) M1 vs M5b), Fig. 3 (cartes S_DNA), Fig. 4 (départage des rôles),
  Fig. 5 (Monte-Carlo) — données disponibles dans results/.
- Extension : composites (M3/M3b bornes Wiener au MC), géométrie G2/G3, couplage pyrolyse
  matrice (M_matrix → k/ρc_p), scénario composite acier + poche matricielle.
- Revue GPT3000 du rapport consolidé avant rédaction.

## 5. Extension 3 — couplage pyrolyse de la matrice (carbonisation, T6)
Script : melanin_dna_char.py (solveur couplé : k(x,t), ρc_p(x,t), conductances
harmoniques ; calage Kissinger du pic TGA à 592,9 K vérifié ; régression
coupled=False = 8,26/8,96 mm identique à 3A).
- Résultat T6 : la carbonisation AUGMENTE la profondeur létale — d50_1kb passe de
  8,26 → 10,87 mm (q=300) et 8,96 → 12,08 mm (q=500) avec le char par défaut
  (k_char = 2,36×k_vierge, χ_char = 0,32). Couche carbonisée jusqu'à ~8 mm.
- Balayage des propriétés du char (k_char 1,34×–3,04× ; ρc_p,char 0,5–1,0×) :
  d50 = 9,0–11,9 mm, TOUJOURS pire que le non-couplé (8,26 mm) ; ρc_p,char ≈ sans effet.
  → Dans le modèle à géométrie constante SANS ablation, la « protection structurale »
  par le char ne protège PAS : le char plus conducteur fait pénétrer la chaleur.
  L'ablation (non modélisée, sens conservatif) pourrait inverser ce signe — question ouverte.
- Bilan : clôture ~16 % (couplé) — écart ≈ enthalpie des volatils estimée (0,21–0,28 MJ/m²).

## 6. Extension 1 — composites M3/M3b au Monte-Carlo (bornes de Wiener)
Script : melanin_dna_ext1.py. k_eff ~ U[série, parallèle] (microstructure non
informative, choix DÉCLARÉ) ; ρc_p additif ; UN passage thermique par point calcule
les 5 scénarios cinétiques ; surface 3-D (8×6×3), interpolation trilinéaire
(|err| ≤ 0,18 mm), N=20000 par composite.
- M3 (mélanine+montmorillonite 50/50) : q50 global = 5,97 [4,01, 8,01] mm ;
  M3b (mélanine+CM2 50/50) : 6,27 [4,17, 8,57] mm ; P(d50=0) = 0 dans les deux cas.
- vs M1 (mélanine seule, 3B) : q50 ≈ 7,78 mm → les composites à 50/50 réduisent la
  profondeur létale de ≈1,5–1,8 mm sur tout le domaine MC, malgré le k_eff échantillonné
  jusqu'à la borne parallèle (> k_mel) : le doublement de ρc_p domine. L'ordre des
  scénarios (D adsorption < A/B < C < E hygroscopie) est conservé.

## 7. Extension 4 — composite lithopanspermique (acier + poche matricielle)
Script : melanin_dna_ext4.py (solve_char généralisé aux matériaux en couches +
masque de pyrolyse). Géométrie : acier SS d_S ∈ [0, 20] mm + poche matricielle
x_M = 5 mm + dos acier 10 mm ; plan ADN à l'arrière de la poche ; branche humide.
- Résultat principal (q=500 kW/m², d_S=0) : S_1kb au plan ADN = **1,00** (poche M1
  mélanine) et 0,92 (CM2) vs **2,2×10⁻⁴** pour l'acier pur à la même profondeur : la
  poche organique mince (faible k devant, dos acier = puits thermique) est une niche
  très efficace. Le gain marginal de la poche vs acier pur se concentre à d_S ≤ 5 mm
  et q=500 (au-delà de d_S ≈ 10 mm, l'acier seul suffit, S≈1).
- INVERSION du classement des matrices par rapport au semi-infini : dans la poche,
  la matrice à FAIBLE k (mélanine > M3_ser > CM2) protège le mieux, alors qu'en
  dalle semi-infinie c'était le ρc_p élevé des minéraux qui gagnait → dépendance
  géométrique du mécanisme (à rapporter explicitement).
- Interaction T6 : pyrolyse de la poche → T_plane +20 K (323→345 K à d_S=0) mais
  S_1kb reste 1,0000 — effet délétère réel mais non létal dans cette configuration.
- Limites AFFICHÉES : géométrie 1-D en couche pleine largeur (pas de contournement
  3-D de la chaleur autour d'une poche encastrée — réduirait la protection) ;
  ablation non modélisée (conservative sur T) ; cas acier-pur létaux à q=500 = régime
  extrapolé ; cas protégés (T_plane ≤ 345 K) = régime documenté.

## 8. Extension 2 — modes d'incorporation G1/G2/G3
Script : melanin_dna_ext2.py (solve_char + F_ads). Poche x_M = 5 mm (M1/M3_ser/M5b),
d_S ∈ {0, 5} mm, q ∈ {300, 500}, humide. G1 = plan arrière ; G2 = dispersion uniforme
(moyenne volumique, micro-environnement par grain NON résolu) ; G3 = adsorbé
(F_ads = 10⁻², littérature DNase — hypothèse affichée) aux positions f = 0,5/0,8.
- Résultat (q=500, d_S=0) : S_1kb = 1,00 (G1, M1) vs 0,11 (G2 dispersé, M1) vs
  0,00 (G3 mi-poche, F_ads=10⁻²) vs 7,8×10⁻³–0,68 (G3 f=0,8 : M1 ≪ M3_ser 0,68) ;
  CM2 : G1 = 0,92, G2 = 0,05. → le MODE D'INCORPORATION change S_1kb d'un facteur
  ≥ 10³ à matrice et scénario thermique identiques ; G1 (tout l'ADN au fond) est le
  meilleur cas, G2 (réaliste pour ADN « incorporé ») donne les moyennes 0,05–0,13
  (d_S=0) et 0,32–0,40 (d_S=5) ; l'adsorption ne sauve pas les positions mi-poche au
  flux maximal mais aide nettement près du fond pour les composites minéraux (0,68).

## 9. Complément de vérification — cross-check FiPy
melanin_dna_1d_fipy.py (protocole Article 1, FiPy 4.0.3 local) : accord NumPy/FiPy
sur d50_1kb = 0,245 % (8,260 vs 8,280 mm, M1 q=300, nx=400/dt=0,05). Écart > critère
Article 1 (≤0,1 %) attribué au traitement demi-cellule de la CL Robin (O(dx)) amplifié
par la dépendance quasi-exponentielle des dégâts ADN aux températures de surface
élevées (~1450 K) des matrices à faible ρc_p (le cas métallique d'Article 1 restait
≤430 K). Le front NumPy est convergé en maillage (8,26 mm stable sur 100–800) ;
l'écart résiduel (0,02 mm, < 2 % de maille) est documenté — cross-verification
acceptée avec cette note, pas de démonstration d'erreur d'implémentation.

## 10. Synthèse pour revue GPT3000 (questions ouvertes)
- Q1 : traitement de la branche sèche (bande dry_a/dry_b + allocation) : présentation
  principale ou sensibilité (symétrique du dry heat d'Article 1) ?
- Q2 : la dépendance géométrique du classement des matrices (mélanine pire en dalle
  semi-infinie, meilleure en poche) est-elle convaincante en double résultat principal ?
- Q3 : e_AP faiblement influent (±0,2–0,5 mm) → fixer e_AP = 0,5 sans justification
  supplémentaire ?
- Q4 : F_ads issu de la littérature DNase appliqué au thermique — scénario acceptable
  ou à retirer/reformuler ?
- Q5 : poids MC 0,50/0,20/0,20/0,05/0,05 — choix de scénario acceptable ?
- Q6 : conclusion T6 (char non protecteur) assez robuste pour le texte principal
  malgré les défauts [B] des propriétés du char ?
- Q7 : répartition texte principal / SI (quelles figures, quels résultats).

## 11. Arbitrage GPT3000 (fin de Phase 3, 2026-12-13) — INTÉGRÉ
- Verdict : passer à la rédaction avec les arbitrages Q1–Q7 (dry_b référence ;
  dépendance géométrique = double résultat principal avec réserve 1-D immédiate ;
  e_AP=0,5 nominal ; F_ads/F_hyd exploratoires hors nominal ; MC = ensemble
  illustratif, agrégation en SI, vocabulaire « fréquence simulée » ; T6 conditionnel ;
  5 figures principales + T2 synthétique ; SI-1..SI-10 ; FiPy = « cross-check avec
  écart documenté », pas validation ; valeurs S≈1 non arrondies avec T_plane).
- Trois points traités avant rédaction : (1) cohérence branche de référence ↔ MC :
  FAIT — ensemble conditionnel dry_b (ext5 : M1 q50 = 8,38 [7,15, 9,41] mm ; M3 6,53 ;
  M3b 6,88) ; (2) statut chimie : formulation « hypothèse conditionnelle » verrouillée ;
  (3) interprétation poche : bénéfice = blindage + faible k + position ADN (pas une
  propriété universelle de la mélanine) — verrouillé.
- Valeurs non arrondies de la poche produites : M1 S_1kb = 0,99999882 (T_plane 323,1 K,
  q=500, d_S=0) ; M3_ser 0,99999763 (332,4 K) ; M5b 0,91945177 (426,7 K).
- Livrable suivant : plan détaillé section par section (cadrage/plan_article2_v1.md) —
  rédaction uniquement après validation utilisateur.
