# Farey — Pass 2A: verification and provenance ledger

This ledger is separate from the manuscript. Archive names below identify the supplied research materials, not labels to be retained in the article. The four source PDFs and the approved editorial plan were cross-checked against the archived code and recorded outputs. No unverified values from the omitted, non-matched laser cohort are used.

## 1. Checks performed for this pass

| Material | Verification performed in this pass |
|---|---|
| `Annexe_Farey_V1.zip` | Re-executed `farey_note_v1_audit.py --detail`; its entire stdout is byte-identical to `resultats_statiques.txt` (360 thresholds, 36 independent triangulations). Re-executed the ejection-peak interval calculation with division by sqrt(3) before rounding. Re-executed `certifier_8541.py`; it returned R8541. |
| `Annexe_lampe_active_V2.zip` | Re-executed `farey_active_lamp_v2.py --walks 150 --steps 22 --probes 7`; the six-policy results, cusp diagnostic and refreshed-probe control match the archived JSON exactly, ignoring runtime and output-path metadata. |
| `Annexe_reproductible_Farey_V3.zip`, `bancs_V2/` | Re-executed `v3_bandes.py`; resulting JSON is byte-identical to `v3_bandes.json`. Re-executed `controle_intervalles_v3.verify_observations` on the five matched policies' recorded trajectories; all interval verification summaries match the archive exactly. Recomputed the pooled CF statistics from the certified prefixes and the opening counts from the cost arrays. Checked the budget-sweep seed metadata and independently recomputed its stored prefix pools, digit counts and geometric means. |
| `Annexe_reproductible_Farey_V3.zip`, `laser_mobilite_fixe/` | Re-executed `controle_budget_universel.py`; its JSON is byte-identical to `budget_universel.json`, including the exact target strings, all tube enclosures and the initial-cell certificate. |
| `Annexe_reproductible_Farey_V3.zip`, `test_1D/` | Compared all 468 Farey window records in `v3_controle_terrain.json` against the independent denominator-sweep results `v3_brut_denominateurs.json`; every V, E and crossing bit agrees. Recomputed totals and Euler counts on all four terrain logs, using `v3_temoin_emboite.json` for the persistent terrain. |

Scope: a re-audit at recorded centres is not a replay of every intermediate candidate score or a proof that every floating-point departure or tie decision equals its real-arithmetic counterpart. The matched laser simulator and nine-budget simulator were not rerun from scratch in this pass; their archived scripts, realized paths/statistics and available certificates were checked as stated above. No new empirical benchmark is claimed.

## 2. Specifically requested provenance checks

### Matched hybrid: 1,058/1,080

Source: `Annexe_reproductible_Farey_V3.zip::bancs_V2/controle_laser_apparie_v3.json`, key `verification_intervalles.hybride` (and `modes.hybride`).

| Block | Open at B=40.5 | States |
|---|---:|---:|
| t=0,...,11 | 338 | 360 |
| t=12,...,35 | 720 | 720 |
| t=0,...,35 | 1058 | 1080 |

The interval verifier was rerun on all five recorded cohorts; the reproduced summary contains these exact integers. Each cohort supplies 1,080 recorded centres and 1,440 independent triangulations with Euler at the two deep-block test budgets. Thus the retained matched cohort has 5,400 cost checks, 7,200 triangulations and 150 terminal-prefix checks. These are separate from totals including the omitted non-matched cohort.

### Seeds and score tuples

- Seed 617: `bancs_V2/controle_budget_v3.py`, `tie_rng = random.Random(617)` and `bancs_V2/balayage_budget_v3.json`, `tie_seed: 617`. The shared starts use seed 42. The nine realized M0 values are 79, 99, 132, 165, 198, 232, 265, 298, 364. The recorded prefix pools were checked against their summary counts and geometric means.
- Seeds 431 and 712: `bancs_V2/controle_laser_apparie_v3.py`, function `tapes`, creates `random.Random(42), random.Random(431), random.Random(712)` for starts, passive increments and active tie permutations respectively. The same seeds are described in the JSON's `methode` field. The 30 initial decimal-degree strings were regenerated from seed 42 and match the archived list.
- Score tuples `(F,S,V)` and `(-F,-V)`: `Annexe_lampe_active_V2.zip::farey_active_lamp_v2.py`, function `score_candidate`. The `max_F` rule returns `(f_cnt, sh, v_cnt)`; the `min_F_seeker` rule returns `(-f_cnt, -v_cnt)`. The other active tuples are `(cr,)`, `(ratio,f_cnt)`, and `(cr,ratio,f_cnt)`, with `ratio = round(F/D,6)` if D>0, else zero. The replay matched the stored results. The separate budget sweep compares F/D as a rational number, as specified by its own script.

### Matched laser continued-fraction statistics (for the subsequent control section)

Source: `bancs_V2/controle_laser_apparie_v3.json`, `modes`, fields `chiffres_n4_ou_plus`, `egaux_1_n4_ou_plus`, `egaux_2_n4_ou_plus`, `moyenne_geom_n4_ou_plus`, `lenCF`. All 150 recorded terminal prefixes were re-certified by rational outward interval arithmetic, and these pooled statistics were recomputed from those prefixes. Length excludes a0; digit pools begin at a4.

| Policy | Mean prefix length | Digits at a4+ | Ones | Twos | Pooled geometric mean |
|---|---:|---:|---:|---:|---:|
| Passive | 8.833333 | 175 | 85 | 30 | 2.122951 |
| W=1 | 6.733333 | 112 | 62 | 20 | 2.560409 |
| W=2 | 6.700000 | 112 | 63 | 19 | 2.819321 |
| W=3 | 15.600000 | 378 | 221 | 103 | 1.431904 |
| Hybrid | 16.066667 | 392 | 253 | 87 | 1.375336 |

These are matched-cohort values, not the differently sampled laser results. No extrapolation to the limiting continued fraction is warranted.

### Exact continuum target strings (reserved for Table A3)

Source: `laser_mobilite_fixe/controle_budget_universel.py`, `TARGETS[7]`; matching `budget_universel.json`, `cibles_par_K["7"]`. The following decimal-degree strings are exact input data, not rounded approximations to unnamed targets. The upper endpoints were read from the reproduced outward-rounded tube certificates.

| Target (degrees) | Worst-level index in tube | Enclosed upper bound for reduced u |
|---|---:|---:|
| 19.41006796361501 | 1 | 83.27381808320142 |
| 33.450849871720294 | 30 | 83.58102113255599 |
| 44.477512185929925 | 32 | 84.35973406128776 |

The initial-state supremum certificate has enclosure [84.85245421536299, 84.85245421536300], 20 cells and the limiting vertex 11/4 on the cell with endpoints 14/5 and 11/4. The exact formula is 400/sqrt(3) times arctan(2sqrt(3)/9). These three K=7 targets cover the initial interval with radius 7.5 degrees and give a tube of radius ell_t/6. A finer endpoint-inclusive equispaced grid with K>=7 has nearest-probe error no larger than this tube radius; the controller is target-informed. The theorem's full upper/lower proof belongs to Section 5, not this pass.

## 3. Reduced static peak and tables

The static table is recomputed from the integer `M=` and `R` fields of the 360 reproduced threshold records, using `U_k = (pi/6) * M_req * 2^(1-k) / sqrt(3)`. There is no conversion from rounded two-decimal display values. The static budget is 100*pi/(6*sqrt(3)) = 30.22998940390363... . The periodic frequencies at B=30 use the separately verified quadratic corners.

For the 10e-degree peak, the original interval routine `audit_pic_10e` was replayed with `interval = interval.div(sqrt3)` applied before its certified display rounding to each product (not to the distance or the dyadic phase). The resulting certified rounded values are:

| Model | Continuous reduced product | Reduced product at R30 |
|---|---:|---:|
| Leading term | 28393.167765 | 15284.808914 |
| Two continued-fraction corrections | 28452.743363 | 15316.880067 |
| Full geometry | 28452.743470 | 15316.880124 |

The relative underestimate of the leading term is about 0.2094%, invariant under dividing by sqrt(3). The dyadic phase, separately certified, is 0.538327003 to nine decimals. The 13 closures are eight on the first observed plateau and five on the second. The nine-plus-four count is the counterfactual extension relative to holding the first threshold unchanged.

## 4. Editorial decisions and remaining scope

- The manuscript contains Sections 1–3 only. The continuum theorem and the coupled isolated minimum are stated in the introduction as results of the subsequent control section; their full proofs and Table A3 are reserved for the next pass.
- The Euler justification is given in Section 1.2 and a LaTeX source comment marks it for reuse in Section 6.1. The latter section is not drafted here.
- All figure blocks are intentional placeholders with captions. Figure assets are not invented or generated.
- The author field is left empty pending author details. The source is standalone for compilation (standard LaTeX packages, embedded bibliography). Compile twice with `pdflatex -interaction=nonstopmode -halt-on-error Farey_Pass_2A.tex` to resolve cross-references.
- References for the metric and porosity context were verified against the journal or bibliographic records: Jarník (1928–1929), Khintchine (1935), Bailey–Borwein–Crandall (1997), Schmidt (1965, 1966), Series (1985), Beresnevich (2015) and Urbański (2001). No prior-art priority claim is made.
