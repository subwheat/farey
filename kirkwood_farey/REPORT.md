# Loi d'ombre de Farey et lacunes de Kirkwood : rapport du premier run

*Run du 2 décembre 2026. Graine fixe 20261202. Tous les chiffres viennent de `results.json` et `gaps_table.csv`.*

## Verdict en bref

| Test | Critère pré-enregistré | Résultat | Verdict |
|---|---|---|---|
| **Kill-test 1** (largeur vs q contrôlée par k) | p(log q given k) > 0.05 → largeur perturbative | p = 0.80 (tout e), p = 0.61 (e > 0.15), non évaluable à e < 0.10 (3 lacunes) | **Déclenché**, mais avec une puissance quasi nulle (5 lacunes, corr(log q, k) = 0.94) |
| **Test 2** (profondeur aux p/q vs contrôles) | ⟨D⟩ Farey > uniforme / aléatoire | ⟨D⟩ Farey = 0.093 contre 0.142 (aléatoire), p_perm = 0.97 | **Négatif** pour q ≤ 12. Positif seulement pour q ≤ 3 (p ≈ 0.007) |
| **Kill-test 2** (quotients partiels réels vs fond lisse) | pas de différence significative → rejet de Bad | moyenne géométrique 2.121 contre 2.214, z = −8.7, p < 0.002 ; χ² p = 1.6·10⁻²⁷ | **Non déclenché** (la différence va dans le sens Bad). Une fois les 5 lacunes détectées masquées, le signal tombe à z = −2.1 |
| **Stratification en e** (ajout de Julien) | la loi en q tient-elle mieux à e < 0.1 ? | À q = 3 fixé, 7:3 (k = 4) survit à faible e (D = 0.66) alors que 8:3 (k = 5) disparaît (D = 0.03, contre 0.41 à e > 0.15) | **Non.** À faible e, c'est l'ordre k qui décide quelles lacunes existent, pas q |

Lecture d'ensemble : la position des lacunes est bien celle de rationnels p/q (c'est une identité de mécanique céleste). En revanche, rien dans ces données ne montre que **l'espacement de Farey seul** gouverne leur largeur ou leur profondeur au-delà de ce qu'explique l'ordre de résonance k. Le biais vers les petits quotients partiels existe, mais il est porté presque entièrement par les cinq lacunes classiques.

## 1. Données

- **Source :** API JPL SBDB (`sbdb_query.api`), `sb-kind=a`, `sb-ns=n` (numérotés), `sb-class=MBA`, contrainte `a ∈ [2.0, 3.5]` AU. Récupéré le 2026-12-02 à 11:40 UTC. **825 292 objets**, SHA-256 du CSV `63bbbb76…` (voir `data/mba_jpl.manifest.json`).
- **Attention :** la classe JPL « MBA » s'arrête à **a = 3.2 AU** (le reste est classé OMB). Les données couvrent donc a ∈ [2.000, 3.200] AU, soit x ∈ [2.074, 4.198]. **La 2:1 (x = 2, a = 3.28 AU) n'est pas dans l'échantillon.**
- **Fenêtre testée :** x ∈ [2.15, 3.80], soit a ∈ [2.135, 3.11] AU. Les deux bords sont exclus. Côté extérieur, c'est la coupure de classe à 3.2 AU. Côté intérieur, la frontière ν6 / Mars-crossers fait chuter la densité sans lien avec une résonance de moyen mouvement. La 4:1 (a = 2.065 AU) est donc hors fenêtre.
- **Variable :** x = n/n_J = (a_J/a)^{3/2} avec a_J = 5.2044 AU, demi-grands axes **osculateurs** (pas propres).
- **Strates d'excentricité :** e < 0.10 : 261 677 objets (e médian 0.067) ; e > 0.15 : 350 438 objets (e médian 0.195).
- **`Farey_V3.pdf` :** trouvé dans `Desktop/FAREY` et lu. J'ai repris ses définitions : hauteur du disque N(p, q) = p² − pq + q², sommets visibles q ≤ √M, exclusion |x − p/q| ≥ 1/(q√M) − 2b/M (d'où une pente −1 en q à M fixé), condition Bad q²|x − p/q| ≥ c, et statistiques « proportion de 1 / moyenne géométrique des quotients partiels, terme entier exclu ». La note décrit un modèle géométrique de faisceau sur le pavage de Farey. Elle ne contient aucune prédiction dynamique sur les astéroïdes : la transposition aux lacunes de Kirkwood est celle du brief.

## 2. Méthode de mesure des lacunes

- Histogramme en x, pas de 0.002 (≈ 690 objets par bin en moyenne), légèrement lissé (σ = 1 bin).
- **Fond lisse ρ_fond :** un premier filtre médian large (0.30 en x), puis 8 itérations d'un filtre médian de 0.12 suivi d'un lissage gaussien de 0.015. À chaque itération, les bins déprimés (< 0.85 ρ_fond, dilatés de 2 bins) sont remplacés par le fond courant, pour que les lacunes ne tirent pas le fond vers le bas.
- **Rationnels :** les 77 p/q réduits de la fenêtre avec q ≤ 12 (120 avec q ≤ 15). Ordre k = p − q.
- **Profondeur :** D = 1 − min(ρ/ρ_fond) dans un rayon de recherche min(0.012, ½ · distance au rationnel voisin de dénominateur ≤ q).
- **Demi-largeur Δx :** moitié de la FWHM de la dépression, mesurée au niveau 1 − D/2 avec interpolation linéaire. Elle vaut NaN si ce niveau n'est pas recroisé dans ±0.06.
- **Incertitude :** bootstrap de Poisson sur les comptages (300 répliques, fond recalculé à chaque réplique). Intervalle 16 à 84 %.
- **Critère de détection (les trois conditions sont requises) :**
  1. déficit de Poisson dans ±0.004 autour de p/q, avec p < 0.05/77 (Bonferroni) ;
  2. déficit intégré supérieur au seuil nul empirique, médiane + 3σ_robuste (MAD) du même déficit sur toute la fenêtre. Ce seuil vaut 0.134 pour l'échantillon complet. Il est nécessaire parce que les familles collisionnelles et les imperfections du fond donnent σ ≈ 4 %, soit le double du bruit de Poisson ;
  3. localisation : Δx < ½ · distance au rationnel voisin de dénominateur ≤ q. Une dépression plus large ne peut pas être attribuée à p/q.

  *Transparence :* les critères 2 et 3 ont été ajoutés après un premier passage avec le seul critère de Poisson. Ce passage « détectait » une dizaine de rationnels d'ordre k = 10 à 35 dans la zone « pristine » (2.83 à 2.96 AU, intrinsèquement sous-peuplée) et sur le bord intérieur de la ceinture. Les critères ont été fixés avant d'examiner les régressions du Test 1. Le Test 1 refait avec le seul critère de Poisson figure dans `results.json` (`test1_sensitivity_poisson_only`) et conduit aux mêmes conclusions.

**Lacunes détectées (échantillon complet) :** 3:1, 5:2, 7:3, 8:3, 9:4, soit exactement les lacunes classiques de la fenêtre. 11:5 n'est pas détectée (D = 0.06).

| Lacune | q | k | a (AU) | D | Δx (FWHM/2) | IC 68 % bootstrap |
|---|---|---|---|---|---|---|
| 3:1 | 1 | 2 | 2.502 | 0.996 | 0.0378 | [0.0369, 0.0386] |
| 5:2 | 2 | 3 | 2.825 | 0.979 | 0.0190 | [0.0185, 0.0195] |
| 7:3 | 3 | 4 | 2.958 | 0.748 | 0.0149 | [0.0138, 0.0166] |
| 8:3 | 3 | 5 | 2.706 | 0.197 | 0.0064 | [0.0059, 0.0074] |
| 9:4 | 4 | 5 | 3.030 | 0.221 | 0.0059 | [0.0054, 0.0064] |

## 3. Test 1 et kill-test 1 : largeur vs q, N, k

Régression de log Δx (échantillon complet, n = 5) :

| Modèle | Pente(s) | p | R² | AIC | BIC |
|---|---|---|---|---|---|
| log q | −1.33 [IC 95 % : −2.40, −0.25] | 0.029 | 0.84 | 7.5 | 6.3 |
| log N(p, q) | −0.85 [−1.35, −0.35] | 0.012 | 0.91 | 4.7 | 3.5 |
| k | −0.59 [−0.79, −0.39] | 0.003 | **0.97** | **−0.5** | **−1.7** |
| log q + k | log q : +0.16 (p = 0.80) ; k : −0.65 (p = 0.10) | | 0.97 | 1.3 | −0.3 |

- Le modèle **k seul** a le meilleur AIC et le meilleur BIC. Ajouter log q n'améliore rien (le coefficient de log q passe même de −1.33 à +0.16).
- La pente seule en log q (−1.33) est compatible à la fois avec −1 et avec −2. Avec 5 points, on ne peut pas trancher.
- **Kill-test 1 : déclenché.** p(log q given k) = 0.80 > 0.05. Selon la règle pré-enregistrée, la largeur est donc compatible avec un effet purement perturbatif (en e^k).
- **Réserve majeure :** sur les lacunes détectées, corr(log q, k) = 0.94. Le test n'a presque aucune puissance pour séparer q et k. Le verdict veut dire « aucune preuve d'un effet propre de q », pas « preuve d'absence ».
- **e > 0.15 (n = 5) :** p(log q given k) = 0.61, kill-test aussi déclenché. Ici le meilleur modèle à un paramètre est log N (AIC 0.9 contre 2.5 pour k), mais l'écart reste faible avec 5 points.
- **e < 0.10 :** seulement 3 lacunes (3:1, 5:2, 7:3). Le kill-test n'est **pas évaluable**.

**Complément, non pré-enregistré :** une régression de D sur log q et k pour les 77 rationnels, détectés ou non, donne log q : −0.23 (p = 7·10⁻⁴) et k : +0.001 (p = 0.76), R² = 0.28. Sur l'ensemble des rationnels, la profondeur décroît donc avec q à k fixé. Ce résultat est entièrement tiré par q ≤ 3. La colinéarité reste forte (corr = 0.79), et D est dominé par le bruit pour les 72 rationnels non détectés. C'est un indice à revisiter, pas un résultat.

## 4. Stratification par excentricité

| Lacune | q | k | D (e < 0.10) | D (e > 0.15) | Δx (e < 0.10) | Δx (e > 0.15) | rapport |
|---|---|---|---|---|---|---|---|
| 3:1 | 1 | 2 | 0.999 | 0.994 | 0.0259 | 0.0445 | 1.72 |
| 5:2 | 2 | 3 | 0.967 | 0.990 | 0.0129 | 0.0220 | 1.71 |
| 7:3 | 3 | 4 | 0.663 | 0.936 | 0.0166 | 0.0126 | 0.76 |
| 8:3 | 3 | 5 | **0.030** (absente) | 0.412 | n/a | 0.0098 | n/a |
| 9:4 | 4 | 5 | 0.203 (non détectée) | 0.299 | n/a | 0.0130 | n/a |

- **Résultat le plus propre du run :** 7:3 et 8:3 ont le même dénominateur q = 3. À faible excentricité, 7:3 (k = 4) reste une lacune nette, alors que 8:3 (k = 5) disparaît complètement (D = 0.03). À e > 0.15, 8:3 est bien présente (D = 0.41). À q égal, c'est l'ordre k, modulé par e, qui détermine l'existence de la lacune. C'est la signature perturbative attendue : la force de la résonance varie comme e^k. Le scénario « la loi en q tient mieux là où e^k s'effondre » n'est **pas** observé. À faible e, ce sont les lacunes d'ordre élevé qui s'effacent, quel que soit leur q.
- Les largeurs augmentent avec e pour 3:1 et 5:2 (rapport ≈ 1.7), mais pas pour 7:3. Le rapport ne croît pas avec k comme le voudrait un simple Δa ∝ e^{k/2} (≈ 2.9, 5.0 et 8.5 attendus pour k = 2, 3, 4). La largeur FWHM en a osculateur n'est donc pas un estimateur fidèle de la largeur dynamique. C'est une limite de la méthode, pas un argument pour Farey.

## 5. Test 2 : contrôle apparié

Profondeur D mesurée avec la même règle (rayon fixe 0.006) aux positions de Farey, sur une grille uniforme de même effectif et sur 1 000 tirages aléatoires.

| Ensemble | M | ⟨D⟩ Farey | ⟨D⟩ grille uniforme | ⟨D⟩ aléatoire (moy. ± σ) | p_perm (Farey ≥ aléatoire) |
|---|---|---|---|---|---|
| q ≤ 12 (pré-enregistré) | 77 | 0.093 | 0.141 (phase aléat. : 0.142, p = 1.0) | 0.142 ± 0.028 | **0.97** |
| q ≤ 15 | 120 | 0.090 | 0.140 | 0.143 ± 0.022 | 0.99 |
| q ≤ 1 | 1 | 0.997 | | 0.135 | 0.012 |
| q ≤ 2 | 3 | 0.680 | | 0.143 | 0.003 |
| q ≤ 3 | 7 | 0.438 | | 0.142 | 0.007 |
| q ≤ 4 | 11 | 0.312 | | 0.145 | 0.034 |
| q ≤ 5 | 19 | 0.212 | | 0.144 | 0.13 |
| q ≤ 8 | 38 | 0.127 | | 0.139 | 0.61 |

- **Négatif au niveau pré-enregistré (q ≤ 12).** Les positions de Farey sont même *moins* profondes en moyenne que des positions aléatoires (z = −1.7). La raison : les grandes lacunes 3:1 et 5:2 occupent une fraction appréciable de l'intervalle et capturent des points aléatoires, alors que les 70 rationnels de q ≥ 5 tombent presque tous dans le continuum.
- Le signal n'existe que pour q ≤ 3 ou 4, c'est-à-dire pour les quelques résonances d'ordre bas déjà connues. Pour q ≥ 5, un rationnel n'est en moyenne pas plus « ombré » qu'un point quelconque. Ce comportement ressemble à une coupure dynamique en k (ou en q) très basse, pas à une ombre de Farey qui s'étendrait jusqu'à Q_max.

## 6. Test 3 et kill-test 2 : quotients partiels (biais vers Bad)

10 000 astéroïdes tirés au hasard. Développement en fraction continue de x, arrêté au premier convergent tel que |x − p_n/q_n| < ε, terme entier exclu. Le contrôle est constitué de 1 000 échantillons de 10 000 points tirés selon ρ_fond (le fond sans lacunes).

| ε | prop. de 1, réel / contrôle | moy. géom., réel / contrôle | z (moy. géom.) | p (prop. 1) | p (moy. géom.) | p (χ², 6 classes) |
|---|---|---|---|---|---|---|
| 10⁻³ | 0.460 / 0.453 | 2.121 / 2.214 | −8.7 | 0.006 | < 0.002 | 1.6·10⁻²⁷ |
| 10⁻⁴ | 0.448 / 0.444 | 2.240 / 2.320 | −7.7 | 0.084 | < 0.002 | 2.8·10⁻¹⁸ |

(p < 0.002 est la résolution de 1 000 tirages, en bilatéral.)

- **Kill-test 2 : non déclenché.** Les astéroïdes réels ont significativement moins de grands quotients partiels (classe ≥ 10 : 2 242 contre 2 710 attendus) et une moyenne géométrique plus basse, soit le sens prédit par une sélection vers Bad.
- **Diagnostic, non pré-enregistré :** si l'on masque les 5 lacunes détectées (±2 Δx) dans le réel *et* dans le contrôle, l'écart chute fortement. Moyenne géométrique 2.045 contre 2.063, z = −2.1, p = 0.04 à ε = 10⁻³ et p = 0.06 à ε = 10⁻⁴. Il reste un léger excès de 1 (p = 0.006) et un χ² encore significatif (7·10⁻⁶ à ε = 10⁻³).
- **Interprétation :** l'essentiel du signal « Bad » s'explique trivialement. Un grand quotient partiel signifie que x est proche d'un rationnel à petit dénominateur, et les lacunes 3:1, 5:2, 7:3, 8:3 et 9:4 retirent justement ces x. Le résidu après masquage est faible. Il peut venir des ailes des lacunes au-delà de 2 Δx, ou de la zone pristine, sous-peuplée par rapport au fond. Ces données ne permettent pas de le distinguer d'une vraie sélection diophantienne plus fine. Le kill-test 2 ne rejette pas Bad, mais il ne fournit pas de preuve d'une sélection vers Bad *distincte* des résonances connues.

## 7. Limites

1. **Échantillon tronqué :** la classe MBA s'arrête à 3.2 AU, donc la 2:1 (Hecuba) manque. Un run avec `sb-class=MBA,OMB` l'ajouterait, ainsi que 5:3 et 7:4.
2. **Demi-grands axes osculateurs :** ils oscillent de quelques 10⁻³ AU, ce qui étale les bords des lacunes et borne la profondeur utile de la fraction continue. Des éléments **propres** (AstDyS) seraient plus adaptés aux largeurs.
3. **Biais observationnel :** les numérotés sont complets à H plus brillant dans la ceinture intérieure que dans l'extérieure, ce qui déforme ρ_fond (gradient en a). Cela agit sur le fond, peu sur les lacunes étroites.
4. **Familles collisionnelles :** Vesta, Flora, Eunomia, Koronis, Themis et d'autres créent des surdensités et des sous-densités à l'échelle de 0.05 à 0.2 en x. Elles sont la cause principale de σ_sys ≈ 4 % et de la difficulté du fond dans la zone pristine (2.83 à 2.96 AU), qui reste sous ρ_fond (ρ/ρ_fond ≈ 0.7).
5. **Puissance du Test 1 :** avec 5 lacunes réelles et q colinéaire à k, aucun test de régression ne peut séparer proprement les deux. Il faudrait des lacunes de même q et de k différents (comme 7:3 et 8:3), ou de même k et de q différents. La paire 7:3 / 8:3 en est le seul exemple propre dans la fenêtre.
6. **Fond lisse :** les choix de filtre (0.30 puis 0.12) et de seuils affectent D et Δx des grandes lacunes. Les trois verdicts (kill-test 1 déclenché, Test 2 négatif, kill-test 2 non déclenché) sont restés les mêmes dans toutes les variantes de fond essayées pendant le développement. En revanche, le résidu du diagnostic masqué du Test 3 en dépend : avec un fond plus étroit (médiane 0.12 sans premier passage large), il disparaissait entièrement (p ≈ 0.8). La largeur de la 3:1 reste elle aussi sensible au fond.
7. **Hors périmètre :** résonances séculaires (ν6, ν5, ν16), chaos de recouvrement, effet Yarkovsky, et le cas des résonances à trois corps.

## 8. Reproduire

```bash
python3 fetch_data.py            # JPL SBDB -> data/mba_jpl.csv (+ manifest, contrôle SHA-256)
python3 analyze_kirkwood_farey.py # -> results.json, gaps_table.csv, results_cache.npz
python3 plot_results.py           # -> figures/fig1..3
```
Dépendances : numpy, scipy, matplotlib (bibliothèque standard pour le téléchargement). Durée ≈ 35 s. `data/aei.npy` est un cache binaire facultatif (a, e, i) extrait du CSV.

Figures :
- `figures/fig1_density_farey.png` : ρ(x), ρ_fond et rationnels colorés par q (trait plein = lacune détectée ; zones grises hors fenêtre).
- `figures/fig2_width_scaling.png` : Δx contre q (log-log, pentes −1 et −2 en référence) et contre k, par strate d'e.
- `figures/fig3_quotients_controls.png` : quotients partiels réel contre fond lisse, et distributions nulles des tests 2 et 3.
