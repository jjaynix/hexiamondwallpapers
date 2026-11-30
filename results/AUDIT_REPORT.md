# Hexiamond Wallpaper Verifier Audit Report & IH Tilings Summary

## 1. Phase 1 Audit Findings & Root-Cause Diagnosis

### 1.1 Exact $D_6$ Triangle Actions (`src/wallpaper.py`) & Prototiles (`src/shapes.py`)
- **Verified exact:** `ROT60 = ((0, -1), (1, 1))`, `FLIP = ((1, 1), (0, -1))`, `S_of_triangle(q, r, o) = (3q + 1 + o, 3r + 1 + o)`, and `triangle_of_S` match exact vertex tracking for all 12 elements of $D_6$ on all test triangles $(a, b, s) \in [-3, 3]^2 \times \{0, 1\}$, including the corrected type-E reflection $B(D(a, b)) = U(a + b + 1, -b - 1)$ with $B^2 = \mathrm{id}$, $R^6 = \mathrm{id}$, $\rho_c^2 = \mathrm{id}$, and $B_{P,p}^2 = \mathrm{id}$.
- **Verified exact:** All 12 shapes in `src/shapes.py` are connected, area 6, pairwise non-congruent, with exact intrinsic symmetry groups (5 achiral: $H_1$ Crown $D_1$-P, $H_3$ Butterfly $D_2$-E/P, $H_5$ Lobster $D_1$-P, $H_6$ Chevron $D_1$-E, $H_9$ Hexagon $D_6$-E/P; 7 chiral: $H_2, H_4, H_7, H_8, H_{11}$ with $C_1$, $H_{10}, H_{12}$ with $C_2$) and perimeters ($p = 6$ for $H_9$, $p = 8$ for the other 11).
- **Verified exact:** `plane_groups_with_lattice` (`src/search.py`) was cross-checked against brute-force enumeration of all group generator cosets on all canonical lattices of index $3, 6, 9, 12$ with 100% agreement.
- **Verified exact:** `TorusProblem.analyse` (`src/tiling.py`) was cross-checked against independent plane-level verification (`src/verify.py:verify_rep`) across every single transitive orbit for all 12 hexiamonds ($k = 1 \dots 12$) with zero discrepancies.

### 1.2 Root Cause of Issue A (Chevron $H_6$ Listed Under `p3`)
- **Finding:** `TorusProblem.analyse` (Algorithm 2) did **not** miss the reflection symmetry on Chevron ($H_6$). An exhaustive check on $3\Lambda = ((3, 0), (0, 3))$ confirms there are exactly **18** valid `p3`-invariant tilings of Chevron (6 up to conjugation in `plane_groups_with_lattice`), and `TorusProblem.analyse` ALREADY classified **all 18/18** as having full symmetry group **`p31m`**.
- **Root Cause:** `src/config.py` sets `ADMISSION_RULE = 'same_family'` (line 1). Under `same_family`, any transitive generating subgroup $G \le F$ is admitted whenever $G$ shares the same Bravais lattice family (oblique, rectangular, rhombic, or hexagonal) as the tiling's full symmetry group $F$, even when $G \subsetneq F$ is a proper subgroup! Because `p3` and `p31m` both belong to the hexagonal lattice family, legacy reports (`artifacts/admitted_groups_table.md`, `artifacts/wallpaper_group_report.md`, `webapp/data.js`) admitted `(Chevron, p3)` alongside 13 other proper-subgroup upgrades (total 60 `same_family` pairs).

### 1.3 Root Cause of Issue B (Orbit Size Inflation in `src/classify.py`)
- **Root Cause:** In `src/classify.py` (`search_transitive`, lines 89–93), the code keyed results only by abstract group names `key = (info['name'], full['name'])` and recorded `len(orbit)` (tiles per cell of the non-primitive subgroup lattice $L$) instead of checking exact group equality $G = F$ (i.e., `full['lattice'] == L` and `set(full['elements']) == set(elems)`) and recording $m_F = \text{full['tiles\_per\_cell']} = m / [L_F : L] = |P(F)| / |F_T|$.
- **Impact:** Proper finite-index translation subgroups $G \subsetneq F$ of the same abstract wallpaper group type polluted `pair_sizes[(g, g)]`:
  - **Snake ($H_{10}$) under `p2`:** falsely reported orbit sizes `1, 2` under `full_group` because an index-2 sublattice $L \subsetneq L_F$ of the $m_F = 1$ `p2` tiling had `(G, F) = ('p2', 'p2')` with `len(orbit) = 2` and `m_F = 1`. In reality, Snake has **only $m_F = 1$** under strict full-symmetry `p2`.
  - **Snake ($H_{10}$) and Bar ($H_{12}$) under `pmg`:** spurious `(len_orbit = 4, m_F = 2)` sublattice orbits were mixed into `pair_sizes[('pmg', 'pmg')]` (though both shapes also possess genuine $m_F = 4$ `pmg` tilings).
  - **Bar ($H_{12}$) under `p2`:** mixed spurious `(len_orbit = 2, m_F = 1)` orbits alongside genuine $m_F = 1$ and $m_F = 2$ full-symmetry `p2` tilings.

### 1.4 Exact Fixes Applied
1. **`src/tiling.py` (lines 213–216):** Changed `if found:` to `if found is not None:` in `TorusProblem.analyse` for explicit null checking.
2. **`src/classify.py` (`_make_generated_rep`, `search_transitive`, `enumerate_full_symmetry_isohedral_tilings`):**
   - In `search_transitive`: when `info['name'] == full['name']`, reject proper sublattice subgroups (`full['lattice'] != L or set(full['elements']) != set(elems)`) so `(g, g)` strictly represents exact full symmetry $G = F$ with $m_F = \text{full['tiles\_per\_cell']}$.
   - Added `full_tiles_per_cell`, `full_lattice`, `full_elements`, and `exact_full` fields to `_make_generated_rep`.
   - Added `enumerate_full_symmetry_isohedral_tilings(blueprint, max_tiles=12, refine=1)` to enumerate every exact full-symmetry lattice-aligned isohedral tiling $(L_F, F, \mathcal{T})$ cleanly for IH tilings analysis.

---

## 2. Critical Reconciliation: 60 (`same_family`) vs. 54 (Draft) vs. 46 (Exact Strict Full-Symmetry)

Exhaustive search across all $k = 1 \dots 12$ tiles per primitive cell — independently confirmed by brute-force enumeration of **all** periodic tilings with $k \le 2$ (`TorusProblem.enumerate_solutions`) and by continuous $\mathbb{R}^2$ polygon symmetry verification (`tools/geometric_check.py`) — establishes that the **exact number of strict full-symmetry lattice-aligned isohedral $(H_i, G)$ pairs is 46** (24 for $H_1$–$H_6$, 22 for $H_7$–$H_{12}$), **not 54**.

### Why 54 Appeared in the Prior Draft
The legacy `same_family` table contained **60** pairs. Removing only the **6** hexagonal proper-subgroup upgrades ($60 - 6 = 54$: 27 for $H_1$–$H_6$, 27 for $H_7$–$H_{12}$) left **8 additional non-hexagonal proper-subgroup upgrades** whose full symmetry group $F$ is ALWAYS strictly larger than $G$:

| Hexiamond | Subgroup $G$ (in 54) | Forced Full Group(s) $F$ (all isohedral tilings) | Geometric Reason |
|---|---|---|---|
| $H_3$ Butterfly ($D_2$) | `cm` | `cmm` ($m_F = 1$) | $D_2$ tile symmetry + rhombic lattice forces perpendicular mirror & $180^\circ$ rotation |
| $H_5$ Lobster ($D_1$) | `pg` | `cm` ($m_F = 1$), `pmg` ($m_F = 2$) | Intrinsic $D_1$ mirror always aligns with or perpendicular to glide axis |
| $H_6$ Chevron ($D_1$) | `pg` | `cm` ($m_F = 1$), `pmg` ($m_F = 2$) | Intrinsic $D_1$ mirror always aligns with or perpendicular to glide axis |
| $H_{10}$ Snake ($C_2$) | `pm` | `pmg` ($m_F = 2$) | Intrinsic $C_2$ + mirror on rectangular lattice forces perpendicular glide |
| $H_{10}$ Snake ($C_2$) | `pg` | `pgg` ($m_F = 2$), `pmg` ($m_F = 2$) | Intrinsic $C_2$ + glide on rectangular lattice forces `pgg` or `pmg` |
| $H_{10}$ Snake ($C_2$) | `p1` | `p2` ($m_F = 1$) | Intrinsic $C_2$ + 1-tile lattice translation automatically preserves half-turn |
| $H_{12}$ Bar ($C_2$) | `pm` | `pmg` ($m_F = 2$) | Intrinsic $C_2$ + mirror on rectangular lattice forces perpendicular glide |
| $H_{12}$ Bar ($C_2$) | `p1` | `p2` ($m_F = 1$) | Intrinsic $C_2$ + 1-tile lattice translation automatically preserves half-turn |

*(The 6 hexagonal proper-subgroup upgrades excluded from `same_family` are: $H_9$ Hexagon `p6, p3m1, p31m, p3` $\to$ `p6m`; $H_{10}$ Snake `p3` $\to$ `p6`; $H_6$ Chevron `p3` $\to$ `p31m`.)*

### Exact Strict Full-Symmetry Counts by Hexiamond (Total = 46 Pairs)
- **$H_1$ Crown** (4): `pgg, p2, cm, pg`
- **$H_2$ Signpost** (4): `pmg, pgg, p2, pg`
- **$H_3$ Butterfly** (1): `cmm`
- **$H_4$ Crook** (6): `pmg, pgg, p2, pm, pg, p1`
- **$H_5$ Lobster** (4): `pmg, pgg, p2, cm`
- **$H_6$ Chevron** (5): `p31m, pmg, pgg, p2, cm`
- **$H_7$ Hook** (5): `p3, pmg, pgg, p2, pg`
- **$H_8$ Sphinx** (4): `pmg, pgg, p2, pg`
- **$H_9$ Hexagon** (1): `p6m`
- **$H_{10}$ Snake** (4): `p6, pmg, pgg, p2`
- **$H_{11}$ Yacht** (4): `pmg, pgg, p2, pg`
- **$H_{12}$ Bar** (4): `pmg, pgg, p2, pg`

### Exact Verification of Key Benchmarks
- **Excluded groups (0 hexiamonds):** `p4, p4m, p4g, pmm` (plus `p3m1` has 0 strict full-symmetry isohedral hexiamonds).
- **`p3` full-symmetry count:** **1** ($H_7$ Hook only), matching Fukuda et al. (2011b) $S_6 = 1$.
- **Minimum orbit size $m_F = 1$ (Myers' 8 + 4 split):** Achieved by exactly **8** hexiamonds ($H_1$ Crown, $H_3$ Butterfly, $H_4$ Crook, $H_5$ Lobster, $H_6$ Chevron, $H_9$ Hexagon, $H_{10}$ Snake, $H_{12}$ Bar) across **8** strict full-symmetry pairs (1 each; the 11 count under `same_family` included the 3 proper-subgroup upgrades $H_3$ `cm`, $H_{10}$ `p1`, $H_{12}$ `p1`), while the remaining **4** hexiamonds ($H_2$ Signpost, $H_7$ Hook, $H_8$ Sphinx, $H_{11}$ Yacht) require $m_F \ge 2$.

---

## 3. IH Tilings Summary Statistics

- **Strict full-symmetry $(H_i, F)$ pairs:** **46** (24 for $H_1$–$H_6$, 22 for $H_7$–$H_{12}$)
- **Distinct $(H_i, F, m_F)$ entries:** **53**
- **Total distinct (non-congruent) aligned isohedral tilings:** **118**
  - Every one of the 118 distinct tilings passed:
    1. Exact integer plane verification (`src/verify.py:verify_rep`),
    2. Independent continuous $\mathbb{R}^2$ polygon symmetry verification (`tools/geometric_check.py`),
    3. Exact Chirality Parity Corollary check,
    4. Exact orbit-stabilizer check $|P(F)| / |F_{T_1}| = m_F$,
    5. Exact Grünbaum–Shephard incidence-symbol classification with zero unmapped cases.
  - All counts for $m_F \in \{1, 2\}$ additionally match independent brute-force tiling enumeration (`TorusProblem.enumerate_solutions`) across all 12 hexiamonds.

### Realized Grünbaum–Shephard Isohedral Types (32 of 93)
`IH2, IH3, IH4, IH5, IH6, IH7, IH8, IH9, IH12, IH13, IH16, IH17, IH20, IH23, IH24, IH34, IH41, IH42, IH43, IH44, IH46, IH47, IH49, IH50, IH51, IH53, IH57, IH58, IH59, IH68, IH84, IH85`

Partition by wallpaper group (realized / total in Grünbaum–Shephard Table 6.2.1):
- `p1`: 1 / 2 (`IH41`)
- `p2`: **7 / 7** (`IH4, IH8, IH23, IH46, IH47, IH57, IH84`) — **all 7 `p2` IH types realized**
- `pm`: 1 / 2 (`IH42`)
- `pg`: **4 / 4** (`IH2, IH3, IH43, IH44`) — **all 4 `pg` IH types realized**
- `cm`: 2 / 6 (`IH12, IH68`)
- `pmg`: 6 / 9 (`IH13, IH24, IH49, IH50, IH58, IH85`)
- `pgg`: 6 / 10 (`IH5, IH6, IH9, IH51, IH53, IH59`)
- `cmm`: 1 / 8 (`IH17`)
- `p3`: 1 / 3 (`IH7`)
- `p31m`: 1 / 3 (`IH16`)
- `p6`: 1 / 3 (`IH34`)
- `p6m`: 1 / 2 (`IH20`)

> **Note on Laves Notation:** Following Grünbaum & Shephard (*Tilings and Patterns*, Section 2.7 & Table 6.2.1), the Laves symbol lists the cyclic vertex degrees around a single tile: thus the regular hexagonal honeycomb (`IH20`, Schläfli $\{6, 3\}$, 6 vertices of degree 3 around each hexagon) is denoted **`[3^6]`**, while tilings by topological triangles with 6 tiles meeting at each vertex (`IH84`, `IH85`, realized by $H_8$ Sphinx) are denoted **`[6^3]`**.

---

## 4. Generated Output Files
- `ih_tilings_analysis.py` — Exact integer IH tilings analysis and exporter.
- `tests/test_hexiamonds_verification.py` — Automated pytest suite covering all 9 verification invariants.
- `results/AUDIT_REPORT.md` — This audit report.
- `results/hexiamond_ih_tilings_summary.json` — Full structured JSON with representative HNF lattices, group elements, tile coordinates, chirality, Laves types, incidence symbols, and IH types for all 118 distinct tilings.
- `results/hexiamond_ih_tilings_table.csv` — Flat summary table for all 53 `(H_i, G, m_F)` entries.
- `results/latex_table4_rows.tex` — Ready-to-paste LaTeX rows for Table 4.
