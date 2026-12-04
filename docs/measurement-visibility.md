# What the stage-supervised measurement can see

MOTCO's production measurement fits one PLS-DA to the **stage** label on both groups
pooled, chooses its rank by double cross-validation (floor 2), and measures `delta`,
`angle` and `shape` on the group × stage means of the latent scores. This page states
which group differences that measurement can see, why a rotation of the stage program
onto other features can vanish from it, and what a non-rejection therefore means. Each
claim links to the study that measured it.

**The latent space defines the question.** A space fitted to the stages with both groups
pooled asks: *does each group traverse the shared stage program the same way?* Its
blindness to other differences is the scope of that question, not a defect of the
tests. A different question needs a different space.

## The span principle

The latent scores are a linear map of the standardized features, `t = (x − x̄) R / s`,
with `R` the fitted rotations (one column per component). A mean difference `d` between
the groups moves the latent stage means by `dᵀR`. Any part of `d` orthogonal to the
span of `R` moves them by nothing. **The measurement sees a group difference only
through its component inside the fitted basis's span.**

The basis is fitted to separate the stages, both groups pooled, so its span is built
from the pooled stage means. At rank K − 1 with balanced cells it is close to the span
of the centred pooled stage means. The plasmode diagnostic measured this on the SEA-AD
export: the pooled stage displacement keeps 99.94 % of its norm inside the rank-5 span
([plasmode report](reports/plasmode-2026-11-02.md), §4).

### Why an equal-length rotation cancels: the rhombus

Take two stages. Group A's step is `a` and group B's step is `b`, of equal length
`‖a‖ = ‖b‖` but along different features: B's stage program has been rotated onto other
features, which is what the `orientation` surgery does when it relocates stage-changing
CpGs. The pooled step is `(a + b)/2`, the group difference is `b − a`, and

```text
(a + b) · (b − a) = ‖b‖² − ‖a‖² = 0.
```

These are the two diagonals of a rhombus, which are perpendicular. A basis built from the
pooled step contains `a + b` and is orthogonal to `b − a`: in it, both groups' steps
project onto the same vector, so the latent `angle` is 0 and the rotation has cancelled.

**Three or more stages need a stronger condition.** With steps `a_s` and `b_s`, the
difference at one stage must be orthogonal to the pooled step of *every* stage:

```text
(a_t + b_t) · (b_s − a_s) = (b_t · b_s − a_t · a_s) + (a_t · b_s − b_t · a_s) = 0  for all s, t.
```

The cancellation is exact when B's steps keep the lengths and mutual angles of A's (the
first bracket is 0) and are orthogonal to every one of A's steps (the second is 0): B's
program has moved onto features A's program does not use, which is what a relocation
does. A rotation **within** A's own features does not satisfy it and is partly or wholly
visible. The stage-span rotation, made in the plane of A's own configuration, is the
wholly visible case: it keeps 0.85–0.97 of its energy in the span (see the pilot table
below). The latent-space comparison's alignment axis (`span_alignment`) moves one rotation
continuously between these two cases at a fixed intended geometry
([Simulations](api/simulations.md#stage-span-construction)).

The repository has measured the consequence three times:

- The orientation probe's Phase 5 latent angle at full relocation was **6.1°**, against
  a population angle of 90° ([orientation probe](reports/orientation-measurement-probe-2026-10-12.md),
  §4; the test still rejected, because the anchor's latent angle was 0.3°).
- The plasmode's sparse plant kept **2.2 %** of its norm inside the rank-5 span, what a
  random direction keeps (√(5/10,000) = 2.24 %) ([plasmode report](reports/plasmode-2026-11-02.md), §4).
- Orientation/`angle` power tracks the CV-selected rank rather than the effect size
  ([design-guidance pilot](reports/design-guidance-pilot-2026-10-28.md), §3.2 and §3.4).

## Which differences are visible

A difference is visible when it lies inside the span, which means it re-weights the
stage program both groups share:

- **Scaling the program** (`magnitude`): B's stage steps are a multiple of A's, so the
  difference is parallel to the pooled steps and lies in the span. This is why
  `delta` is the well-powered component in every operating study.
- **Rotating or bending the program inside its own span**: the stage-span
  construction (below) makes exactly these edits, and the measurement recovers them in
  the target statistic.
- **A constant offset** (`translation`) is invisible to all three statistics by design.
  It moves the group main effect, which MOTCO does not test, so it is the negative
  control.

A difference whose **direction** is orthogonal to the span is not visible, however large.

**Blindness is a direction, not a set of features.** The question is where the
difference vector points relative to the span, not which features it touches. The same
features can carry both kinds of difference:

- Re-weighting stage-program features along the program is visible.
- Moving them in a direction orthogonal to it is not.
- A difference on features the program does not use is visible to the extent its
  direction correlates with the span, which for an unrelated feature set is about the
  random share. A direction on a few such features keeps several times that share,
  because the sample scaler rescales them, and is still not detected (see the
  visibility profiles below).

The three measured cases are all orthogonal directions. The relocation of
stage-changing sites (the `orientation` and `shape` surgeries) points B's steps away
from A's, and the rhombus places the difference outside the pooled span. A sparse plant
on a few random features (the plasmode) points in an effectively random direction.

## The incidental routes, and their mixed signature

An out-of-span difference can still register when the measurement departs from the
balanced rank-(K − 1) picture:

- **Rank above K − 1.** When CV keeps more components, the extra ones follow
  within-stage covariance and can pick up part of the group difference. In the Phase 6
  study the latent angle at full relocation was 32.1° at rank ≤ 3 and 76.0° at rank > 3,
  with `angle` power 0.082 against 0.506 ([orientation probe](reports/orientation-measurement-probe-2026-10-12.md), §1).
- **Unequal cell sizes.** The pooled means are weighted by the cells, so the rhombus
  becomes a kite and the diagonals are no longer perpendicular. The SEA-AD table
  `[[11, 10, 28], [9, 10, 12]]` is such a design.
- **Unequal feature scales.** Standardization rescales each feature by its pooled SD,
  so a relocation onto features of a different scale changes the steps' lengths.
- **Correlated noise.** PLS weights tilt toward the noise covariance, so the span is not
  exactly that of the stage means.
- **Nonlinear units.** Methylation enters as M-values and drives expression through the
  cascade, so relocated sites need not keep their step length.

Through these routes a rotation registers as a **mix** of `delta`, `angle` and `shape`,
not as `angle` alone. In the design-guidance pilot, the orientation surgery at e = 1.0
moved `delta` (0.12–0.92) and `shape` (0.19–1.00) as well as `angle`
([design-guidance pilot](reports/design-guidance-pilot-2026-10-28.md), §3.2).

## Score coordinates: the span is seen through a shear

The statistics are not measured on an orthonormal projection onto the span. They are
measured in the **PLS score coordinates** that scikit-learn's `transform` returns:

```text
T = X·R,   R = W·(PᵀW)⁻¹,
```

where `W` holds the weights and `P` the loadings. `PᵀW` is unit upper triangular, so `R`
is `W` followed by a shear. The scores span the same subspace as an orthonormal basis of
the weights, but the map is not an isometry of it. **Lengths and angles inside the span
are not preserved**: two configurations equal in the standardized feature space are equal
in score coordinates, but two of the same path length or shape need not stay so.

- **Size is unaffected.** Under the null both groups share one population trajectory.
  Any linear map keeps two equal configurations equal, and RRPP permutes inside the same
  coordinates. The paper-grade anchors and translation controls read 0.002–0.062 against
  0.0695 ([stage-span paper grade](reports/stage-span-paper-grade-2026-11-04.md), §5).
- **Specificity is affected.** A difference that is pure in the standardized feature
  space can move the other statistics in score coordinates. A bend that keeps B's path
  length exactly can still lengthen or shorten it once the span is sheared, and so leak
  into `delta`.
- **The residual is measured.** The [paper-grade leak decomposition](reports/stage-span-paper-grade-2026-11-04.md#6-the-leak-decomposition)
  measured the bend at e = 0.5 under the planted scale, where B's population path length
  equals A's exactly. The table gives the median B − A path-length difference as a share
  of A's path, on the same population rows and through the same fitted basis.

| column | planted-scale coordinates | orthonormal span | PLS scores |
|---|---|---|---|
| n = 200, two blocks | −0.00 % | +0.05 % | +0.03 % |
| n = 80, two blocks | −0.00 % | +0.11 % | −0.02 % |
| SEA-AD table, two blocks | −0.00 % | −0.01 % | **−0.48 %** |
| n = 200, three blocks | −0.00 % | +0.06 % | +0.10 % |
| n = 200, four stages | −0.00 % | +0.06 % | **−0.59 %** |

  The residual is largest on the unequal SEA-AD table and at four stages. The rotation
  shows it more strongly: the 45°
  stage-span rotation on the SEA-AD table reads −3.35 % in scores against +0.66 % in the
  orthonormal span. At paper grade these residuals did not produce a `delta` leak (the
  bend's `delta` reads 0.016–0.036), but they are the one remaining route that the
  construction cannot remove.

### Orthonormal span coordinates: measured, not adopted

**Orthonormal span coordinates** measure on `X_in·Q`, with `Q = qr(R)` an orthonormal
basis of the fitted span (equal to `W` up to column signs), rather than on the scores.
`delta`, `angle` and `shape` are invariant to any orthogonal map, so every orthonormal
basis of the span gives the same statistics and p-values.

MOTCO 0.19.0 offers them in the harness as the opt-in
`SimulationEvaluationParams.latent_coordinates = "orthonormal"`. The setting keeps the
fit, rank and permutation draws. It is not available in `motco analyze`, in study
configurations or with attribution. Without it every output is unchanged.

The [2026-11-09 validation](reports/orthonormal-coordinates-2026-11-09.md) measured
both coordinate systems on the same units: the stage-span paper grade's 32,500 units and
the weak design's 1,000 controls, with the same data, fit and draws, at 500 × 999. Its
verdict is **`power_loss`**.

- **Size holds.** The orthonormal coordinates read 0.000–0.066 at the 60 paper-grade
  controls and 0.010–0.050 at the weak design's 6, none above its bound.
- **The leak is removed.** The watched cells are the 45° rotation's off-target `shape`:
  0.070 → 0.000 at n = 200 and 0.086 → 0.000 at four stages (paired p ≤ 6e-11). The
  bend's planted-scale residual stays within 0.11 % of A's path, against −0.38 % and
  −0.60 % in scores on the SEA-AD table and at four stages. No off-target rate rises, and
  1 of 90 is above the bound (6 are allowed).
- **Target power is lost.** 19 of 45 target cells lose, 16 of them beyond the Bonferroni
  ceiling. All of them are at n = 80, on the SEA-AD table and at four stages, except two
  at n = 200. The largest losses:
  - the SEA-AD table's 45° rotation, `angle` 0.962 → 0.760;
  - the 22.5° rotation at four stages, 0.744 → 0.519;
  - the e = 0.25 bend at n = 80, `shape` 0.724 → 0.518;
  - the e = 0.1 magnitude on the SEA-AD table, `delta` 0.542 → 0.416.

  The three-block column loses nothing.
- **Why the scores have more power is open.** The scores do not see a larger target
  orientation or shape: the population `angle` and `shape` are equal in both
  coordinate systems. They do stretch a planted magnitude by up to 5 %. Where the
  orthonormal coordinates lose, their `angle` null is wider: at the SEA-AD anchor the
  95th percentile is 34.6° against 26.1°.

**Production and `motco analyze` stay on score coordinates.** The scores' shear is a
measured trade-off. It lets a 45° rotation leak into `shape` at up to 0.086, and it buys
up to 0.23 of target power at small, unequal or four-stage designs. An off-target `shape`
or `delta` rejection beside a strong `angle` or `shape` rejection can be the shear's.

Only an `adopt_orthonormal` verdict would have permitted a separate change to adopt
orthonormal coordinates. This run did not return it
([roadmap](roadmap.md#next-changes), item 15).

## Measurement spaces that keep the rotation, and what they cost

Every linear latent space is a projection of the standardized, concatenated features
(`concat`). So it can only lose trajectory information relative to `concat`, never add
it: a projection cannot see a difference `concat` does not contain. It can still have
**more power** than `concat`, because it discards noise directions along with the
differences it cannot see. In the orientation probe's Phase 6 design the shape
construction at e = 1.0 was rejected on `shape` in 0.19 of replicates by `pls_cv` and in
0.00 by `concat` ([orientation probe](reports/orientation-measurement-probe-2026-10-12.md),
§3). Choosing a space chooses which directions of difference count, and how much noise
is measured with them.

The orientation probe crossed five measurement spaces on matched datasets
([orientation probe](reports/orientation-measurement-probe-2026-10-12.md), §3–§6). At
full relocation the population angle is 90°:

| space | Phase 6 latent angle | Phase 5 latent angle | cost recorded by the probe |
|---|---|---|---|
| `pls_cv` (production, net displacement) | 56.7° | 6.1° | — |
| `pca` at rank 2(K − 1) (label-free) | 90.5° | 90.2° | Phase 6 `shape` power 0.19 → 0.00; `angle` leaks into the shape cell (0.39 under PC1) |
| `pls_within_group` (two-sided, fixed basis) | 90.3° | 90.2° | invalid without a refit per permutation: anchor `angle` 0.48–0.88; a refit multiplies the cost by the permutation count |

The label-free and two-sided spaces keep the full rotation because their bases are not
built only from the pooled stage means. Neither replaces the production space: `pca`
loses the shape test at small n, and the two-sided basis needs a refit inside every
permutation to be valid. The stage-PLS space stays the production measurement.

## Measuring visibility: span capture and the stage-span construction

Two opt-in tools of the simulation harness (0.15.0) measure visibility directly:

- **`span_capture`** (`SimulationEvaluationParams(span_capture=True)`, study key
  `evaluation.span_capture`) records, for every replicate, the shares of the
  population group difference (`group_difference`) and of the pooled stage means
  (`pooled_stage`) inside the fitted basis's span, beside the random-direction share
  `rank / n_features`. It also records the population means measured through the
  fitted basis (`population_latent`). The shares are **energy** shares: for one
  direction, the plasmode's 2.2 % norm share is an energy share of 0.05 %, equal to its
  random reference 5/10,000. See [Simulations](api/simulations.md#realized-geometry-decomposition).
- **The stage-span construction** (`construction="stage_span"`) plants group B's
  difference inside the span of B's own stage configuration: a scaling, a rotation in
  the configuration's own plane, a bend at fixed size and direction, or an offset along
  the progression. It is circular by design, because it plants where the measurement
  looks. It answers how sensitive the test is to a difference it can see, not how
  visible the surgeries are. See [Simulations](api/simulations.md#stage-span-construction).

## What a non-rejection means

A non-rejection of `angle` or `shape` means **no detectable difference inside the
stage-supervised span**. It answers the space's question (whether the groups traverse
the shared stage program the same way) and nothing wider. It does not mean the groups
follow the same direction, or have the same shape, in feature space. A rotation of the stage program onto other features,
or a sparse difference on features outside the program, can be large and leave every
statistic at its null. The span-capture shares below are the evidence for each
simulator construction. Report the selected rank beside any `angle` reading, as the
[real-data analysis](api/analysis.md#what-is-measured-and-recorded) record does. The
[split interaction test](#testing-outside-the-span-the-split-interaction-test) asks the
wider question directly.

## Capture shares measured by the stage-span pilot

The 2026-11-04 pilot ([report](reports/stage-span-pilot-2026-11-04.md), 100 replicates
per cell) measured every mode under both constructions. It ran at three stages on
methylation + expression, at n = 200, n = 80 and the SEA-AD table. The table gives the
median `group_difference` energy share. A random direction keeps rank / 498 = 0.004–0.006.

| mode | effects | feature-set surgery | stage-span construction |
|---|---|---|---|
| `magnitude` | 0.02–0.1 | 0.934–0.970 | 0.934–0.970 |
| `orientation` | 0.25, 0.5 | 0.002–0.008 | 0.924–0.971 |
| `orientation` | 1.0 | 0.004–0.006 (0.215 on the SEA-AD table) | 0.849–0.946 |
| `shape` | 0.25–1.0 | 0.004–0.011 | 0.917–0.969 |
| `translation` | 0.25–1.0 | null (constant over stages) | null |

The pooled stage means keep 0.93–0.97 under every construction.

- **The surgeries' orientation and shape plants are invisible.** They sit at the
  random-direction share, so their low `angle` and `shape` power measures visibility,
  not the tests.
- **Given a visible difference, the tests are sensitive.** The stage-span 45° rotation
  and half-step bend are rejected in 0.95–1.00 of replicates at n = 80 and above. The
  surgeries reach 0.06–0.40 at the same effects.
- **Through the fitted basis the stage-span rotation reads close to its intended
  value**: 45° reads 43.7–45.3°. The surgery's full relocation reads 4.4–4.8° at the
  balanced columns, against a population 90°.
- **The only partial exception is the kite route.** On the unequal SEA-AD table the
  full relocation keeps 21.5 % and reaches `angle` power 0.67, registering as a mix
  (`delta` 0.31, `shape` 0.52).

The retrofit check found that an edit made in a replicate's own fitted basis and pulled
back to the features has cosine 0.965–0.984 with the population stage-span plant. A
basis-defined plant and the population-defined one nearly coincide.

## Visibility profiles across alignment

The 2026-11-04 latent-space comparison ([report](reports/latent-space-comparison-2026-11-04.md),
100 replicates × 199 permutations per cell) measured five spaces on identical data. It
moved a 45° stage-span rotation from inside the stage span (φ = 0) to orthogonal to it
(φ = 90) at a fixed intended geometry (`span_alignment`). The designs had three stages on
methylation + expression: n = 200 and the SEA-AD table at the generator's stage effect
(δ = 2.0), and the SEA-AD table at a δ calibrated to SEA-AD's held-out stage AUROC
(δ = 0.11, AUROC 0.617). The table gives the median `group_difference` capture and the
`angle` rejection rate at φ = 0 / 30 / 60 / 90, at n = 200 and on the SEA-AD table.

| space | capture, n = 200 | `angle`, n = 200 | capture, SEA-AD | `angle`, SEA-AD |
|---|---|---|---|---|
| `pls_cv` (production) | 0.97 / 0.82 / 0.40 / 0.008 | 1.00 / 1.00 / 0.79 / 0.08 | 0.93 / 0.79 / 0.41 / 0.026 | 0.96 / 0.73 / 0.43 / 0.11 |
| `pca_matched` (PCA at the `pls_cv` rank) | 0.97 / 0.85 / 0.22 / 0.006 | 0.89 / 0.79 / 0.26 / 0.05 | 0.93 / 0.83 / 0.45 / 0.032 | 0.72 / 0.54 / 0.10 / 0.06 |
| `pca_fixed` (PCA at rank 4) | 0.97 / 0.86 / 0.45 / 0.024 | 1.00 / 1.00 / 0.67 / 0.09 | 0.94 / 0.83 / 0.47 / 0.051 | 0.75 / 0.53 / 0.15 / 0.09 |
| `pls_residual_pca` (`pls_cv` + 2 residual axes) | 0.97 / 0.83 / 0.41 / 0.024 | 1.00 / 1.00 / 0.54 / 0.17 | 0.93 / 0.81 / 0.45 / 0.075 | 0.93 / 0.79 / 0.35 / 0.18 |
| `concat` (all 498 features) | 1 / 1 / 1 / 1 | 1.00 / 1.00 / 1.00 / 1.00 | 1 / 1 / 1 / 1 | 0.81 / 0.85 / 0.89 / 0.90 |

- **Every low-dimensional space has the same profile.** Capture falls to the
  random-direction share at φ = 90, and so does `angle` power. Neither a label-free basis
  nor within-stage residual components recover an out-of-span rotation; only `concat`
  does.
- **Size holds in every space but one.** The anchor and translation controls read at most
  0.08 (bound 0.0936) in every space except `concat`. Its `angle` is liberal at the
  SEA-AD-like stage signal (0.21 and 0.22).
- **Extra directions cost in-span power.** `pls_residual_pca` shares `pls_cv`'s
  coordinates and adds two near-empty ones. Magnitude `delta` falls from 0.74 to 0.37
  (n = 200) and from 0.23 to 0.07 (SEA-AD table), and a 22.5° in-span rotation's
  `angle` from 0.84 to 0.41. `concat` and `pca_fixed` lose as much. `pca_matched` at rank
  2 misses the stage program altogether: its leading axes keep 0.53–0.54 of the pooled
  stage means, against `pls_cv`'s 0.93–0.97.
- **Support at a fixed norm.** A 20-feature out-of-span direction keeps 0.108 (n = 200)
  and 0.116 (SEA-AD table) of its energy in the `pls_cv` span, against 0.008 and 0.026
  dense: differences +0.102 and +0.091, SE 0.002 and 0.003. Its `angle` power is the
  same: −0.02 against SEs of 0.036 and 0.042. So blindness is a matter of direction for
  detection, while capture depends somewhat on the support. Through `concat` the sparse
  rotation reads 32–34° against an intended 45°, which shows the sample scaler shrinking
  the 20 planted features.
- **At SEA-AD's stage signal the span is mostly noise.** At δ = 0.11 the fitted stage-PLS
  span keeps 0.10 of the population stage program (rank 3, random share 0.006), and no
  space has power for any plant.

The advisory reading was `document_tradeoff`: no space gains on the out-of-span rotation
without losing what the production space sees. The production stage-PLS space stays the
measurement, and its question stays the one stated at the top of this page.


## Sensitivity given visibility at paper grade

The 2026-11-04 paper grade ([report](reports/stage-span-paper-grade-2026-11-04.md), 500
replicates × 999 permutations per cell) repeated the stage-span measurement under the
planted scale (`span_scale: "planted"`, which makes each edit exact where the sample
scaler looks) at five columns. Its predeclared decision is **`sensitivity_established`**:
size holds at every column, every stage-span plant keeps at least 0.90 of its energy in
the fitted span, and the off-target rates stay within the bound rule.

Target power of the stage-span plants (`angle` for the rotation, `shape` for the bend,
`delta` for the scaling), at the three effects of each mode:

| column | orientation, 9° / 22.5° / 45° | shape, e = 0.1 / 0.25 / 0.5 | magnitude, e = 0.02 / 0.05 / 0.1 |
|---|---|---|---|
| n = 200, two blocks | 0.74 / 0.88 / 1.00 | 0.70 / 0.97 / 1.00 | 0.23 / 0.69 / 0.94 |
| n = 80, two blocks | 0.40 / 0.41 / 0.99 | 0.21 / 0.72 / 0.97 | 0.04 / 0.24 / 0.62 |
| SEA-AD table, two blocks | 0.38 / 0.38 / 0.96 | 0.21 / 0.68 / 0.97 | 0.06 / 0.19 / 0.54 |
| n = 200, three blocks | 0.98 / 1.00 / 1.00 | 0.91 / 1.00 / 1.00 | 0.43 / 0.88 / 0.99 |
| n = 200, four stages | 0.48 / 0.74 / 1.00 | 0.48 / 0.96 / 1.00 | 0.17 / 0.65 / 0.94 |

- **Capture.** The plants keep 0.92–0.97 of their energy in the span (median per cell).
  Through the fitted basis the rotation reads its intended angle to within 1.3° (SEA-AD,
  45° reads 43.7°).
- **The visibility contrast.** At e = 0.5 the surgeries reach `angle` 0.11–0.49 and
  `shape` 0.08–0.67 at the same columns, keeping 0.2–0.8 % of their energy in the span
  (three-block surgery capture was not measured).
- **Remaining specificity.** The rotation's `shape` rises with the angle: at n = 200 it
  reads 0.030 / 0.046 / 0.070 and at four stages 0.004 / 0.030 / 0.086, at or just above
  the 0.0695 per-cell bound at 45°. The bound rule allows these (3 of 90 rates above it,
  6 allowed, none above the ceiling), but this is the cell to watch in any larger effect.
- **Excluded configurations.** The planted fixed point has no solution when the
  configuration's two in-plane directions nearly tie. It failed for 12 of the 1,000
  four-stage orientation units, which were reported as failures; those two cells read
  over 497 and 491 replicates.

## Which stage-supervised space: weighting and sparsity

The latent-space comparison kept the stage-PLS span as the production measurement. It also
showed how little of the stage program that span keeps at SEA-AD's stage signal (0.10 at
the weak design). Two opt-in settings change the fitted span without changing its stage
objective:

- **Block weighting** (`block_weighting: equal_variance`; [API](api/analysis.md#block-weighting))
  multiplies each standardized block by 1/√p_b. Unweighted, a block's share of the joint
  variance, and so of every stage-PLS direction, grows with its feature count; weighted,
  each block has unit total variance. The fit then runs without per-feature rescaling, so
  `delta` is in the weighted metric. When the blocks have equal feature counts the weights
  are equal, and the only change is that sklearn no longer re-standardizes each CV fold.
- **Sparse stage-PLS** (`sparsity: {scope: block}`; [API](api/analysis.md#sparse-stage-pls))
  lets each component load on a budget of features per block, chosen with the rank by the
  same held-out AUROC. A budget can drop features that carry only noise, at the price of
  any stage signal they carry.

Neither setting can see outside the stage span; both can only change which stage-supervised
span is fitted. The production latent-space selection (2026-11-10,
[report](reports/production-latent-space-2026-11-10.md)) compared them with production on
matched units: the latent-space comparison's three designs and the SEA-AD plasmode export
with a stage-span plant on real noise. Its predeclared decision is **`keep_production`**:

- **No gain where production has none.** At the weak design every arm rejects at
  0.01–0.07 and keeps 0.08–0.10 of the stage program at the anchor. On the plasmode
  plant the largest gain, `sparse_block` at e = 0.5 (`delta` 0.51 → 0.62), misses the
  Bonferroni threshold. `weighted` reads `no_gain`.
- **Size.** Every arm holds size in simulation (0.00–0.06). On the plasmode anchor the
  sparse arms read `delta` 0.11, above the ceiling at 100 replicates, and production reads
  0.11 on the same replicates. The decision counts it as `size_excess` for the sparse arms;
  the paper grade would have resolved it.
- **A gain at a strong stage signal.** At δ = 2.0 every candidate rejects more often than
  production where production is below saturation: `angle` 0.46 → 0.90–1.00 for the
  SEA-AD table's 22.5° rotation. Production's CV picks rank 3 in those cells and the
  candidates rank 2, while every arm keeps 0.92–0.98 of the stage program. The gain
  follows the selected rank, not a better view of the program.

Both settings stay opt-in. A case study may declare block weighting as a sensitivity
analysis, with `delta` in the weighted metric. In this selection sparse stage-PLS cost seven
to nine production fits and showed no gain that would justify it.

Two later readings in simulation alone refine that. At the generator's 658 features
([the candidates in simulation alone](#the-candidates-in-simulation-alone)) block weighting
qualifies in three design families and sparse stage-PLS still reads `keep_production`. At
16 times the features ([the candidates at many null features](#the-candidates-at-many-null-features))
sparse stage-PLS leads the per-feature test on 11 of 33 signal cells where production leads
on none, so there a case study may declare it as a sensitivity analysis too.

## The measured dimension: fit rank against predictive subspace

The production statistics are computed in as many dimensions as the cross-validation selects
components. The rank A does two jobs: it regularizes the stage fit, and it sets the
dimension of the measurement. Dimensions beyond the stage program cost power on what the span
sees:

- ranks above K − 1 lose `shape` power at the Phase 5 design
  ([rank ladder](reports/latent-rank-ladder-2026-09-08.md));
- two near-empty added components halve magnitude `delta` (the latent-space comparison,
  0.74 → 0.37 at n = 200);
- the production selection's candidates gained where they chose rank 2 and production's CV
  chose 3.

**The predictive subspace.** The stage labels are one-hot, so the fit's Y loadings have
rank K − 1 whatever A is, and the fitted stage labels move only along K − 1 directions of
the score space: the row space of the Y loadings. Measuring there keeps the fit, the CV and
the rank, and drops the score directions that do not move the fitted labels. At A ≤ K − 1 it
is the score measurement. MOTCO 0.24.0 offers three coordinate systems on that subspace as an
opt-in setting, in the harness and in `motco.analysis` (`latent_coordinates`;
[API](api/simulations.md), [analysis](api/analysis.md#predictive-subspace-coordinates)):

- **`predictive`:** the scores projected on the subspace;
- **`predictive_orthonormal`:** the input coordinates on an orthonormal basis of it;
- **`predictive_fitted`:** the fitted stage indicators.

**Why a lower fit rank is not the same thing.** Forcing the fit to K − 1 components truncates
it, and the later components are what aim the K − 1 directions. In the predictive-subspace
pilot ([report](reports/predictive-subspace-2026-11-12.md) §7) the forced rank-2 fit keeps
0.34–0.48 of the pooled stage program in the stage-effect band, against 0.73–0.88 for
production and 0.67–0.87 for the predictive subspace. It loses the power the subspace
gains: the n = 200 rotation at δ = 0.5 and e = 0.1 reads 0.11, against production's 0.06
and the predictive subspace's 0.94.

**What the predictive subspace gives up.**

- **What production sees through its extra components.** The Phase 6 feature-set orientation
  surgery at e = 1.0 is read by production's extra components (`group_difference` capture
  0.20 at a median rank of 4), and by the predictive subspace barely (capture 0.002).
  Production reads its `angle` at 0.66 and the predictive arms at 0.48–0.49.
- **The size of the difference in the band.** At n = 200 and δ = 0.25 the predictive arms
  read a 45° rotation as 18–20° where the population reads 43–45° through the same map. At
  δ = 2.0 they agree within about 4°.

**The pilot's verdict: `keep_production`.** All three coordinate systems read `size_excess`.

- **Size fails on real noise.** On the SEA-AD plasmode's anchor (500 permuted-label replicates,
  the case-study configuration) they reject `delta` at 0.13–0.136 and `shape` at 0.076–0.078,
  where production reads 0.042 and 0.026 on the same replicates. Size holds at every simulated
  design, the weak one included at 500 replicates.
- **No protected power is lost, and the gains are large.** All three gain in 10 of the 18
  δ = 2.0 target cells at the Bonferroni threshold: the SEA-AD table's 22.5° rotation goes from
  0.41 to 1.00. In the stage-effect band, where the CV rank grows to 4–11 while the held-out
  AUROC stays at its ceiling, they gain in 29–30 of 36 target cells. On the plasmode's
  real-noise plant `delta` goes from 0.51 to 0.79–0.82 at e = 0.5.
- **Specificity depends on the metric.** `predictive` adds to production's rotation-into-`shape`
  leak in the band, and `predictive_fitted` leaks at δ = 2.0. `predictive_orthonormal` passes
  both families and removes most of production's own band leak: 0.80 → 0.41 and 0.57 → 0.04
  at n = 200, δ = 0.5.
- **The CV rank sits next to a leak.** One more fit component turns the 45° rotation's
  off-target `shape` at δ = 2.0 from 0.03–0.04 into 0.92–0.99.

Production and `motco analyze` therefore measure in the fitted span's scores, and the predictive
values stay opt-in. The pilot's own rule was that only a paper grade after a `propose_paper_grade`
verdict could adopt another measurement, once the real-noise excess was understood. The sections
below follow that excess, and the decision of 2026-11-25 then re-read the candidates in simulation
alone, with the real-noise readings kept as limits and not as vetoes
([the candidates in simulation alone](#the-candidates-in-simulation-alone)). No default moved.

### The real-noise size excess, diagnosed

A diagnosis re-read the pilot's 800 plasmode units with their labels and RRPP seeds
([report](reports/predictive-size-excess-2026-11-13.md)). Its four reference arms reproduced the
pilot's counts exactly. The guess under test: the two predictive directions of the rank-5 fit
hold its in-sample stage fit (stage R² 0.84 against a held-out AUROC of 0.636), and the reduced
model's residuals in them are not exchangeable across stages, which RRPP's draws assume. Two
checks separate the parts of that guess:

- **Within-stage draws change the null and keep the coordinates.** RRPP's residuals are permuted
  among the donors of each stage only. If the excess comes from mixing residuals across stages,
  it goes away.
- **Out-of-fold coordinates change the coordinates and keep the null.** Each donor's fitted stage
  indicators come from a stage-PLS model fitted without that donor. If the excess needs
  coordinates fitted on the donors they measure, it goes away.

**Verdict: `both_restore`.** Each check alone brings the anchor rates within the size rule the
pilot applied. Rejections in 500 anchor units for `delta` / `angle` / `shape`:

| coordinates | pilot (unrestricted draws) | within-stage draws |
|---|---|---|
| `predictive` | 68 / 11 / 38 | 31 / 17 / 33 |
| `predictive_orthonormal` | 67 / 9 / 38 | 29 / 17 / 32 |
| `predictive_fitted` | 65 / 10 / 39 | 28 / 17 / 33 |
| out-of-fold fitted indicators | — | 8 / 7 / 17 (unrestricted draws) |
| production (`pls_cv`) | 21 / 24 / 13 | 19 / 27 / 19 |

Three readings qualify the verdict:

- **`shape` holds by a small margin.** The within-stage draws remove the whole `delta` excess,
  but little of the `shape` excess, which stays near the size bound and above production's rate.
- **The out-of-fold coordinates carry almost no stage signal.** They hold size, but out of fold
  the stage fit explains about 2 % of the stage indicators' variance at the anchor.
- **Production gains under the same draws.** On the real-noise plant, production under
  within-stage draws gains about as much `delta` power as the predictive coordinates keep. A
  comparison of measurement spaces therefore has to use the same null for both.

The predictive values stay opt-in diagnostics; the diagnosis validates no test. The verdict
opened a separate change, within-stage draws as an opt-in option (next section), whose verdict
does not re-read `predictive_orthonormal`.

### A second cohort: the ADNI anchor

The diagnosis predicted that the excess shrinks as participants per feature grow and is absent
on ADNI. The ADNI anchor ([report](reports/adni-real-noise-anchor-2026-11-17.md)) read that on
`adni_sexdiff`'s metabolomics export (1,501 participants on 298 features), with the sex labels
permuted within stage, at the case study's configuration with the `df` correction. Participants
were subsampled within cells at four design points, 500 units each at 999 permutations: 80, 200
and 500 participants, each subsample with its own fit, and the full cohort, whose units share the
case study's rank-8 fit.

**Verdict: `excess_absent`.** Production and `predictive_orthonormal` both hold size at every
point under the unrestricted draws: their size scope starts at 80 participants and reaches the
cohort. Rejections of 500 for `delta` / `angle` / `shape`, beside SEA-AD's anchor:

| cohort, point | features per participant | fit rank | in-sample stage R² | `pls_cv` | `predictive_orthonormal` |
|---|---|---|---|---|---|
| SEA-AD anchor | 125 | 5 | 0.840 | 21 / 24 / 13 | 67 / 9 / 38 |
| ADNI, 80 | 3.7 | 2 (median) | 0.152 | 14 / 12 / 23 | 10 / 16 / 22 |
| ADNI, 200 | 1.5 | 3 | 0.088 | 26 / 20 / 26 | 25 / 10 / 27 |
| ADNI, 500 | 0.6 | 5 | 0.085 | 17 / 20 / 20 | 17 / 21 / 29 |
| ADNI, cohort | 0.2 | 8 | 0.086 | 25 / 32 / 28 | 29 / 20 / 18 |

- **SEA-AD's excess does not transfer to ADNI.** This is the size part of the second condition
  under which `predictive_orthonormal` could be reopened, met for ADNI only. Its gain over
  production at ADNI's design and its specificity there were read next and read `power_loss`
  (next section), so it stays an opt-in diagnostic.
- **Production has a second real-noise reading.** Its size holds on ADNI's own noise at every
  point, at the case study's configuration. The cohort's rates are conditional on its one fit, as
  SEA-AD's anchor rates are.
- **What it does not say about the mechanism.** ADNI's stage signal is weak: the held-out AUROC is
  0.52–0.60 and the out-of-fold stage fit is nil or negative, so at the ranks its CV selects the
  in-sample fit is 0.085–0.152, far below SEA-AD's 0.840. Forced ranks 8 and 19 bring it up to
  0.935 at 80 participants, but there the scores themselves exceed (`shape` 41 of 500 at rank 8 and 200
  participants), so the fixed-rank grade is `reference_exceeds`. Whether an over-fitted fit on
  ADNI's noise gives the predictive subspace SEA-AD's excess stays unread, and production's size
  depends on a rank its CV does not select here.

**What a size reading licenses.** The decision carries a scoping rule, declared before the
reading. A real-noise size reading speaks for its export and the design points it was read at,
and nothing is interpolated or extended beyond them. Cohorts do not vouch for one another: the
hold on ADNI does not lift SEA-AD's veto, which stands for SEA-AD's design. Size alone admits
nothing: reopening an option at a design also needs a gain over production there in simulation
and specificity there, each under its own predeclared decision. Features per participant, the
selected ranks and the in-sample fit describe the points and license no reading at another
design.

### Gain and specificity at ADNI's design

The next reading at ADNI's design ([report](reports/adni-gain-specificity-2026-11-17.md)) planted
known differences of the stage program, on ADNI's own blocks and in the simulation of its design.
On ADNI's blocks the sex labels are permuted within stage at 750 participants subsampled within
cells and at the full cohort of 1,501. A plant edits the covariate-adjusted stage configuration
(the stage coefficients of `features ~ stage + covariates`, which the trajectory model measures)
and adds the edit to the second group's rows. It is a stretch about the centroid (intended `delta`),
a rotation by 90°·e (`angle`), or a bend of the middle stage (`shape`). A translation along the net
displacement plants a group main effect and is a size control. The simulation uses the ADNI-design
construction with stage-span plants under the planted scale. Production (`pls_cv`) and
`predictive_orthonormal` read the same fit on every unit, with the `df` correction: 9,800 units, 500
on a control and 200 on a plant, at 999 permutations.

**Why a plant has two references.**

- **In sample.** The edit of the analysed sample's own configuration. Under the label permutation
  both groups' expected configuration is the sample's, so the edit is the exact difference, and a
  stretch has no intended `angle` or `shape`. It lies where the fit already looks: the fitted span
  keeps 0.925 of that configuration at 750 participants and 0.957 at the cohort.
- **Held out.** The edit of the configuration of the 751 participants outside the sample, which no
  fit was built on. The span keeps 0.536 of it. Its split-half reliability gives about 0.3 of its
  energy as the cohort's stage program (Spearman–Brown 0.285, median unit), so its off-target truth
  is not exact and no off-target rate of a held-out plant was judged. The cohort has no held-out
  plant.

A difference along the cohort's true program lies between the two, so each target rate is reported
on both.

**Verdict on `predictive_orthonormal`: `power_loss`.** Protected power (S2) fails, and so does
specificity (S3) in simulation. Size holds for both arms on every added control, including the
translation, and the gain holds.

- **The loss: an in-sample rotation of 90°.** Production's `angle` rejects it in 0.285 of units at
  the cohort and the candidate in 0.05. Production alone rejects 47 units and the candidate alone
  none, below the family's ceiling. At 750 participants the rates are 0.235 and 0.185. That rotation
  cancels much of the pooled stage signal: the CV falls to rank 2 in most units (held-out AUROC
  0.52). Among the cohort's units above rank 2, production reads `angle` in 51 of 85 and the
  candidate in 6.
- **The simulated specificity failure: stretches read as `shape`.** The candidate rejects a doubled
  stretch by `shape` in 0.295 of units against production's 0.06 (0.11 against 0.045 at e = 1). A
  90° rotation reads by `delta` in 0.08 against 0.035.
- **On ADNI's in-sample plants the candidate adds no off-target rejection.** It removes most of
  production's rotation-into-`shape` leak: at 90° production alone rejects `shape` in 59 units at
  750 participants and 57 at the cohort, the candidate alone in none.
- **The gains are real but do not decide.** In simulation the candidate gains in 5 of 8 target
  cells (`delta` 0.12 → 0.485 at a stretch of 0.5, `angle` 0.075 → 0.325 at a rotation of 0.5). On
  ADNI's noise it gains in 3 of 6 held-out and 8 of 16 in-sample target cells (recorded).

So at ADNI's design its two measured dimensions give up a rotation that cancels the pooled stage
signal, which production reads through its extra components, and, in simulation, specificity on
stretches. The reopening condition is not met for ADNI, and `predictive_orthonormal` stays an
opt-in diagnostic. Only a later paper-grade run could change a default. That run was the simulation-only
reading of 2026-11-25 ([below](#the-candidates-in-simulation-alone)), which reproduced this
specificity failure and scoped the candidate to three design families.

**What production detects on ADNI's noise.** These are production's rates alone, which hold whatever
the verdict. A held-out plant bounds the detectable effect from above, an in-sample one from below.
Target rejection rates against the 0.80 floor:

| point, reference | `delta`, stretch 0.25 / 0.5 / 1.0 / 2.0 | `angle`, rotation 0.25 / 0.5 / 1.0 | `shape`, bend 0.5 / 1.0 |
|---|---|---|---|
| 750, in sample | 0.175 / 0.665 / **0.995** / — | 0.025 / 0.14 / 0.235 | 0.115 / 0.22 |
| 750, held out | — / 0.22 / **0.855** / 1.0 | — / 0.075 / 0.345 | — / 0.055 |
| cohort, in sample | 0.255 / **0.825** / 1.0 / — | 0.10 / 0.23 / 0.285 | 0.185 / 0.40 |

- **`delta`** reaches the floor from a stretch of e = 1 at 750 participants on both references, and
  from e = 0.5 in sample at the cohort.
- **`angle` and `shape`** reach it nowhere, so a non-rejection of either stays uninformative on ADNI's
  noise, as item 9 found in simulation.
- **Off-target, production leaks.** Its 32 off-target readings on the in-sample plants have 10 above
  the bound (16 of 200) and 7 above the ceiling (20). A rotation of the stage program is read by
  `shape` more often than by `angle` (0.395 against 0.235 at 750 participants, e = 1), and a stretch
  of 1.0 by `angle` (0.105 and 0.155). On ADNI's noise a production rejection says that the
  trajectories differ, not how.

**Outside the stage span** (recorded, not judged). A rotation of the net displacement toward a
seeded direction orthogonal to the sample's stage span does not stay outside the fit on ADNI's
noise: the CV selects rank 19 and the span keeps about half the plant. Rejections of 200 for `delta`
/ `angle` / `shape`:

| point, effect | `pls_cv` | `predictive_orthonormal` |
|---|---|---|
| 750, 0.25 | 28 / 24 / 22 | 66 / 77 / 147 |
| 750, 0.5 | 152 / 167 / 108 | 180 / 139 / 196 |
| cohort, 0.25 | 56 / 127 / 43 | 64 / 138 / 193 |
| cohort, 0.5 | 199 / 200 / 117 | 193 / 192 / 200 |

Both arms reject, and the candidate reads the rotation as `shape` above all. Outside the stage span
the split test's complement is the designated detector. Its reading on ADNI's noise is not this
change's, and these cells are where it starts.

**What the verdict licenses.** The reading speaks for ADNI's export, the two design points and the
simulated table, and nothing is extended to 80, 200 or 500 participants. At the full cohort, power
and specificity were read on in-sample plants and in simulation only; no held-out plant exists
there. SEA-AD's veto stands for SEA-AD's design, ROSMAP has no reading, and `keep_production` stands.

### The latent plasmode on ADNI: gate failed

The held-out reference above keeps 0.536 in the span, but it is mostly estimation noise, so its share
is not the share of ADNI's stage program. The latent plasmode
([report](reports/adni-latent-plasmode-2026-11-18.md)) estimated the program's own share from two
independent halves of the participants outside the analysed sample. With `m1`, `m2` the halves'
covariate-adjusted stage configurations and `Q` the span fitted on the sample, `tr(m1·Q·Qᵀ·m2ᵀ)` and
`tr(m1·m2ᵀ)` are unbiased for the program's energy inside the span and in total, because the halves'
noise is independent. The run read 2,000 units of ADNI's blocks at 80, 200, 500 and 750 participants,
and 7,200 units of Gaussian cohorts with ADNI's design and a known program, which calibrated the
estimator.

**Verdict: `gate_failed`, so no capture is stated.**

- **The gate's bias criterion failed.** At the calibration's full strength the estimator reads the
  capture 0.035 to 0.077 too low. At the strength meant to match ADNI its spread across synthetic
  cohorts (SD 0.57 to 1.79) left the ±0.05 limit unmeasurable at 24 cohorts.
- **The reading would not have resolved either.** ADNI's program energy (0.70 to 0.78 in pooled SDs)
  is not above the null level at 80 participants, and no interval is narrower than ±1.13 against the
  limit ±0.15. Every unit's halves come from nearly the same remainder of one cohort, so more units
  and splits do not shrink the spread.

**The diagnosis: `information_limited`** ([report](reports/adni-latent-plasmode-diagnosis-2026-11-18.md)).
It re-read the run's records with no new units.

- **The estimator is sound.** A unit's two cross-products are unbiased for their truths, and pooled
  over the calibration's 24 cohorts the ratio sits on its truth. The gate's bias is that of a ratio
  with a noisy denominator, within one cohort.
- **The spread belongs to the cohort.** 89 to 99 % of the variance of a cohort's mean denominator is
  between cohorts, so more units or splits of ADNI do not narrow it.
- **ADNI's program does not clear it.** Its energy is 1.2 to 1.9 cohort-level standard deviations from
  zero under every stand-in for that spread. So no two-sided 95 % interval for the capture (Fieller's,
  the interval for a ratio) is bounded at any point.

**What ADNI can say: an upper bound** (recorded, not judged). A capture lies in [0, 1]. Within that
range the same intervals bound it from above: production's span holds at most 0.46 to 0.57 of ADNI's
program at 80 participants and 0.52 to 0.65 at 200, depending on the stand-in. These are bounds, not
estimates.

What stays as it was: the only capture of a weak stage program is the simulated 0.10, and a
held-out share on ADNI mixes program and noise. A resolved real-noise capture waits for a larger
cohort or several cohorts.

## The candidates in simulation alone

The candidates above were kept out of production by real-noise readings. `predictive_orthonormal` was
vetoed by the SEA-AD plasmode's size and ADNI's protected power. Block weighting and sparse
stage-PLS were set aside by a pilot whose gain rule counted only the weak design and the SEA-AD plant.
On 2026-11-25 they were re-read in simulation alone. The run used 58,400 datasets, each read by every
arm on the same draws, in five design families, under a decision fixed before any unit ran
([report](reports/candidate-simulation-2026-11-25.md)). Production reproduced every committed count
it was compared with (354 rows).

**Verdict: `scoped_candidates`.** No arm qualifies everywhere, so no default changes. Labels by family:

| arm | `core` (δ = 2.0, n = 80 / 200 / 500) | `weak_stage` (δ = 0.5, δ = 1.0 at n = 320, the band) | `four_stages` (n = 200, δ = 2.0 / 0.5) | `unbalanced` (SEA-AD table at δ = 2.0 / 0.5, share 0.8) | `adni_design` | stage dispersion |
|---|---|---|---|---|---|---|
| `predictive_orthonormal` | qualifies (2 of 27 gains) | qualifies (18 of 27) | qualifies (8 of 18) | specificity_excess | specificity_excess | fails |
| `weighted` | qualifies (8 of 27) | size_excess | qualifies (7 of 18) | qualifies (10 of 27) | no_gain | fails |
| `sparse_block` | no_gain (`n200` only) | specificity_excess (two designs) | not run | not run | not run | not run |

**Where a candidate beats production.**

- **`predictive_orthonormal` gains where production's CV rank exceeds K − 1**, and only there. Where the rank is
  K − 1 it measures production's subspace in another metric and reads alike.
    - The 9° rotation at n = 200, δ = 0.5 (rank 3) goes from 0.080 to 1.000.
    - At four stages and δ = 0.5 (rank 4) the same rotation goes from 0.080 to 0.970.
    - The band's stretch at e = 1 (rank 10) goes from 0.460 to 0.995.
    - The ADNI design's stretch at e = 1 (rank 19) goes from 0.535 to 0.990.
    - At n = 80, among the rotation units where the CV picked rank 3, production rejects 0 of 13 and the candidate
      13 of 13 (e = 0.1).
- **`weighted` gains a few points broadly** (mean paired difference +0.04 to +0.08 over a family's target cells).
  Examples: a bend at n = 80 goes from 0.485 to 0.745, and the 9° rotation at δ = 1.0, n = 320 from 0.725 to 0.995.
  The weighting changes which directions the fit finds, not the rank.

**What each gives up.** No arm loses protected power in any family, and no candidate loses a feature-set surgery
cell or an out-of-span rotation by the 0.10 margin. `weighted` gains on 16 of the 18 surgery cells, and the
predictive arm on 2.

- **`predictive_orthonormal`.**
    - **Unbalanced:** specificity. At share 0.8, bends are read as `angle` in up to 0.110 of units, against a
      ceiling of 0.100.
    - **ADNI design:** specificity. A doubled stretch is read as `shape` in 0.295 against production's 0.060.
    - **Stage dispersion:** size (below).
- **`weighted`.**
    - **Weak stage:** size. `angle` at δ = 1.0, n = 320 reads 0.082 and 0.090 against a ceiling of 0.078, where
      production reads 0.070 and 0.076.
    - **ADNI design:** no gain.
    - **Stage dispersion:** size (below).
    - Its `delta` is in the weighted metric.
- **`sparse_block`.** On the band it reads a doubled stretch as `shape` (0.135 against 0.050). It gains nothing at
  n = 200, where its CV keeps the dense fit, and it costs about seven production fits.

**Unequal noise by stage.** Ten null designs scale the noise SD by stage, in both groups, about unchanged means.
The patterns are the square roots of the within-stage diagnosis's multipliers and those multipliers taken as SDs.
They were read on both SEA-AD tables and at balanced n = 200. Rejections of 500 against a ceiling of 42 (m = 60):

- **Production holds:** 2 of 60 readings above the bound and none above the ceiling. It is conservative where the
  last and largest stage has the widest noise at δ = 0.5 (`delta` 4–11).
- **Both candidates fail where the largest stage has the narrowest noise.** This is the direction of the SEA-AD
  excess.
    - `predictive_orthonormal` has 4 readings above the ceiling (up to 45, `shape` and `delta`).
    - `weighted` has 4 above the ceiling, all on the SEA-AD table at δ = 2.0 (`delta` 48–49, `shape` 44–50).
- **Within-stage draws, on the same units (recorded).** Production's still holds. The candidate's bring every
  narrow-pattern reading under the bound but exceed once elsewhere (`shape` 43 under the strong wide pattern).

So the mechanism the SEA-AD diagnosis named reaches the statistics through a fit on simulated features too, at a
smaller size (0.090 against SEA-AD's 0.134). Production's scores do not carry it.

**How far it carries.**

- **Simulated noise only.** The map was read on 658 Gaussian features on three blocks, at 1 to 8 features per
  sample, with three or four stages.
- **The real-noise readings did not enter the decision.** They stand as limits:
    - `predictive_orthonormal`: SEA-AD `size_excess` (item 18, diagnosed `both_restore`), ADNI `excess_absent`
      (item 21) and ADNI `power_loss` (item 22, the in-sample 90° rotation);
    - `weighted`: `no_gain` (item 17);
    - `sparse_block`: `size_excess` on the SEA-AD anchor at 100 replicates, where production read the same rate
      (item 17).
- **Size at many features per sample** was read afterwards in simulation, for production ([many null features](#many-null-features)) and for the candidates ([below](#the-candidates-at-many-null-features)).

A rule that recommends an arm from a cohort's design would read the CV rank against K − 1 and the residual
dispersion by stage. It is a separate change.

## The permutation null: unrestricted or within stage

RRPP tests the group × stage interaction by permuting the reduced model's residuals
(Freedman–Lane). The two nulls the package offers differ in what they assume:

- **Unrestricted draws** (the default) assume the residuals are exchangeable across all samples:
  any sample's residual may land in any stage.
- **Within-stage draws** (`permutation_strata="stage"`, `--permutation-strata stage`, 0.25.0)
  assume they are exchangeable only within each stage. Each draw permutes every stage's residuals
  among that stage's samples, so every stage's pooled mean stays at its fitted value and only the
  group assignment within a stage is randomized.

**When the choice matters.** When the residual spread differs by stage, the unrestricted draws
move residuals between stages of unequal spread and mis-size the null, in a direction the design
sets. On Gaussian data with no group difference on the SEA-AD cell table (stages of 20 / 20 / 40;
1,000 replicates per cell, rejections of 1,000 for `delta` / `angle` / `shape`):

| stage variances | unrestricted | within stage |
|---|---|---|
| equal (d = 2) | 66 / 59 / 55 | 66 / 57 / 53 |
| largest stage narrowest, doubled (d = 5) | 102 / 56 / 93 | 52 / 58 / 48 |
| largest stage widest, doubled (d = 2) | 34 / 28 / 24 | 57 / 38 / 38 |

The unrestricted null is liberal when the largest stage is the narrowest (the predictive
coordinates' pattern on the SEA-AD anchor) and conservative when it is the widest (the scores'
pattern); the within-stage null reads 0.034–0.066 across all ten cells.

**The pilot's verdict: `specificity_excess`**
([report](reports/within-stage-permutation-2026-11-16.md)). On 19,800 units under a decision fixed
in advance, the within-stage null on production's scores:

- **holds size** in all four families: the simulated controls (0.01–0.09 at 100 units), the weak
  design, 500 SEA-AD label draws no run had read (production 32 / 26 / 23 of 500) and the
  dispersion cells;
- **keeps protected power** at its limit, losing `angle` on three orientation cells (for example
  0.96 → 0.86 on the SEA-AD table's rotation e = 0.5);
- **fails specificity in the stage-effect band.** On in-span rotations at δ ≤ 1.0 it adds
  off-target `delta` and `shape` rejections above the bound, in excess of production's: 7
  readings against 4 allowed (for example `delta` 0.08 → 0.21 at the SEA-AD table, δ = 0.5,
  rotation e = 0.5). Production's own band leak goes from 12 to 23 of 72 readings above the bound.
  At δ = 2.0 no off-target reading is above the bound.

**On ADNI's noise it does not hold at the cohort.** In the ADNI anchor
([report](reports/adni-real-noise-anchor-2026-11-17.md) §5) the within-stage null on production's
scores holds at 80, 200 and 500 subsampled participants, but at the full cohort of 1,501 it rejects
`delta` 35 and `angle` 38 of 500, above the bound and, for `angle`, above the ceiling. It rejects
more than the unrestricted draws on the same units there (`delta`: 10 units against none). The
cohort's units share one fit, so these rates are conditional on it. `predictive_orthonormal` under
the within-stage draws holds at every ADNI point.

**What it means for an analysis.** The unrestricted draws stay the default of `RRPP`, the harness
and `motco analyze`. The within-stage null is an opt-in, documented null: it holds size where the
stage dispersion is unequal, and on a rotation in the fitted span it reads more off-target `delta`
and `shape` than the unrestricted null, so a within-stage `delta` or `shape` rejection beside an
`angle` difference is not evidence of a size or shape change. No case study reports within-stage
p-values as its test. The split interaction test and the interaction scan draw their own nulls
unrestricted and reject the setting.

**The predictive coordinates under the same draws.** `predictive_orthonormal` measured with
within-stage draws against production with within-stage draws qualifies by the pilot's four
criteria: it holds size (its fresh-anchor `delta` 36 of 500, at the ceiling), loses no protected
power, passes both specificity families and gains in 10 of the 18 δ = 2.0 target cells (the SEA-AD
table's rotation e = 0.25: 51 units only it rejects, none only production rejects). The reading
was recorded only, because the null failed first; the predictive values stay opt-in diagnostics.

## Testing outside the span: the split interaction test

The production statistics cannot see a difference outside the fitted span, and no
measurement space sees it without losing in-span power (above). The split interaction
test (`motco.stats.interaction.interaction_split_test`; `motco analyze --span-split-test`)
asks the out-of-span question without a space. It takes the group × stage interaction
energy of the standardized features, in the fitted PLS model's input coordinates, and
splits it exactly into three parts, each tested by a trace pseudo-F under Freedman–Lane
permutation:

- **`total`**: is there a group × stage difference anywhere in the measured features?
- **`span`**: is there one inside the fitted span, where `delta`, `angle` and `shape`
  decompose it?
- **`complement`**: is there one outside it, where they cannot see it?

The basis is the fitted stage-PLS span. It never sees the group labels and is never
refitted, so its draws are RRPP's at the same seed.

**"Span" means the fitted span, not the population stage program.** At a strong stage
signal the two nearly coincide: the fitted span keeps 0.90–0.97 of the pooled stage means.
At a SEA-AD-like stage signal the fitted span keeps only 0.10 of the population program
([comparison](reports/latent-space-comparison-2026-11-04.md), §9). There a difference
along the true program can fall outside the fitted span.

**Reading the parts.**

- **A `complement` rejection** means the groups differ by stage with energy outside the
  fitted span. It does not mean one group uses a different molecular program. Part of an
  in-span difference can reach the complement: the 3–7 % of its energy the fitted span
  misses, plus what the sample scaler moves there. A 45° in-span rotation is rejected by
  the complement in 0.35 (n = 200) and 0.32 (SEA-AD table) of replicates. At a weak stage
  signal the complement also contains whatever the fitted span missed of the program.
- **A `span` rejection** means the difference has energy inside the fitted span. There
  `delta`, `angle` and `shape` say how it differs; the span part only says that it does.
  It is less powerful than the targeted statistics: magnitude 0.56 against `delta`'s
  0.74, a half-step bend 0.72 against `shape`'s 1.00 (n = 200).
- **A non-rejection of `complement` or `total`** is uninformative unless power has been
  shown at the design and for the kind of difference. On the SEA-AD blocks, a planted
  difference on 20 of 10,000 features at 2–3 within-stage SDs is rejected by no part
  above the null rate (0.02–0.05), as by `angle`. An energy test spreads over every
  coordinate, so a sparse difference does not register.
- **The in-span share** (`span_share`) is descriptive. It must be read against the share
  a null analysis gives at the same rank and design, never against 0. Components beyond
  K − 1 follow the total covariance, where the noise's interaction energy also sits. At
  the plasmode anchor (rank 5) the null share is 0.24; at a two-component span at n = 200
  it is 0.006.

**Why a ratio.** RRPP permutes the reduced model's residuals, whose mean square is RSS/n,
not RSS/(n − r). An energy statistic carries that shrinkage into its null, and summed over
thousands of coordinates the null concentrates, so a few percent of scale becomes many
null standard deviations. The pseudo-F computes its numerator and denominator from the
same permuted residuals, so the scale cancels. At the plasmode anchor the uncorrected
interaction SS rejects the null complement in 0.268 of replicates; the pseudo-F on the
same draws rejects in 0.012.

**What it does not provide.** No geometry: the split test says whether and where the
groups differ, never how. It does not replace `delta`, `angle` or `shape`, and it does not
find sparse differences: the [per-feature interaction scan](#testing-feature-by-feature-the-interaction-scan)
does. A group-aware space refitted per permutation is roadmap item 16's remaining follow-up
([roadmap](roadmap.md)).

**Validation: `split_validated`** (2026-11-05, [report](reports/span-split-2026-11-05.md),
500 × 999 at the controls, 100 × 999 elsewhere, on the latent-space comparison's and the
plasmode's own units):

- **Size** holds on three simulated designs (the 18 control rates read 0.032–0.058,
  against a per-cell bound of 0.0695) and on the SEA-AD blocks at the case study's
  configuration (total 0.040, span 0.050, complement 0.012).
- **Out-of-span power.** The complement rejects the 45° out-of-span rotation in 1.00
  (n = 200) and 0.68 (SEA-AD table) of replicates, where `angle` reads 0.08 and 0.10.
- **Localization.** As the rotation tilts out of the span, the span part falls
  (1.00 → 0.52) and the complement rises (0.35 → 1.00).
- **At SEA-AD's stage signal** no part has power for any plant, and the complement holds
  size there (0.05–0.06), where `concat`'s `angle` did not.

## Testing feature by feature: the interaction scan

Every test above pools the group difference over many dimensions: `delta`, `angle` and
`shape` over the fitted span, the split test's parts over their coordinates. A difference
confined to a few features does not register in any of them. The SEA-AD plasmode's
20-feature plant was rejected at the null rate by all six. The per-feature interaction scan
(`motco.stats.interaction.interaction_feature_scan`; `motco analyze --interaction-scan`)
tests the group × stage interaction of each standardized feature on its own:

- **Per feature**, the interaction F with the covariate-adjusted full and reduced
  trajectory models, the effect RRPP and the split test test.
- **Globally**, the permutation p-value of the largest F over the features.
- **Feature by feature**, a Westfall–Young step-down max-T adjusted p-value, which controls
  the familywise error rate over all scanned features. A **hit** is a feature with adjusted
  p ≤ 0.05.

The draws are RRPP's Freedman–Lane draws at the analysis's seed, with its residual
correction. The scan uses neither the latent space nor the bootstrap, so latent adjustment
and attribution leave it unchanged.

**Reading a hit.** A hit says that this feature's covariate-adjusted group difference
changes across stages, with the familywise error rate over all scanned features controlled
at 0.05. The per-stage differences in `interaction_scan.csv` (the second group minus the
first, at each declared stage, in standardized units) show how. A hit does not say that
the feature drives a latent trajectory difference, and correlated neighbours of a
differing feature can be hits too.

**Reading a non-rejection.** A scan without hits is uninformative unless power has been
shown at the design and effect. At the plasmode's design (n = 80, six covariates, 10,000
features), a ramp to 2 within-stage SDs on 20 features is detected in 0.692 of replicates,
and the median scan names one of the 20. A ramp to 3 SDs is detected in every replicate,
and half the 20 are named.

**Why the maximum, not the sum.** The split test's complement sums interaction energy over
thousands of coordinates, and the noise in that sum grows with their number, so a few
features' energy is lost. A maximum pays only for the search: its threshold grows like the
logarithm of the feature count. The scan therefore targets differences on few features,
and the complement targets differences spread over many. The simulation shows the division
([report](reports/interaction-scan-2026-11-09.md), §6). The scan is weak where a difference
spreads thinly: magnitude 0.09 against `delta`'s 0.74, and a weak bend on the SEA-AD table
0.20 against `shape`'s 0.70. With 498 features the search is cheap, so the scan also matches
or beats the complement on a 45° out-of-span rotation (1.00 / 0.96 against 1.00 / 0.68).
The complement still wins at half that rotation on the SEA-AD table (0.31 against 0.16).

**The scan, attribution and the split test make different claims.**

- **Attribution** ranks features by their contribution to a latent difference that was
  already detected, and makes no error-rate claim.
- **The scan** tests each feature's interaction directly, under familywise control, without
  a latent space. On the plasmode its 20 largest F hold 0.473 / 0.887 of the plant at
  2 / 3 SDs, against attribution's 0.227 / 0.432. The plasmode's attribution verdict
  (`attribution_leg_failed`) is unchanged: the scan is a new test with its own predeclared
  rule, not a rescue of attribution's.
- **The split test** says whether the groups differ by stage inside or outside the fitted
  span; the scan says on which features.

**What it does not provide.** No geometry: the scan names features whose stage pattern
differs between the groups, never how the trajectories differ. It is not a driver analysis.
Its F is the plain per-feature F, not a variance-moderated one. Its familywise threshold is
common to all features, and on the SEA-AD export one block's null is heavier: ATAC gives
0.618 of the null maxima with half the features, so the threshold leans on ATAC. The
by-block scan ([below](#scanning-by-block)) gives each block its own share of the error.

**Validation: `scan_validated`** (2026-11-09, [report](reports/interaction-scan-2026-11-09.md),
on the split-test validation's own units, which it reproduced exactly):

- **Size** holds on three simulated designs (the six control rates read 0.048–0.058,
  against a per-cell bound of 0.0695) and on the SEA-AD blocks at the case study's
  configuration (0.042).
- **Familywise control.** Under the plasmode's partial null, a feature outside the planted
  set is a hit in 0.042 of replicates at 2 and at 3 SDs.
- **Sparse gain.** At 3 SDs the scan rejects in 1.000 of replicates, against 0.016–0.048 for
  `delta`, `angle`, `shape` and the three split parts on the same units. At 3 SDs, 0.995 of
  its hits are planted features.

### Scanning by block

One maximum over every feature lets the block that most often gives the largest null F
set every block's bar. A block with many features, or with heavier-tailed noise, takes
most of the familywise error, and a small block's features face a threshold set by the
large block's search. The by-block scan (`motco analyze --interaction-scan-by-block`;
[API](api/analysis.md#by-block)) runs the same step-down within each declared block, on
the same draws, and tests each of the K blocks at 0.05/K.

**Reading a by-block hit.** The claim is the joint scan's: this feature's covariate-adjusted
group difference changes across stages, with the familywise error over all scanned
features controlled at 0.05. What changes is who carries the error. Each block gets 0.05/K
whatever its size or noise, so each block has about the same chance of a false hit.

**When to use it.** When the blocks differ in size, or their noise is known to differ.
With equal blocks it mostly moves detection from the heavier-tailed block to the other
at the same total. Only K = 2 has been measured; with many small blocks each gets only
0.05/K.

**Validation: `by_block_validated`** (2026-11-10, [report](reports/interaction-scan-blocks-2026-11-10.md),
on the interaction-scan validation's units, whose joint scan it reproduced exactly, plus an
unequal export with RNA cut to 500 of its 5,000 features):

- **Size and familywise control hold.** The six simulation controls read 0.046–0.058. On
  real noise the global rate reads 0.040 (SEA-AD export) and 0.044 (unequal export), and a
  feature outside the planted set is a hit in 0.040 and 0.044 of units.
- **The error is shared.** At the unequal export's anchor the joint scan puts its false
  hits almost all in ATAC (0.052 of units against RNA's 0.004); by block they read 0.030
  and 0.016.
- **No global power is lost, and the small block gains.** On the unequal export the global
  rate at 2 SDs rises from 0.760 to 0.892. RNA recall rises from 0.069 to 0.158 (2 SDs) and
  from 0.570 to 0.755 (3 SDs), while ATAC's falls from 0.076 to 0.058 and from 0.575 to
  0.500. On the SEA-AD export the two blocks' mean recall is unchanged (0.059 at 2 SDs).
- **Bonferroni costs little at K = 2.** The block maxima are weakly correlated (median
  Spearman 0.18–0.20 on the exports), and a minP combination would have rejected at most 2
  more units of 500.

The joint scan stays the default; the by-block combination is opt-in.

## Against the default analysis: the univariate baseline

The analysis a reader runs first has no integration: a group × stage interaction test on
each feature. The interaction scan is that test, validated above as a complement for sparse
differences. The [univariate-baseline report](reports/univariate-baseline-2026-11-23.md)
(2026-11-23) judges it as a competitor for detection, on one production fit per unit and
under one decision fixed before any unit ran.

**What each side tests.**

- **The trajectory test** asks whether the group difference in the stage program, inside
  the fitted span, changes size, orientation or shape. It enters as one test: the smallest
  of the `delta`, `angle` and `shape` p-values at 0.05 / 3.
- **The per-feature test** asks whether any feature's group difference changes across
  stages. It is the plain interaction F of each standardized feature under the same models
  (a moderated statistic was not an arm), and it has three combinations, each read as one
  test at 0.05:
    - its maximum, under max-T permutation (`scan`);
    - any Benjamini–Hochberg discovery at 0.05 on the F p-values (`fdr`), the reading most
      analyses report;
    - its sum, which is the split test's `total` part.

**Which side leads** (658 simulated features on three blocks, 71 signal cells, paired exact
tests with a 0.10 margin; verdict `complementary`):

| plant family | production leads | per-feature test leads | for example (production; `fdr`) |
|---|---|---|---|
| stretch of the stage program (stage span; surgery magnitude) | 12 cells, at small effects at every design | none | n = 500, surgery e = 0.02: 0.770; 0.074 |
| bend inside the span | 4 cells, at e = 0.1 (n = 80, 200) and at δ = 0.5 | none | n = 200, e = 0.1: 0.860; 0.420 |
| rotation inside the span | none | 3 cells: n = 80 at e ≤ 0.25, δ = 0.5 at e = 0.25 | δ = 0.5, e = 0.25: 0.410; 0.995 |
| rotation outside the span | none | 5 cells, at n = 80 and 200 and at δ = 0.5 | n = 200: 0.720; 1.000 |
| surgery orientation and shape | none | 13 cells: all six at n = 80 and at n = 200, one at n = 500 | n = 80, orientation e = 0.5: 0.482; 1.000 |

The rest (34 cells) are unresolved, 30 of them with both sides at 0.88 or more. The rule is
the span principle seen from the other side:

- **A stretch or a small bend** moves every feature of the stage program a little, in the
  direction the fit measures. No single F crosses its threshold, and the trajectory statistic
  pools them. At n = 200, a stretch at e = 0.05 reads 0.815 against `fdr`'s 0.235.
- **A permutation surgery or an out-of-span rotation** moves few features far, outside the
  span. Each F is large, and the span holds 0.3–1.2 % of the difference (up to 17 % for a
  rotation on 20 features).
- **An in-span rotation** is visible to both. The per-feature test wins only where the fit
  is weakest: at n = 80, or at a weak stage effect where the CV rank inflates.

**What only the trajectory test can claim.** The per-feature test has no geometry: it names
features, and it cannot say whether a difference is one of size, orientation or shape.
Production's statistics name the kind only as far as its off-target rates hold. The grade is `detects_only`: at n = 200 with a weak stage effect (δ = 0.5), a 45°
rotation is read as `shape` in 0.665 of units. A production rejection names a group × stage
difference; the statistic that rejects is a reliable name for its kind at δ = 2.0 and not at
every design.

**The per-feature combinations differ in size.** `fdr` (at most 0.062 on the nulls) and
`total` (at most 0.060) hold. The max-T `scan` runs above its level at n = 80 on three blocks
(0.076 and 0.070 against a bound of 0.0695) and is not an admissible baseline there. A case
study that reports the per-feature test beside the trajectory test should fix which combination
it reads, and its multiplicity policy, before any real-label reading.

**Limits.** Every number holds at 658 simulated features with Gaussian noise and one variance
per feature. There the plain F is exact and a moderated statistic has nothing to add. Real
methylation, expression and proteomics blocks hold far more features and noisier ones, and no
real-noise reading of either side exists on them (roadmap open item 2).
`concat` was not run (cost); its comparison is the
[latent-space comparison](reports/latent-space-comparison-2026-11-04.md)'s. The map depends on
the plant families chosen; how real differences divide between diffuse and concentrated forms
is not known.

## A weak stage effect against sample size

The production space is fitted to the stage program, so a weak stage effect weakens the
fit: the CV rank inflates, `delta` and `shape` lose power, and a rotation is read as `shape`.
The [stage-effect scaling report](reports/stage-effect-scaling-2026-11-24.md) (2026-11-24)
asks whether more samples buy that back. In the generator, a design's information about the
stage program grows as δ√n. Each weaker design is therefore paired with a committed design
at the same δ√n, and the two are compared cell by cell under one decision fixed before any
unit ran. The per-feature `fdr` arm, which uses no stage fit, controls the pairing.

**The verdict is `mixed`.** A weak stage effect is not just a smaller sample. Labels by plant
family over five pairs (costs / gains / unresolved, production omnibus, Fisher's exact test at
0.025 / 53 with a 0.10 margin):

| plant family | weaker design costs | weaker design gains | for example (weaker; match) |
|---|---|---|---|
| stretch of the stage program | none | 6 of 15: at δ = 1.0 against δ = 2.0, and at the calibrated weak signal | δ_c / 2, n = 1,280 against δ_c, n = 320, e = 1: 0.805; 0.330 |
| bend inside the span | none | 3 of 15, at δ = 1.0 | δ = 1.0, n = 320 against δ = 2.0, n = 80, e = 0.1: 0.665; 0.365 |
| rotation inside the span | 1 of 15: the smallest rotation at δ = 0.5 | 3 of 15: at δ = 0.5, e = 0.25, and at δ = 0.25 | δ = 0.5, n = 1,280 against δ = 2.0, n = 80, e = 0.1: 0.250; 0.820 |
| rotation outside the span | 2 of 8, at δ = 0.5 | none | 20 features: 0.375; 0.835 |

- **The control moved once.** `fdr` is unresolved in 52 of 53 pair-cells. Its one label is a
  gain on an out-of-span rotation that production does not share, so no production label was
  set aside. In 39 pair-cells `fdr` sits at 0.97 or more, or at 0.10 or less, on both sides, so
  it constrains the pairing less than its count suggests.
- **Stretches and bends follow δ√n or do better.** At δ = 0.5 with n = 1,280 they match δ = 2.0
  with n = 80 within 0.055. At δ = 1.0 they gain up to 0.300.
- **Small rotations cost below δ = 1.0.** Along δ√n = 17.9, a rotation at e = 0.1 reads 0.820 at
  δ = 2.0, 0.690 at δ = 1.0 and 0.250 at δ = 0.5. At e = 0.25 the δ = 0.5 design catches up
  (0.985 against 0.855).
- **The incidental route weakens with δ.** Production sees an out-of-span rotation only through
  incidental routes, and they are weaker at δ = 0.5 than at δ = 2.0 at the same δ√n.

**Sample size does not restore the naming.** The grade asks whether production's off-target
statistics hold on the cells it detects (design by design, the committed ones regraded from
their table):

| δ | designs | grade |
|---|---|---|
| 2.0 | n = 80, 200, 500 | `names_kind` |
| 1.0 | n = 320, 800 | `detects_only` |
| 0.5 | n = 200, 1,280 | `detects_only` |
| 0.25 | n = 800 | `detects_only` |
| 0.025–0.05 (band) | n = 320, 1,280 | `detects_only` |

At matched δ√n the δ = 2.0 design names the kind and the weaker one does not. On the 45°
rotation, `shape` reads 0.175 at δ = 1.0, n = 320 and 0.720 at δ = 0.5, n = 1,280. Below
δ = 2.0, the statistic that rejects is not a reliable name for the kind of difference at any
sample size read.

**Where a cohort sits.** The index has one row per design, from the anchor cell:

| δ | n | δ√n | held-out AUROC | CV rank median (q10–q90) | pooled-stage capture |
|---|---|---|---|---|---|
| 2.0 | 80 / 200 / 500 | 17.9 / 28.3 / 44.7 | 1.000 | 2 (2–2) | 0.934 / 0.973 / 0.989 |
| 1.0 | 320 / 800 | 17.9 / 28.3 | 1.000 | 2 (2–3) / 2 (2–2) | 0.971 / 0.987 |
| 0.5 | 200 / 1,280 | 7.1 / 17.9 | 1.000 | 3 (3–3) | 0.905 / 0.984 |
| 0.25 | 800 | 7.1 | 1.000 | 5 (4–6) | 0.934 |
| 0.05 | 320 | 0.89 | 0.664 | 10 (5–19) | 0.288 |
| 0.025 | 1,280 | 0.89 | 0.649 | 19 (19–19) | 0.376 |
| 0.05 | 1,280 | 1.79 | 0.883 | 19 (19–19) | 0.647 |

- **At the AUROC ceiling,** the AUROC cannot place a cohort. The CV rank indexes δ, and more
  samples do not lower it.
- **Below the ceiling,** the AUROC follows δ√n, while more samples push the rank to the cap of
  19.

ADNI's metabolomics export reads rank 8 at an AUROC of 0.600, and its design simulation rank 19
at 0.606. The band's target, 0.636, is the latent-space comparison's calibration to SEA-AD.

**What is detectable at the case studies' AUROC.** The band's stage effect δ_c = 0.05 gives a
held-out AUROC of 0.664 at n = 320:

- **At δ_c, n = 320,** only the largest stretch reaches 0.80 (e = 2: 0.835). Every rotation and
  bend up to e = 1 reads 0.060 or less for production and 0.125 or less for `fdr`.
- **At the matched δ_c / 2, n = 1,280,** the stretches gain (0.805 at e = 1), and rotations and
  bends stay at 0.080 or less.
- **At δ_c with four times the samples (AUROC 0.883),** a rotation at e = 1 reaches 0.920 and a
  bend 0.505. The rotation is read as `shape` in 0.535 of units.

**The map holds where the fit is weak.** Against the per-feature test (71 signal cells):

- production leads on stretches at every new design, on bends at five of the seven, and on two
  rotations (23 cells);
- the per-feature test leads on out-of-span rotations and on in-span rotations where the fit is
  weakest (11 cells);
- 37 are unresolved.

**Limits.** Every number holds at 658 simulated features with Gaussian noise, equal groups and
three stages, and no real-noise reading exists (roadmap open item 2). The pairing is exact only
in the generator's means. The pooled SD's between-stage share, the residual degrees of freedom
and the nonlinearity of rotations and bends all move it, and the run reads their sum. The band
matches an AUROC, not a cohort's cell table, covariates or rank. The verdict is by existence at
200 replicates per design, so an unresolved pair-cell is not an agreement. The decision was
written after a timing probe of null datasets that saw no rejection rate.

## Unequal group dispersion and unbalance

**What the null assumes.** RRPP permutes the reduced model's residuals over all samples, so each
draw hands both groups the pooled noise. The null therefore assumes that the two groups share one
noise dispersion. A group whose noise is wider has a longer estimated path, and its residuals mix
with the other group's in every draw. The
[group-dispersion report](reports/group-dispersion-2026-11-24.md) (2026-11-24) reads what that does
on null data. The groups share their trajectory and differ only in the spread of their noise and in
their size. s multiplies the second group's noise SD in every feature, block and stage (covariance
multipliers 1.56, 2.25 and 4 at s = 1.25, 1.5 and 2). The share is the first group's, so at 0.8 the
wider group is the smaller and at 0.2 the larger.

**Two runs, two verdicts.** The group-dispersion run's decision was fixed before any unit ran. Its
first family, unbalance at equal dispersion, failed on one reading: `delta` at n = 80 with share 0.8,
where the smaller group has 5 samples per stage, read 44 of 500 against a ceiling of 40. By its order
the verdict stopped at `unbalance_excess`, and its dispersion families waited on a diagnosis. The
[unbalance diagnosis](reports/unbalance-diagnosis-2026-11-25.md) (2026-11-25, roadmap item 27) read
that diagnosis and re-read the families by a rule fixed before it ran.

**At equal dispersion, small cells and not unbalance: `small_cells`.** 7,500 equal-dispersion null
units at δ = 2.0 cross the smaller group's cell size with balance. Rejections of 1,000 (`delta` /
`angle` / `shape`):

| design | larger / smaller per stage | rejections | family |
|---|---|---|---|
| n = 42, balanced | 7 / 7 | 54 / **76** / 47 | `balanced_small`: fails |
| n = 80, share 0.8 (fresh replicate) | 22 / 5 | 45 / 53 / 51 | `unbalanced_small`: holds |
| n = 200, share 0.925 | 62 / 5 | 44 / 46 / 51 | |
| n = 80, share 0.74 | 20 / 7 | 58 / 46 / *65* | |
| n = 200, share 0.895 | 60 / 7 | 48 / 47 / 51 | |
| n = 80, share 0.65 | 18 / 9 | 52 / 62 / 59 | `reference`: holds |
| n = 80, balanced (fresh) | 14 / 13 | 36 / 57 / 47 | |

Bold is above the family's ceiling (65); italic is above the bound only (64 or more).

- **Every design at n ≥ 80 held,** down to a smaller group of 5 per stage, balanced or not.
- **The one failure is `angle` at n = 42**, with 7 per stage in both groups: 0.076 against a ceiling
  of 0.065. At n = 42 both groups are small and so is the sample, and no design separates the two.
- **No balanced design below 7 per stage was read.** At 5 per stage (n = 30) the production
  cross-validation cannot run.
- **The committed `delta` reading did not recur.** The rerun reproduced its 44 of 500 exactly, and
  the same design on fresh datasets read 45 of 1,000 (pooled 89 of 1,500, 0.059).
- **The omnibus holds in every design** (33–53 of 1,000).
- **The recorded arms** (labels by family as in the report §6, recorded and not judged). The `df`
  and `leverage` corrections, the per-feature tests and the omnibus hold in every family; `df` reads
  `angle` at n = 42 at 62. The within-group draws and `span` exceed in `balanced_small` (70 and 68),
  and so does PCA at the production rank on `angle` (77), so the n = 42 excess is not production's
  alone and not the exchange of residuals between groups.

**The dispersion readings, re-read: `dispersion_excess`.** Under `small_cells` the rule sets aside the
five group-dispersion designs with a 5-per-stage group: n = 80 at shares 0.8 and 0.2, at equal
dispersion and at s = 1.5 and 2.

- **Unbalance at equal dispersion then holds:** 21 readings, one above the bound, none above the
  ceiling.
- **The balanced dispersion family fails as before:** 20 of 42 readings above the ceiling.
- **Scope.** Readings at 13 samples per stage or more in every cell: n = 200, 320 and 500 at every
  share read, and n = 80 with balanced groups.
- **When the rule was written.** Before the diagnosis ran and after the dispersion rates were known,
  so its outcome under this verdict was foreseeable.

Within that scope, size needs equal group dispersion even with equal groups. A rejection is evidence
of a difference in trajectory **or in dispersion**, for the statistics and scales below.

**What a difference in dispersion alone did.** For each statistic, the smallest scale whose reading
is above its family's ceiling (core n = 200 at s ≥ 1.25; the other columns at s ≥ 1.5). Rejections of
500 at s = 2 are in brackets. The n = 80 rows at shares 0.8 and 0.2 are set aside by the re-read.

| design | `delta` | `angle` | `shape` |
|---|---|---|---|
| balanced, δ = 2.0 (n = 80 / 200 / 500) | 1.5 / 1.25 / 1.5 (334 / 332 / 295) | none up to 2 (27 / 27 / 29) | none / 2, translation only / none (15 / 27; 62 / 28) |
| balanced, δ = 0.5, n = 200 | 1.5 (287) | 2 (46) | none (15) |
| balanced, band (δ = 0.05, n = 320) | 1.5 (498) | 1.5 (229) | 1.5 (120) |
| wider group the smaller (share 0.8), every column but n = 80 | 1.25 at n = 200, 1.5 elsewhere (315–498) | 1.5 (78–263) | 1.5, 2 in the band (55–125) |
| wider group the larger (share 0.2), δ = 2.0 (n = 200 / 500) | 1.5 / 2 (109 / 76) | none: conservative (2 / 3) | none: conservative (0 / 1) |
| wider group the larger, δ = 0.5 | 2 (105) | none: conservative (4) | none: conservative (1) |
| wider group the larger, band | 1.5 (350) | 1.5 (110) | 1.5 (92) |

- **`delta` reads a dispersion difference in every direction.** Balanced groups are not protected:
  at n = 200 and δ = 2.0, s = 1.25 already gives 86 of 500.
- **`angle` and `shape` read it where the wider group is the smaller, or where the stage fit is weak.**
  Where the wider group is the larger they turn conservative at δ ≥ 0.5.
- **The fit barely moves at δ = 2.0.** The rank stays at 2 and the AUROC at 1.000. At δ = 0.5 the rank
  rises with the scale (to 6), and in the band the AUROC falls from 0.664 to 0.550.

**Placing a cohort.** The scale acts on every feature, so in any linear score the second group's
within-cell deviations are s times the first group's. The ratio of the two groups' within-cell
variances in the production scores is therefore s² in every component. To place a cohort:

1. Fit production. In the scores, take each group's residuals from its own group × stage cell means
   and pool them over stages.
2. The square root of the larger group variance over the smaller is the cohort's counterpart of s.
   Note whether the wider group is the smaller one.
3. Read the cell table, the CV rank and the held-out AUROC beside it. These place the cohort in the
   table above: n = 80, 200 and 500 at the AUROC ceiling, δ = 0.5 (rank 3–6), or the band (AUROC
   0.55–0.66, rank 4–14).

A ratio that differs strongly between components is outside what was simulated. A difference in
correlation structure gives such a ratio (the change's design, D3). Neither case study's dispersion
has been read, and neither case study rejects, so no committed claim depends on this reading. A case
study that rejects reports this ratio, and which group is wider, beside the rejection.

**The per-feature tests** (recorded, not judged; labels by family as in the group-dispersion report
§7):

- **`fdr` and `total`** hold with balanced groups (14–36 of 500) and where the wider group is the
  larger, where they are conservative (`fdr` 0 of 500 at share 0.2, s ≥ 1.5).
- **They fail where the wider group is the smaller.** `fdr` reads 134 of 500 at n = 200, share 0.8,
  s = 1.25, and 496–498 at s = 2 in every column.
- **The split test's parts** split the same way. `span` follows production and exceeds with balanced
  groups. `complement` follows the per-feature tests and exceeds only where the wider group is the
  smaller.

So a per-feature rejection is not protected from unequal dispersion either, but in a different
direction from production's.

**What would repair it** (recorded, not an option). Draws that permute the residuals within each
group (`RRPP(..., strata=<group>)`, which neither the harness nor `motco analyze` exposes) keep each
group's own dispersion:

| design (s = 2) | `delta` | `angle` | `shape` |
|---|---|---|---|
| n = 200, balanced | 332 → 319 | 27 → 29 | 27 → 28 |
| n = 200, wider group the smaller (share 0.8) | 412 → 288 | 94 → 22 | 118 → 10 |
| n = 200, wider group the larger (share 0.2) | 109 → 223 | 2 → 21 | 0 → 30 |

Rejections of 500 on the anchor, unrestricted → within group, on one fit, statistic and seed.

- **Where the wider group is the smaller**, the draws bring `angle` and `shape` back within their
  ceiling at every column.
- **They leave `delta` above it in every dispersion family.** That part of the excess is not the exchange of
  residuals between groups. The design's guess is the in-sample stage fit, which follows the wider
  group's noise more. Its diagnosis (below) did not read the source.
- **Where the wider group is the larger**, they raise `delta`.

**Where the `delta` excess comes from: unread (`reference_failed`).** The
[dispersion diagnosis](reports/dispersion-diagnosis-2026-11-30.md) (2026-11-30, roadmap item 29)
reran sixteen of these null designs at their seeds, every one reproducing its committed counts. On
the same samples, draws and rank, it measured each unit on a stage basis fitted to a second sample of
the same population (production at the unit's CV rank), under within-group draws. Its rule, fixed
before any unit ran, judged that basis in three families and stopped at the first that failed:
`control` (equal dispersion; is the basis a valid reference?), then `balanced`, then `unbalanced`.
Rejections of 500, `delta` / `angle` / `shape` under within-group draws:

| family | own fitted basis (recorded) | independent basis (judged) |
|---|---|---|
| `control`: five designs at equal dispersion | holds: 17–36 | **fails**: `angle` in the band 42 (ceiling 39); the rest 13–29 |
| `balanced`: seven designs, s = 1.25–2 | exceeds: `delta` 80–497; `angle` 43 at δ = 0.5, 233 in the band | **fails**: `angle` in the band 49 (ceiling 40); `delta` 14–34 |
| `unbalanced`: shares 0.8 and 0.2, s = 1.5 and 2 | exceeds: `delta` 137–288 | holds: 13–34 |

- **The verdict is `reference_failed`.** In the weak-stage band (δ = 0.05, held-out AUROC
  0.58–0.66) a basis the measured samples did not fit loses size on `angle` at equal dispersion,
  so it is no reference there, and nothing is read about the source of the excess. The guess is
  neither confirmed nor refuted.
- **Beside the verdict, deciding nothing.** On the independent basis `delta` reads 13–34 of 500 in
  every design. On the own basis the wider group's path is the longer one in 86–99 % of units, by
  1.3–16.8 % in the mean outside the band. On the independent basis it is the longer one in 44–56 %,
  within ±0.4 % at δ = 2.0. In the band the independent basis keeps 0.31–0.41 of the own-score path,
  and the second group's path is longer on it even at equal dispersion (+61 %).
- **What it means for a permutation null in a fixed fitted basis.** Nothing new is established: no
  null that keeps production's fitted basis fixed is known to hold size under unequal dispersion, and
  the within-group draws do not.
- **A null that refits the stage space in every draw** (Freedman–Lane on the features, production
  refitted at the unit's rank in every within-group draw) was recorded and not judged. It holds in
  `unbalanced` (at most 21 of 500) and reads 0–22 at δ = 2.0. It exceeds in `control` and
  `balanced` at δ = 0.5 and in the band (51 of 500 at equal dispersion, 198 at s = 2). Its power was
  not read, and it is not a package option of the harness or of `motco analyze`.
- **No cohort can run the judged arm.** It needs a second sample of the same population. It was read
  to locate the excess, not as a remedy, and a split-sample version was not read.
- **How far it carries.** In simulation, on null data with Gaussian noise, one scale applied to every
  feature of one group, three stages and no covariates. No real cohort's dispersion was read. Whether
  a basis fitted elsewhere holds size at a weak stage effect is roadmap open item 18. Open item 17
  waits on it.

**Limits.**

- **What was simulated.** Every reading is on simulated Gaussian noise at 658 features, with one scale
  applied to every feature of one group, three stages and no covariates. A dispersion that varies by
  feature or stage, or a difference in correlation structure, was not simulated. No real cohort's
  dispersion was read.
- **How far the diagnosis carries.** It was read in simulation at δ = 2.0 with three stages and no
  covariates. A cohort's own table is read at its own design: SEA-AD's held size there under the `df`
  correction (roadmap items 7 (c) and 8). What carries over is only the cell size at which a simulated
  design at δ = 2.0 loses size.
- **The probes.** The scales and columns were chosen after exploratory probes that saw rejection
  rates. At δ = 2.0 the run reads well above them, at rank 2 where the probes were at rank 3, and the
  run does not say why.
- **The verdicts.** `small_cells` rests on one reading, `angle` at n = 42, as `unbalance_excess` did
  on `delta` at n = 80. The re-read rule was written after the dispersion rates were known.
- **Size only.** Power under unequal dispersion is not read.

## Many null features

The data MOTCO is meant for holds far more features than the generator's 658, most of them
with no stage or group signal. The [feature-count report](reports/feature-count-2026-12-01.md)
(2026-12-01) appends null copies of the reference to committed designs
(`null_feature_copies`), at 4 and 16 times the reference features (2,632 and 10,528), and
reads every unit against its own dataset at 658 features: the reference features and the
permutations are the same, and only the null features differ. A copy is the generator's own
draw with no differential feature, matched to InterSIM at `p.DMP` = 0
(`simulations/FIDELITY.md`).

**The verdict is `baseline_leads`.** At width 16 the per-feature test leads in 18 of 33 signal
cells and production in none. At width 4 the map is still complementary (production 5,
per-feature 17), and at width 1 it is the committed one (production 12, per-feature 8).

**Size holds** for `delta`, `angle` and `shape` at every width (36 readings per width family,
the stage-span paper grade's rule; rejections of 500 on the anchor):

| design | features per sample (widths 1 / 4 / 16) | `delta` | `angle` | `shape` |
|---|---|---|---|---|
| `n80` (δ = 2.0) | 8.2 / 32.9 / 131.6 | 30 / 4 / 0 | 27 / 39 / 31 | 23 / 0 / 0 |
| `n200` (δ = 2.0) | 3.3 / 13.2 / 52.6 | 34 / 17 / 2 | 22 / 29 / 28 | 23 / 8 / 0 |
| `n500` (δ = 2.0) | 1.3 / 5.3 / 21.1 | 22 / 25 / 7 | 21 / 25 / 31 | 20 / 20 / 12 |
| `n200_delta0.5` | 3.3 / 13.2 / 52.6 | 27 / 8 / 2 | 25 / 24 / 29 | 17 / 19 / 1 |
| `band_n320` (δ = 0.05) | 2.1 / 8.2 / 32.9 | 21 / 16 / 27 | 25 / 28 / 25 | 20 / 16 / 29 |
| `band_n80` (δ = 0.05) | 8.2 / 32.9 / 131.6 | 14 / 19 / 22 | 17 / 26 / 26 | 19 / 21 / 24 |

- `delta` and `shape` turn conservative as null features are added at δ = 0.5 and 2.0.
- `angle` does not. At n = 80 its translation control reads 41 of 500 at widths 4 and 16, the
  family's ceiling: at 33 to 132 features per sample and n = 80, an `angle` rejection carries a
  size near 0.08.
- The per-feature `fdr` arm holds at every width. The pooled `total` fails at width 4 (n = 80
  and δ = 0.5), so the width-4 map is read against `fdr` alone.

**What null features cost.** Against its own units at 658 features, the production omnibus
loses power in 26 of 53 signal cells at width 4 and 25 of 33 at width 16; `fdr` in 11 and 10
(exact paired test, 0.025 / 86, margin 0.10). At width 16 production loses 7 of 9 stretches,
7 of 9 in-span rotations, 7 of 9 bends and 4 of 6 out-of-span rotations. The only gains are on
`angle`: the 20-feature out-of-span rotation at width 16 (0.060 → 0.255 at n = 80, 0.030 →
0.395 at n = 200), which a higher selected rank brings partly into the span.

**The labels, every signal cell** (production leads P, per-feature test leads B, unresolved ·;
widths 1 / 4 / 16; `n500` was read on its controls only at width 16):

| cell | `n80` | `n200` | `n500` | `n200_delta0.5` |
|---|---|---|---|---|
| stretch e = 0.05 | P / · / · | P / P / · | P / P / — | · / · / · |
| stretch e = 0.1 | P / · / · | · / · / B | · / · / — | P / · / · |
| stretch e = 0.25 | · / B / B | · / · / · | · / · / — | P / P / · |
| rotation e = 0.1 | B / B / B | · / B / B | · / B / — | · / · / · |
| rotation e = 0.25 | B / B / B | · / B / B | · / · / — | B / B / B |
| rotation e = 0.5 | · / B / B | · / · / · | · / · / — | · / B / B |
| bend e = 0.1 | P / · / · | P / · / · | · / · / — | · / · / · |
| bend e = 0.25 | · / B / B | · / · / B | · / · / — | P / · / · |
| bend e = 0.5 | · / B / B | · / · / · | · / · / — | P / P / · |
| out-of-span rotation | B / B / B | B / B / B | · / B / — | B / B / B |
| out-of-span rotation, 20 features | B / B / B | · / · / B | · / · / — | B / B / B |

`band_n320` (widths 1 / 4; controls only at width 16): production leads on the stretches at
e = 1 (P / ·) and e = 2 (P / P); its seven other cells are unresolved at both widths.

**The fit.** Production keeps separating the stages, along directions that carry noise:

| design | features per sample | held-out AUROC | rank median | pooled-stage capture |
|---|---|---|---|---|
| `n80` | 8.2 / 32.9 / 131.6 | 1.000 / 1.000 / 0.988 | 2 / 3 / 6 | 0.934 / 0.767 / 0.433 |
| `n200` | 3.3 / 13.2 / 52.6 | 1.000 / 1.000 / 1.000 | 2 / 3 / 5 | 0.973 / 0.889 / 0.675 |
| `n500` | 1.3 / 5.3 / 21.1 | 1.000 / 1.000 / 1.000 | 2 / 2 / 4 | 0.989 / 0.945 / 0.839 |
| `n200_delta0.5` | 3.3 / 13.2 / 52.6 | 1.000 / 1.000 / 0.934 | 3 / 7 / 8 | 0.905 / 0.712 / 0.352 |
| `band_n320` | 2.1 / 8.2 / 32.9 | 0.664 / 0.536 / 0.506 | 10 / 3 / 2 | 0.288 / 0.038 / 0.009 |
| `band_n80` | 8.2 / 32.9 / 131.6 | 0.541 / 0.513 / 0.503 | 2 / 2 / 2 | 0.034 / 0.009 / 0.003 |

- **At δ = 2.0 the capture follows the features per sample** across sample sizes: 0.989 at
  1.3, 0.889 at 13, 0.839 at 21, 0.767 at 33, 0.675 at 53 and 0.433 at 132. A weaker stage
  effect loses it faster (0.352 at 53 for δ = 0.5).
- **The held-out AUROC does not show the loss** at δ = 0.5 and 2.0; at the case studies' stage
  signal it falls to chance by width 4.
- **In-span rotations follow the selected rank.** A rotation at e = 0.1, n = 80 is read by
  `angle` in 178 of 187 units at rank 2 and 0 of 13 at rank 3 at 658 features. Null features
  move the rank to 3 at width 4, where the rotation collapses (13 of 142), and to 5–8 at width 16,
  where it partly recovers. Production's rotation reading is therefore not monotone in the
  number of features; it follows the rank the fit selects.

**Placing a cohort.** Two numbers place a cohort: its features per sample after any
filtering, and its held-out stage AUROC (`motco analyze` records it).

- **AUROC near 1 and up to about 13 features per sample** (n = 200 at width 4, or n = 500 at
  width 4): the map is the complementary one. Production leads on small stretches and bends, the
  per-feature test on rotations.
- **AUROC near 1 and 33 or more features per sample** (n = 80 at width 4, or n = 200 at width 16):
  production led on no signal cell read there. Read the per-feature test first, or filter
  label-blind upstream to fewer features per sample. In simulation the opt-in sparse arm
  leads there on small stretches and bends ([below](#the-candidates-at-many-null-features)).
- **AUROC near the case studies' 0.60–0.66:** at 2 features per sample production leads only on
  the largest stretches (the band at width 1); by 8 features per sample the stage signal is
  gone from the fit (AUROC 0.536, capture 0.038), and every plant but the largest stretch reads
  0.10 or less for both analyses (the largest: production 0.360, `fdr` 0.190).
- SEA-AD's 125 features per donor at n = 80 sits at the `n80` / `band_n80` width-16 designs; its
  held-out AUROC of 0.636 places it near the `band_n80` row, where every arm holds size and the
  span keeps 0.003 of the stage program.

**Limits.** The added features are independent null copies of the reference, with its
covariance and no signal. Noise shared between copies, a weak stage signal spread over many
features, blocks widened unequally, unbalanced groups and four stages were not read at width.
No real cohort was read (roadmap open item 2). The map is an existence reading at 200
replicates per cell. The measurement candidates were read at width afterwards (below).

### The candidates at many null features

The [candidate feature-count report](reports/candidate-feature-count-2026-12-02.md)
(2026-12-02) reads the three measurement candidates on the feature-count validation's units:
the same datasets, null features and permutations, so each candidate, production and the
per-feature test are compared within unit. `predictive_orthonormal` measures production's own
fit on its K − 1 stage-predictive directions; `weighted` (`equal_variance` block weighting)
and `sparse_block` (block-scope sparse stage-PLS over the keep fractions 1.0 / 0.5 / 0.2 /
0.1 / 0.05) are their own cross-validated fits. Every arm reproduced its committed counts at
658 features (the baseline item 30's tables, each candidate item 28's).

**The verdict is `candidate_restores`.** At 10,528 features `sparse_block` leads the
per-feature test on 11 of 33 signal cells and `predictive_orthonormal` on 7 (both
`restores_leads`); `weighted` leads on none (`baseline_leads`), as production. A candidate's
lead is judged at 0.025 / 99, three times as strict as production's 0.025 / 33, since three
candidates are read on the same cells.

**Size holds for every candidate at every width.** Rejections of 500 on the anchor, widths
1 / 4 / 16 (the same rule and families as production's above):

| design | features per sample | arm | `delta` | `angle` | `shape` |
|---|---|---|---|---|---|
| `n80` (δ = 2.0) | 8.2 / 32.9 / 131.6 | `predictive_orthonormal` | 31 / 26 / 32 | 27 / 28 / 34 | 25 / 30 / 37 |
| | | `weighted` | 31 / 24 / 1 | 26 / 27 / 37 | 28 / 34 / 0 |
| | | `sparse_block` | 32 / 27 / 31 | 25 / 29 / 28 | 24 / 30 / 26 |
| `n200` (δ = 2.0) | 3.3 / 13.2 / 52.6 | `predictive_orthonormal` | 34 / 30 / 25 | 22 / 20 / 28 | 23 / 21 / 23 |
| | | `weighted` | 35 / 22 / 12 | 23 / 31 / 24 | 25 / 31 / 8 |
| | | `sparse_block` | 35 / 29 / 24 | 23 / 25 / 19 | 24 / 28 / 31 |
| `n500` (δ = 2.0) | 1.3 / 5.3 / 21.1 | `predictive_orthonormal` | 22 / 28 / 21 | 21 / 23 / 25 | 21 / 24 / 25 |
| | | `weighted` | 26 / 24 / 17 | 23 / 24 / 27 | 22 / 26 / 22 |
| | | `sparse_block` | 22 / 26 / 26 | 21 / 22 / 25 | 20 / 22 / 27 |
| `n200_delta0.5` | 3.3 / 13.2 / 52.6 | `predictive_orthonormal` | 26 / 33 / 20 | 19 / 24 / 29 | 31 / 21 / 22 |
| | | `weighted` | 20 / 12 / 1 | 23 / 28 / 26 | 17 / 8 / 0 |
| | | `sparse_block` | 27 / 26 / 18 | 26 / 19 / 22 | 19 / 22 / 16 |
| `band_n320` (δ = 0.05) | 2.1 / 8.2 / 32.9 | `predictive_orthonormal` | 22 / 18 / 24 | 28 / 22 / 24 | 32 / 20 / 26 |
| | | `weighted` | 19 / 22 / 26 | 26 / 18 / 23 | 23 / 22 / 31 |
| | | `sparse_block` | 18 / 17 / 28 | 24 / 17 / 23 | 21 / 19 / 23 |
| `band_n80` (δ = 0.05) | 8.2 / 32.9 / 131.6 | `predictive_orthonormal` | 12 / 15 / 29 | 18 / 28 / 24 | 16 / 27 / 28 |
| | | `weighted` | 16 / 22 / 28 | 21 / 27 / 34 | 20 / 21 / 22 |
| | | `sparse_block` | 22 / 21 / 26 | 18 / 27 / 35 | 21 / 17 / 22 |

- **Readings above the bound** (34 of 500; each family of 36 allows 3 and none above 41):
  `predictive_orthonormal` 2 at width 16 (`n80`: anchor `shape` 37, translation `delta` 38);
  `weighted` 2 at width 1 (`n200`'s `delta`, 35 and 37) and 2 at width 16 (`n80`'s `angle`,
  37 and 38); `sparse_block` 1 at each width (`n200`'s anchor `delta` 35, `n500`'s translation
  `angle` 36, `band_n80`'s anchor `angle` 35).
- **The sparse arm's and the predictive arm's statistics stay near nominal at width**, where
  production's and `weighted`'s `delta` and `shape` turn conservative (0 to 2 of 500 at `n80`
  and δ = 0.5 at width 16). The predictive arm at `n80` and width 16 uses two of its three
  allowed exceedances.

**The map, every arm** (candidate leads / per-feature test leads / unresolved; production's
row is the feature-count validation's):

| arm | width 1 (53 cells) | width 4 (53) | width 16 (33) | width 16 by family: stretch / in-span rotation / bend / out-of-span rotation |
|---|---|---|---|---|
| production | 12 / 8 / 33 | 5 / 17 / 31 | 0 / 18 / 15 | 0/2/7 · 0/7/2 · 0/3/6 · 0/6/0 |
| `predictive_orthonormal` | 17 / 5 / 31 | 16 / 6 / 31 | 7 / 9 / 17 | 3/1/5 · 1/2/6 · 3/1/5 · 0/5/1 |
| `weighted` | 13 / 4 / 36 | 9 / 9 / 35 | 0 / 17 / 16 | 0/1/8 · 0/7/2 · 0/3/6 · 0/6/0 |
| `sparse_block` | 13 / 6 / 34 | 15 / 7 / 31 | 11 / 6 / 16 | 6/0/3 · 0/2/7 · 5/0/4 · 0/4/2 |

- **`sparse_block` at width 16 leads where production led at 658 features.** On the three
  designs read at width 16 it leads on all nine of production's width-1 cells (`n80`'s
  stretches at e = 0.05 and 0.1 and bend at 0.1; `n200`'s stretch at 0.05 and bend at 0.1;
  `n200_delta0.5`'s stretches at 0.1 and 0.25 and bends at 0.25 and 0.5) and on two more
  (`n80`'s bend at 0.25, `n200`'s stretch at 0.1). A stretch at e = 0.1, n = 80 reads 0.590
  against production's 0.040 and `fdr`'s 0.095.
- **`predictive_orthonormal`** leads at width 16 on `n200`'s stretches at 0.05 and 0.1 and bend
  at 0.1, and on `n200_delta0.5`'s stretch at 0.25, bends at 0.25 and 0.5 and in-span rotation
  at 0.1 (0.180 against production's 0.060 and `fdr`'s 0.035). It leads on no `n80` cell.
- **The per-feature test keeps the rotations.** No candidate leads on an out-of-span rotation
  at any width. The sparse arm detects the `n80` out-of-span rotation more often as the width
  grows (0.310 → 0.760), but through `shape` (0.805) and `delta` (0.345), not `angle` (0.150).

**Power against production on the same units** (exact paired test on discordant pairs,
0.025 / 258, margin 0.10; the omnibus, gains / losses / unresolved):

| arm | width 4 (53 cells) | width 16 (33) | against its own units at 658 features, width 4 / width 16 (costs / gains / unresolved) |
|---|---|---|---|
| `predictive_orthonormal` | 28 / 0 / 25 | 20 / 0 / 13 | 16 / 0 / 37 · 22 / 0 / 11 |
| `weighted` | 22 / 0 / 31 | 6 / 0 / 27 | 19 / 1 / 33 · 25 / 0 / 8 |
| `sparse_block` | 30 / 0 / 23 | 23 / 0 / 10 | 5 / 3 / 45 · 8 / 2 / 23 |

No candidate loses the omnibus to production. Production's own width cost is 26 of 53 and 25
of 33 (0.025 / 86). The predictive arm inherits most of it (it measures production's fit);
the sparse arm loses the omnibus on 8 cells at width 16, 6 of them at δ = 0.5.

**The fit.** Rank median and pooled-stage capture at widths 1 / 4 / 16 (the predictive arm's
are production's), and the sparse fit's modal keep fraction and share of units at the
ladder's floor (0.05) over all cells of the design:

| design | production rank; capture | `weighted` | `sparse_block` | sparse keep fraction | at the floor |
|---|---|---|---|---|---|
| `n80` | 2 / 3 / 6; 0.934 / 0.767 / 0.433 | 2 / 2 / 4; 0.940 / 0.752 / 0.440 | 2 / 2 / 2; 0.934 / 0.886 / 0.844 | 1.0 / 0.5 / 0.2 | 0.008 / 0.019 / 0.181 |
| `n200` | 2 / 3 / 5; 0.973 / 0.889 / 0.675 | 2 / 2 / 3; 0.976 / 0.883 / 0.668 | 2 / 2 / 2; 0.973 / 0.951 / 0.938 | 1.0 / 0.5 / 0.2 | 0.011 / 0.013 / 0.037 |
| `n500` | 2 / 2 / 4; 0.989 / 0.945 / 0.839 | 2 / 2 / 2; 0.990 / 0.950 / 0.820 | 2 / 2 / 2; 0.989 / 0.946 / 0.928 | 1.0 / 1.0 / 0.2 | 0.023 / 0.008 / 0.019 |
| `n200_delta0.5` | 3 / 7 / 8; 0.905 / 0.712 / 0.352 | 3 / 5 / 6; 0.910 / 0.719 / 0.365 | 3 / 2 / 3; 0.902 / 0.874 / 0.836 | 1.0 / 0.2 / 0.05 | 0.011 / 0.102 / 0.928 |
| `band_n320` | 10 / 3 / 2; 0.288 / 0.038 / 0.009 | 10 / 3 / 2; 0.302 / 0.045 / 0.013 | 9 / 2 / 2; 0.272 / 0.036 / 0.008 | 1.0 / 1.0 / 0.05 | 0.017 / 0.301 / 0.345 |
| `band_n80` | 2 / 2 / 2; 0.034 / 0.009 / 0.003 | 2 / 2 / 2; 0.040 / 0.013 / 0.003 | 2 / 2 / 2; 0.030 / 0.008 / 0.002 | 1.0 / 1.0 / 1.0 | 0.137 / 0.190 / 0.355 |

- **The sparse fit keeps the stage program** at the floor rank: 0.84–0.94 at width 16 against
  production's 0.35–0.84. It keeps the full budget at 658 features in most units, so there it
  reads like production.
- **`weighted` keeps production's capture at a lower rank**, which does not keep its map.
- **At δ = 0.5 the ladder's floor binds** at width 16 (93 % of units), which is where the sparse
  arm's width cost lies.
- **At the case studies' stage signal no fit recovers the stage program** once null features
  are added: AUROC 0.503–0.542 and capture below 0.05 for every arm at widths 4 and 16.

**Placing a cohort, by candidate.**

- **AUROC near 1, up to about 8 features per sample:** every candidate leads on at least as
  many cells as production (13 to 17 at 658 features, against 12), and the sparse fit is
  mostly the dense one.
- **AUROC near 1, 33 to 132 features per sample:** `sparse_block` leads on small stretches and
  bends (4 cells at n = 80 and 132 per sample, 3 at n = 200 and 53, 4 at δ = 0.5 and 53), and
  `predictive_orthonormal` on 7 cells at 53 per sample and none at 132. The per-feature test
  still leads on rotations, so a case study that declares the sparse arm reads the per-feature
  test beside it under a multiplicity policy fixed in advance. `weighted` reads as production.
- **AUROC near the case studies' 0.60–0.66:** no candidate changes the reading. SEA-AD's 125
  features per donor at n = 80 sits near `band_n80` at width 16, where every candidate holds
  size (at most 35 of 500) and keeps at most 0.003 of the stage program.

**How far it carries.** The added features are independent null copies of the reference with
no signal, the case a sparse fit is built for; no real cohort was read. Every candidate stays
opt-in with its recorded limits:

- `sparse_block`: `size_excess` on the SEA-AD plasmode anchor's `delta` (0.11 against the
  ceiling 0.10, where production also read 0.11; item 17), and off-target `shape` at a weak
  stage effect (the band's doubled stretch, 0.050 → 0.135; item 28). Its selection is made in
  sample and no permutation draw refits it. It reads an out-of-span rotation as a change of
  shape (above).
- `predictive_orthonormal`: specificity failures at the unbalanced design and at ADNI's design,
  size failure under stage-unequal noise (item 28), and `size_excess` on the SEA-AD plasmode
  (item 18).
- `weighted`: size failures at a weak stage effect and under stage-unequal noise (item 28).

A rule that would recommend the sparse arm from a cohort's features per sample, with
real-noise size at that design as its condition, is roadmap open item 20.
