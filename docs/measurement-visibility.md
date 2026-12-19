# What the stage-supervised measurement can see

MOTCO's production measurement fits one PLS-DA to the **stage** label on both groups
pooled, chooses its rank by double cross-validation (floor 2), and measures `delta`,
`angle` and `shape` on the group × stage means of the latent scores. This page states
which group differences that measurement can see, why a relocation of the stage program
onto other features can vanish from it, and what a non-rejection therefore means. Each
claim links to the study that measured it.

**The latent space defines the question.** A space fitted to the stages with both groups
pooled asks: *does each group traverse the shared stage program the same way?* Its
blindness to other differences is the scope of that question, not a defect of the
tests. A different question needs a different space.

## At a glance

- **The measurement sees a group difference only through its component inside the fitted
  stage span.** A difference whose direction is orthogonal to that span is invisible, however
  large ([the span principle](#the-span-principle)).
- **Given a visible difference, the tests are sensitive.** A 45° feature reweighting and a half-step
  single-stage shift inside the span are rejected in 0.96–1.00 of replicates at five designs
  ([paper grade](#sensitivity-given-visibility-at-paper-grade)).
- **A non-rejection means no detectable difference inside the span**, and nothing wider
  ([what a non-rejection means](#what-a-non-rejection-means)).
- **Two further tests cover what the span cannot see**: the
  [split interaction test](#testing-outside-the-span-the-split-interaction-test) for differences
  spread outside it, and the
  [per-feature interaction scan](#testing-feature-by-feature-the-interaction-scan) for
  differences on few features.
- **A difference outside the span can be measured in the full feature space, without an interval
  claim.** The bias-corrected estimates read a feature reweighting onto stage-constant features as well as one within the stage program;
  their `angle` interval misses too often at some designs
  ([measuring in the full feature space](#measuring-in-the-full-feature-space)).
- **Against the per-feature test the trajectory test is complementary at 658 features**, and
  loses its leads as null features are added
  ([baseline](#against-the-default-analysis-the-univariate-baseline),
  [many null features](#many-null-features)).
- **Its reading depends on the design.** A weak stage effect, unequal group dispersion, very
  small cells and many features per sample each change what a rejection or a non-rejection
  means ([operating limits](#operating-limits)).
- **No alternative has replaced it.** Every candidate measured against production stays
  opt-in ([alternatives](#alternatives-measured-against-production)).

Every number on this page is a simulation or plasmode reading from the linked report, which
holds the run's design, its decision rule and its full tables. The numbered items cited here
are the roadmap's ([history](history.md#done)), and the terms and verdict labels are defined in the [glossary](glossary.md).

## What the measurement sees

### The span principle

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

#### Why an equal-length relocation cancels: the rhombus

Take two stages. Group A's step is `a` and group B's step is `b`, of equal length
`‖a‖ = ‖b‖` but along different features: B's stage program has been moved onto other
features, which is what the `orientation` surgery does when it relocates stage-changing
CpGs. The pooled step is `(a + b)/2`, the group difference is `b − a`, and

```text
(a + b) · (b − a) = ‖b‖² − ‖a‖² = 0.
```

These are the two diagonals of a rhombus, which are perpendicular. A basis built from the
pooled step contains `a + b` and is orthogonal to `b − a`: in it, both groups' steps
project onto the same vector, so the latent `angle` is 0 and the relocation has cancelled.

**Three or more stages need a stronger condition.** With steps `a_s` and `b_s`, the
difference at one stage must be orthogonal to the pooled step of *every* stage:

```text
(a_t + b_t) · (b_s − a_s) = (b_t · b_s − a_t · a_s) + (a_t · b_s − b_t · a_s) = 0  for all s, t.
```

The cancellation is exact when B's steps keep the lengths and mutual angles of A's (the
first bracket is 0) and are orthogonal to every one of A's steps (the second is 0): B's
program has moved onto features A's program does not use, which is what a relocation
does. A reweighting **within** A's own features does not satisfy it and is partly or wholly
visible. The stage-span feature reweighting, made in the plane of A's own configuration, is the
wholly visible case: it keeps 0.85–0.97 of its energy in the span (see the [pilot table](#capture-shares-measured-by-the-stage-span-pilot)). The latent-space comparison's alignment axis (`span_alignment`) moves one feature reweighting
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

### Which differences are visible

A difference is visible when it lies inside the span, which means it re-weights the
stage program both groups share:

- **Scaling the program** (`magnitude`): B's stage steps are a multiple of A's, so the
  difference is parallel to the pooled steps and lies in the span. This is why
  `delta` is the well-powered component in every operating study.
- **Reweighting the program's features, or shifting one stage, inside its own span**: the stage-span
  construction ([below](#measuring-visibility-span-capture-and-the-stage-span-construction)) makes exactly these edits, and the measurement recovers them in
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
  [visibility profiles](#visibility-profiles-across-alignment)).

The three measured cases are all orthogonal directions. The relocation of
stage-changing sites (the `orientation` and `shape` surgeries) points B's steps away
from A's, and the rhombus places the difference outside the pooled span. A sparse plant
on a few random features (the plasmode) points in an effectively random direction.

### The incidental routes, and their mixed signature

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

Through these routes a feature relocation registers as a **mix** of `delta`, `angle` and `shape`,
not as `angle` alone. In the design-guidance pilot, the orientation surgery at e = 1.0
moved `delta` (0.12–0.92) and `shape` (0.19–1.00) as well as `angle`
([design-guidance pilot](reports/design-guidance-pilot-2026-10-28.md), §3.2).

### Score coordinates: the span is seen through a shear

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
  space can move the other statistics in score coordinates. A single-stage shift that keeps B's path
  length exactly can still lengthen or shorten it once the span is sheared, and so leak
  into `delta`.
- **The residual is measured.** The [paper-grade leak decomposition](reports/stage-span-paper-grade-2026-11-04.md#6-the-leak-decomposition)
  measured the single-stage shift at e = 0.5 under the planted scale, where B's population path length
  equals A's exactly. The table gives the median B − A path-length difference as a share
  of A's path, on the same population rows and through the same fitted basis.

| column | planted-scale coordinates | orthonormal span | PLS scores |
|---|---|---|---|
| n = 200, two blocks | −0.00 % | +0.05 % | +0.03 % |
| n = 80, two blocks | −0.00 % | +0.11 % | −0.02 % |
| SEA-AD table, two blocks | −0.00 % | −0.01 % | **−0.48 %** |
| n = 200, three blocks | −0.00 % | +0.06 % | +0.10 % |
| n = 200, four stages | −0.00 % | +0.06 % | **−0.59 %** |

  The residual is largest on the unequal SEA-AD table and at four stages. The feature reweighting
  shows it more strongly: the 45°
  stage-span feature reweighting on the SEA-AD table reads −3.35 % in scores against +0.66 % in the
  orthonormal span. At paper grade these residuals did not produce a `delta` leak (the
  single-stage shift's `delta` reads 0.016–0.036), but they are the one remaining route that the
  construction cannot remove.

### Measuring visibility: span capture and the stage-span construction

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
  difference inside the span of B's own stage configuration: a stage-effect scaling, a feature reweighting in
  the configuration's own plane, a single-stage shift at fixed size and direction, or a constant offset along
  the progression. It is circular by design, because it plants where the measurement
  looks. It answers how sensitive the test is to a difference it can see, not how
  visible the surgeries are. See [Simulations](api/simulations.md#stage-span-construction).

### What a non-rejection means

A non-rejection of `angle` or `shape` means **no detectable difference inside the
stage-supervised span**. It answers the space's question (whether the groups traverse
the shared stage program the same way) and nothing wider. It does not mean the groups
follow the same direction, or have the same shape, in feature space. A relocation of the stage program onto other features,
or a sparse difference on features outside the program, can be large and leave every
statistic at its null. The span-capture shares below are the evidence for each
simulator construction. Report the selected rank beside any `angle` reading, as the
[real-data analysis](api/analysis.md#what-is-measured-and-recorded) record does. The
[split interaction test](#testing-outside-the-span-the-split-interaction-test) asks the
wider question directly.

### Capture shares measured by the stage-span pilot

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
- **Given a visible difference, the tests are sensitive.** The 45° feature reweighting within the stage program
  and half-step single-stage shift are rejected in 0.95–1.00 of replicates at n = 80 and above. The
  surgeries reach 0.06–0.40 at the same effects.
- **Through the fitted basis the stage-span feature reweighting reads close to its intended
  value**: 45° reads 43.7–45.3°. The surgery's full relocation reads 4.4–4.8° at the
  balanced columns, against a population 90°.
- **The only partial exception is the kite route.** On the unequal SEA-AD table the
  full relocation keeps 21.5 % and reaches `angle` power 0.67, registering as a mix
  (`delta` 0.31, `shape` 0.52).

The retrofit check found that an edit made in a replicate's own fitted basis and pulled
back to the features has cosine 0.965–0.984 with the population stage-span plant. A
basis-defined plant and the population-defined one nearly coincide.

### Visibility profiles across alignment

The 2026-11-04 latent-space comparison ([report](reports/latent-space-comparison-2026-11-04.md),
100 replicates × 199 permutations per cell) measured five spaces on identical data. It
moved a 45° stage-span feature reweighting from inside the stage span (φ = 0) to orthogonal to it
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
  nor within-stage residual components recover a reweighting onto stage-constant features; only `concat`
  does.
- **Size holds in every space but one.** The anchor and translation controls read at most
  0.08 (bound 0.0936) in every space except `concat`. Its `angle` is liberal at the
  SEA-AD-like stage signal (0.21 and 0.22).
- **Extra directions cost in-span power.** `pls_residual_pca` shares `pls_cv`'s
  coordinates and adds two near-empty ones. Magnitude `delta` falls from 0.74 to 0.37
  (n = 200) and from 0.23 to 0.07 (SEA-AD table), and a 22.5° reweighting within the stage program's
  `angle` from 0.84 to 0.41. `concat` and `pca_fixed` lose as much. `pca_matched` at rank
  2 misses the stage program altogether: its leading axes keep 0.53–0.54 of the pooled
  stage means, against `pls_cv`'s 0.93–0.97.
- **Support at a fixed norm.** A 20-feature out-of-span direction keeps 0.108 (n = 200)
  and 0.116 (SEA-AD table) of its energy in the `pls_cv` span, against 0.008 and 0.026
  dense: differences +0.102 and +0.091, SE 0.002 and 0.003. Its `angle` power is the
  same: −0.02 against SEs of 0.036 and 0.042. So blindness is a matter of direction for
  detection, while capture depends somewhat on the support. Through `concat` the sparse
  feature reweighting reads 32–34° against an intended 45°, which shows the sample scaler shrinking
  the 20 planted features.
- **At SEA-AD's stage signal the span is mostly noise.** At δ = 0.11 the fitted stage-PLS
  span keeps 0.10 of the population stage program (rank 3, random share 0.006), and no
  space has power for any plant.

The advisory reading was `document_tradeoff`: no space gains on the reweighting onto stage-constant features
without losing what the production space sees. The production stage-PLS space stays the
measurement, and its question stays the one stated at the top of this page.

### Sensitivity given visibility at paper grade

The 2026-11-04 paper grade ([report](reports/stage-span-paper-grade-2026-11-04.md), 500
replicates × 999 permutations per cell) repeated the stage-span measurement under the
planted scale (`span_scale: "planted"`, which makes each edit exact where the sample
scaler looks) at five columns. Its predeclared decision is **`sensitivity_established`**:
size holds at every column, every stage-span plant keeps at least 0.90 of its energy in
the fitted span, and the off-target rates stay within the bound rule.

Target power of the stage-span plants (`angle` for the feature reweighting, `shape` for the single-stage shift,
`delta` for the scaling), at the three effects of each mode:

| column | orientation, 9° / 22.5° / 45° | shape, e = 0.1 / 0.25 / 0.5 | magnitude, e = 0.02 / 0.05 / 0.1 |
|---|---|---|---|
| n = 200, two blocks | 0.74 / 0.88 / 1.00 | 0.70 / 0.97 / 1.00 | 0.23 / 0.69 / 0.94 |
| n = 80, two blocks | 0.40 / 0.41 / 0.99 | 0.21 / 0.72 / 0.97 | 0.04 / 0.24 / 0.62 |
| SEA-AD table, two blocks | 0.38 / 0.38 / 0.96 | 0.21 / 0.68 / 0.97 | 0.06 / 0.19 / 0.54 |
| n = 200, three blocks | 0.98 / 1.00 / 1.00 | 0.91 / 1.00 / 1.00 | 0.43 / 0.88 / 0.99 |
| n = 200, four stages | 0.48 / 0.74 / 1.00 | 0.48 / 0.96 / 1.00 | 0.17 / 0.65 / 0.94 |

- **Capture.** The plants keep 0.92–0.97 of their energy in the span (median per cell).
  Through the fitted basis the feature reweighting reads its intended angle to within 1.3° (SEA-AD,
  45° reads 43.7°).
- **The visibility contrast.** At e = 0.5 the surgeries reach `angle` 0.11–0.49 and
  `shape` 0.08–0.67 at the same columns, keeping 0.2–0.8 % of their energy in the span
  (three-block surgery capture was not measured).
- **Remaining specificity.** The feature reweighting's `shape` rises with the angle: at n = 200 it
  reads 0.030 / 0.046 / 0.070 and at four stages 0.004 / 0.030 / 0.086, at or just above
  the 0.0695 per-cell bound at 45°. The bound rule allows these (3 of 90 rates above it,
  6 allowed, none above the ceiling), but this is the cell to watch in any larger effect.
- **Excluded configurations.** The planted fixed point has no solution when the
  configuration's two in-plane directions nearly tie. It failed for 12 of the 1,000
  four-stage orientation units, which were reported as failures; those two cells read
  over 497 and 491 replicates.

## Tests beside the trajectory test

### Testing outside the span: the split interaction test

The split interaction test (`motco.stats.interaction.interaction_split_test`;
`motco analyze --span-split-test`) asks the out-of-span question without a space. It takes the
group × stage interaction energy of the standardized features, in the fitted PLS model's input
coordinates, and splits it exactly into three parts, each tested by a trace pseudo-F under
Freedman–Lane permutation:

- **`total`**: is there a group × stage difference anywhere in the measured features?
- **`span`**: is there one inside the fitted span, where `delta`, `angle` and `shape`
  decompose it?
- **`complement`**: is there one outside it, where they cannot see it?

The basis is the fitted stage-PLS span. It never sees the group labels and is never refitted,
so its draws are RRPP's at the same seed. The statistic is a ratio because RRPP's residuals
carry a scale shrinkage that an energy sum over thousands of coordinates turns into many null
standard deviations; the pseudo-F computes numerator and denominator from the same permuted
residuals, so the scale cancels.

**"Span" means the fitted span, not the population stage program.** At a strong stage signal
the fitted span keeps 0.90–0.97 of the pooled stage means. At a SEA-AD-like stage signal it
keeps only 0.10 of the population program
([comparison](reports/latent-space-comparison-2026-11-04.md), §9), so a difference along the
true program can fall outside the fitted span.

**Reading the parts.**

- **A `complement` rejection** means the groups differ by stage with energy outside the fitted
  span. It does not mean one group uses a different molecular program: part of an in-span
  difference reaches the complement, and a 45° reweighting within the stage program is rejected by it in 0.35
  (n = 200) and 0.32 (SEA-AD table) of replicates.
- **A `span` rejection** means the difference has energy inside the fitted span. There
  `delta`, `angle` and `shape` say how it differs, with more power: magnitude 0.56 against
  `delta`'s 0.74, a half-step single-stage shift 0.72 against `shape`'s 1.00 (n = 200).
- **A non-rejection of `complement` or `total`** is uninformative unless power has been shown
  at the design and for the kind of difference. An energy test spreads over every coordinate,
  so a sparse difference does not register: on the SEA-AD blocks a planted difference on 20 of
  10,000 features at 2–3 within-stage SDs is rejected by no part above the null rate
  (0.02–0.05).
- **The in-span share** (`span_share`) is descriptive, and must be read against the share a
  null analysis gives at the same rank and design, never against 0: at the plasmode anchor
  (rank 5) the null share is 0.24, and at a two-component span at n = 200 it is 0.006.

The split test has no geometry: it says whether and where the groups differ, never how.

**Validation: `split_validated`** ([report](reports/span-split-2026-11-05.md)). Size holds on
three simulated designs (the 18 control rates read 0.032–0.058 against a per-cell bound of
0.0695) and on the SEA-AD blocks at the case study's configuration (total 0.040, span 0.050,
complement 0.012). The complement rejects the 45° reweighting onto stage-constant features in 1.00 (n = 200) and
0.68 (SEA-AD table) of replicates, where `angle` reads 0.08 and 0.10. At SEA-AD's stage signal
no part has power for any plant, and the complement holds size there (0.05–0.06).

### Testing feature by feature: the interaction scan

Every test above pools the group difference over many dimensions, so a difference confined to
a few features does not register: the SEA-AD plasmode's 20-feature plant was rejected at the
null rate by `delta`, `angle`, `shape` and the three split parts. The per-feature interaction
scan (`motco.stats.interaction.interaction_feature_scan`; `motco analyze --interaction-scan`)
tests the group × stage interaction of each standardized feature on its own:

- **per feature**, the interaction F with the covariate-adjusted full and reduced trajectory
  models;
- **globally**, the permutation p-value of the largest F over the features;
- **feature by feature**, a Westfall–Young step-down max-T adjusted p-value, which controls the
  familywise error rate over all scanned features. A **hit** is a feature with adjusted
  p ≤ 0.05.

The draws are RRPP's at the analysis's seed, with its residual correction. The scan uses
neither the latent space nor the bootstrap.

- **Reading a hit.** This feature's covariate-adjusted group difference changes across stages,
  with the familywise error over all scanned features controlled at 0.05. The per-stage
  differences in `interaction_scan.csv` show how. A hit does not say that the feature drives a
  latent trajectory difference, and correlated neighbours of a differing feature can be hits
  too.
- **Reading a non-rejection.** A scan without hits is uninformative unless power has been
  shown at the design and effect. At the plasmode's design (n = 80, six covariates, 10,000
  features), a ramp to 2 within-stage SDs on 20 features is detected in 0.692 of replicates,
  and a ramp to 3 SDs in every replicate.
- **Maximum against sum.** A maximum pays only for the search, so the scan targets differences
  on few features and the split test's complement those spread over many. The scan is weak
  where a difference spreads thinly: magnitude 0.09 against `delta`'s 0.74.
- **It is not attribution.** Attribution ranks features by their contribution to a latent
  difference already detected and makes no error-rate claim; the scan tests each feature
  directly, without a latent space. Its F is the plain per-feature F, not a variance-moderated
  one.

**Validation: `scan_validated`** ([report](reports/interaction-scan-2026-11-09.md)). Size
holds on three simulated designs (0.048–0.058 against a per-cell bound of 0.0695) and on the
SEA-AD blocks (0.042). Under the plasmode's partial null a feature outside the planted set is a
hit in 0.042 of replicates. At 3 SDs the scan rejects in 1.000 of replicates, against
0.016–0.048 for the other six tests on the same units, and 0.995 of its hits are planted
features.

#### Scanning by block

One maximum over every feature lets the block that most often gives the largest null F set
every block's bar: on the SEA-AD export ATAC gives 0.618 of the null maxima with half the
features. The by-block scan (`motco analyze --interaction-scan-by-block`;
[API](api/analysis.md#by-block)) runs the same step-down within each declared block, on the
same draws, and tests each of the K blocks at 0.05/K. The claim of a hit is unchanged; each
block now carries the same share of the error. Use it when the blocks differ in size or their
noise is known to differ. Only K = 2 has been measured.

**Validation: `by_block_validated`**
([report](reports/interaction-scan-blocks-2026-11-10.md)). Size and familywise control hold
(the six simulation controls read 0.046–0.058; real noise 0.040 and 0.044). On an export with
RNA cut to 500 of its 5,000 features the global rate at 2 SDs rises from 0.760 to 0.892 and RNA
recall from 0.069 to 0.158, while ATAC's falls from 0.076 to 0.058. The joint scan stays the
default.

### Against the default analysis: the univariate baseline

The analysis a reader runs first has no integration: a group × stage interaction test on each
feature. The [univariate-baseline report](reports/univariate-baseline-2026-11-23.md) judges it
as a competitor for detection, on one production fit per unit.

- **The trajectory test** enters as one test: the smallest of the `delta`, `angle` and `shape`
  p-values at 0.05 / 3.
- **The per-feature test** is the plain interaction F of each standardized feature, combined
  as its maximum under max-T permutation (`scan`), as any Benjamini–Hochberg discovery at 0.05
  (`fdr`), or as its sum (the split test's `total`).

**Which side leads** (658 simulated features on three blocks, 71 signal cells, paired exact
tests with a 0.10 margin; verdict `complementary`):

| plant family | production leads | per-feature test leads | for example (production; `fdr`) |
|---|---|---|---|
| stage-effect scaling (stage span; surgery magnitude) | 12 cells, at small effects at every design | none | n = 500, surgery e = 0.02: 0.770; 0.074 |
| single-stage shift inside the span | 4 cells, at e = 0.1 (n = 80, 200) and at δ = 0.5 | none | n = 200, e = 0.1: 0.860; 0.420 |
| reweighting within the stage program | none | 3 cells: n = 80 at e ≤ 0.25, δ = 0.5 at e = 0.25 | δ = 0.5, e = 0.25: 0.410; 0.995 |
| reweighting onto stage-constant features | none | 5 cells, at n = 80 and 200 and at δ = 0.5 | n = 200: 0.720; 1.000 |
| surgery feature relocation, at every stage or at one | none | 13 cells: all six at n = 80 and at n = 200, one at n = 500 | n = 80, orientation e = 0.5: 0.482; 1.000 |

The other 34 cells are unresolved, 30 of them with both sides at 0.88 or more. The rule is the
span principle seen from the other side:

- **A stage-effect scaling or a small single-stage shift** moves every feature of the stage program a little, in the
  direction the fit measures. No single F crosses its threshold, and the trajectory statistic
  pools them.
- **A permutation surgery or a reweighting onto stage-constant features** moves few features far, outside the
  span. Each F is large, and the span holds 0.3–1.2 % of the difference.
- **A reweighting within the stage program** is visible to both. The per-feature test wins only where the fit is
  weakest: at n = 80, or at a weak stage effect where the CV rank inflates.

**What only the trajectory test can claim.** The per-feature test has no geometry. Production
names the kind of a difference only as far as its off-target rates hold, and the grade is
`detects_only`: at n = 200 with a weak stage effect (δ = 0.5), a 45° feature reweighting is read as
`shape` in 0.665 of units. The statistic that rejects is a reliable name for the kind at
δ = 2.0 and not at every design.

**The combinations differ in size.** `fdr` (at most 0.062 on the nulls) and `total` (at most
0.060) hold. The max-T `scan` runs above its level at n = 80 on three blocks (0.076 and 0.070
against a bound of 0.0695). A case study that reports the per-feature test beside the
trajectory test fixes which combination it reads, and its multiplicity policy, before any
real-label reading.

**Limits.** Every number holds at 658 simulated features with Gaussian noise and one variance
per feature, where the plain F is exact. No real-noise reading of either side exists on
methylation, expression or proteomics blocks (roadmap open item 2), and the map depends on the
plant families chosen.

### Measuring in the full feature space

The two tests above detect a difference outside the span. Neither measures it: they give a
p-value, not an angle or a path length. The span's own statistics cannot hold such a
difference, and the full standardized feature space, where all of it is, reads noise as
geometry. The bias-corrected estimates (`motco.stats.corrected`;
`motco analyze --corrected-estimates`) remove that noise in closed form and measure the two
trajectories in the full space ([report](reports/corrected-estimates-2026-12-09.md),
`undercoverage`).

- **What the full space reads without the correction.** With 200 samples and no group
  difference, the `angle` between the two groups' net displacements over all 498 features reads
  19.9° in the median, and 31.3° on the SEA-AD table. A planted 45° feature reweighting reads 3.2–3.4° too
  wide at 200 samples and 7.6–7.8° on the SEA-AD table.
- **What the correction does.** `delta`, `angle` and `shape` are functions of the Gram matrix
  of the LS-mean vectors. That matrix exceeds the population one by the noise traces times a
  known matrix, and the full model's residuals estimate the traces, so the excess is
  subtracted with no basis and no refit. With no group difference the corrected `angle` reads
  0° in the median. A planted 45° feature reweighting reads 0.9° narrow at 200 samples and 2.1–2.4° narrow
  on the SEA-AD table.
- **A reweighting onto stage-constant features reads like one within the stage program.** The corrected angle's median error
  at φ = 90 is within 0.4° of the one at φ = 0, where the fitted span holds 0.008 of a
  reweighting onto stage-constant features at 200 samples ([visibility profiles](#visibility-profiles-across-alignment)).

**An estimate is not a finding.** The estimates draw no permutation and return no p-value. An
interval that excludes zero is not a rejection at the trajectory test's size, and a permutation
null carries the same noise excess as the observed statistic, so the correction does not change
what is rejected. Detection outside the span stays with the
[split interaction test](#testing-outside-the-span-the-split-interaction-test).

**An unresolved statistic.** Every corrected statistic is built from squared lengths: the
`angle` from each group's squared net displacement (last stage minus first), the path lengths,
`delta` and `shape` from every squared stage step. A corrected squared length is unbiased, but
its root is not, and where the squared length is not above its noise the root reads the noise.
A statistic is therefore reported only when the squared lengths it depends on are at least
twice their jackknife standard error. Otherwise it is recorded as unresolved, with no corrected
value and no interval, and the reason names whether a net displacement or a stage step was the
one not distinguishable from zero.

- **Where nothing is resolved.** At the weak stage signal calibrated to SEA-AD's held-out AUROC
  no statistic was resolved in 2,800 units. The SEA-AD table at 16 times the features resolves
  the `angle` in 15–18 of 500 units and the lengths in none.
- **Covariates cost resolution at small samples.** With three covariate columns on the SEA-AD
  table the `angle` is resolved in 207–209 of 500 units, against 479–500 without them.

**Which trace.** The noise trace can be one for every sample, one per group or one per
group × stage cell.

| trace | assumes | held in | failed in | label |
|---|---|---|---|---|
| `pooled` | one noise dispersion for every sample | equal dispersion | covariates, 4 times the features | `undercoverage` |
| `group` | a dispersion that may differ between the groups | equal and unequal group dispersion | covariates, 4 times the features | `undercoverage` |
| `cell` | a dispersion that may differ by group and by stage | equal, unequal group and unequal stage dispersion, covariates (at its bound) | 4 times the features | `undercoverage` |

- **Under unequal group dispersion one trace is the wrong correction.** With the second group's
  noise SD doubled, the `pooled` signed path-length difference misses the truth in 36 to 445 of
  about 500 units. With a trace per group or per cell it misses in at most 15.
- **At equal dispersion the traces agree**, and more traces cost at most 8 % of interval width
  on the SEA-AD table.

**What the intervals are worth.** Every reading above its bound is the `angle`'s interval on a
planted feature reweighting: it misses in 7.8–9.1 % of the units at 4 times the features and in 9.6 % with
covariates on the SEA-AD table, against a level of 5 %, and nearly always with the true angle
wider than the interval. At the reference width and at 16 times the features it misses in
1.2–3.4 %. The intervals of the signed path-length difference and of `shape` covered in every
family they were judged in. No trace is validated, so the block is a measurement without an
interval claim, and the `angle` interval's repair is its own change.

**How far the validation carries.** Real noise was read at the null only, on SEA-AD's astrocyte
export and ADNI's metabolomics export, with the group labels permuted within stage. Neither is
the intended data, and a real export has no population means against which a non-zero estimate
could be checked. On both, at every design point up to 1,501 participants, no statistic was
resolved in 2,499 units: the uncorrected `angle` between the two label-permuted halves reads
71–86° where the truth is 0°. The stage signal of both exports is below the noise of the full
feature space, so the estimator reports nothing there, and whether its intervals cover on real
noise is unread.

## Operating limits

Four properties of a cohort change what the trajectory test's result means: the strength of
its stage effect, the two groups' noise dispersion and cell sizes, its features per sample,
and the stage-wise spread of its residuals. All four were read in simulation.

### A weak stage effect against sample size

The production space is fitted to the stage program, so a weak stage effect weakens the fit:
the CV rank inflates, `delta` and `shape` lose power, and a feature reweighting is read as `shape`. The
[stage-effect scaling report](reports/stage-effect-scaling-2026-11-24.md) asks whether more
samples buy that back. In the generator a design's information about the stage program grows
as δ√n, so each weaker design is paired with a committed design at the same δ√n.

**The verdict is `mixed`: a weak stage effect is not just a smaller sample.** Labels by plant
family over five pairs (production omnibus, Fisher's exact test at 0.025 / 53 with a 0.10
margin):

| plant family | weaker design costs | weaker design gains | for example (weaker; match) |
|---|---|---|---|
| stage-effect scaling | none | 6 of 15: at δ = 1.0 against δ = 2.0, and at the calibrated weak signal | δ_c / 2, n = 1,280 against δ_c, n = 320, e = 1: 0.805; 0.330 |
| single-stage shift inside the span | none | 3 of 15, at δ = 1.0 | δ = 1.0, n = 320 against δ = 2.0, n = 80, e = 0.1: 0.665; 0.365 |
| reweighting within the stage program | 1 of 15: the smallest feature reweighting at δ = 0.5 | 3 of 15: at δ = 0.5, e = 0.25, and at δ = 0.25 | δ = 0.5, n = 1,280 against δ = 2.0, n = 80, e = 0.1: 0.250; 0.820 |
| reweighting onto stage-constant features | 2 of 8, at δ = 0.5 | none | 20 features: 0.375; 0.835 |

- **Stage-effect scalings and single-stage shifts follow δ√n or do better.**
- **Small feature reweightings cost below δ = 1.0.** Along δ√n = 17.9, a feature reweighting at e = 0.1 reads 0.820
  at δ = 2.0, 0.690 at δ = 1.0 and 0.250 at δ = 0.5.
- **Sample size does not restore the naming.** The δ = 2.0 designs (n = 80, 200, 500) grade
  `names_kind`; every design below δ = 2.0 grades `detects_only`, at any sample size read. On
  the 45° feature reweighting, `shape` reads 0.720 at δ = 0.5, n = 1,280.

**Where a cohort sits.** One row per design, from the anchor cell:

| δ | n | δ√n | held-out AUROC | CV rank median (q10–q90) | pooled-stage capture |
|---|---|---|---|---|---|
| 2.0 | 80 / 200 / 500 | 17.9 / 28.3 / 44.7 | 1.000 | 2 (2–2) | 0.934 / 0.973 / 0.989 |
| 1.0 | 320 / 800 | 17.9 / 28.3 | 1.000 | 2 (2–3) / 2 (2–2) | 0.971 / 0.987 |
| 0.5 | 200 / 1,280 | 7.1 / 17.9 | 1.000 | 3 (3–3) | 0.905 / 0.984 |
| 0.25 | 800 | 7.1 | 1.000 | 5 (4–6) | 0.934 |
| 0.05 | 320 | 0.89 | 0.664 | 10 (5–19) | 0.288 |
| 0.025 | 1,280 | 0.89 | 0.649 | 19 (19–19) | 0.376 |
| 0.05 | 1,280 | 1.79 | 0.883 | 19 (19–19) | 0.647 |

At the AUROC ceiling the AUROC cannot place a cohort; the CV rank indexes δ, and more samples
do not lower it. Below the ceiling the AUROC follows δ√n, while more samples push the rank to
the cap of 19. ADNI's metabolomics export reads rank 8 at an AUROC of 0.600; SEA-AD's
calibration target is 0.636.

**What is detectable at the case studies' AUROC** (δ_c = 0.05, held-out AUROC 0.664 at
n = 320). Only the largest stage-effect scaling reaches 0.80 (e = 2: 0.835); every feature reweighting and single-stage shift up to
e = 1 reads 0.060 or less for production and 0.125 or less for `fdr`. With four times the
samples (AUROC 0.883) a feature reweighting at e = 1 reaches 0.920, and is read as `shape` in 0.535 of
units.

**Limits.** 658 simulated features with Gaussian noise, equal groups and three stages; the
pairing is exact only in the generator's means; the verdict is by existence at 200 replicates
per design, so an unresolved pair-cell is not an agreement.

### Unequal group dispersion and unbalance

**What the null assumes.** RRPP permutes the reduced model's residuals over all samples, so
each draw hands both groups the pooled noise. The null therefore assumes that the two groups
share one noise dispersion. Two runs read what happens on null data when they do not, and when
the groups differ in size: the
[group-dispersion report](reports/group-dispersion-2026-11-24.md) and the
[unbalance diagnosis](reports/unbalance-diagnosis-2026-11-25.md). s multiplies the second
group's noise SD in every feature, block and stage; the share is the first group's, so at 0.8
the wider group is the smaller and at 0.2 the larger.

**At equal dispersion the limit is cell size, not unbalance (`small_cells`).** Every design at
n ≥ 80 held size, down to a smaller group of 5 samples per stage, balanced or not. The one
failure is `angle` at n = 42 with 7 per stage in both groups: 0.076 against a ceiling of 0.065.
No balanced design below 7 per stage was read; at 5 per stage (n = 30) the production
cross-validation cannot run. The `df` and `leverage` corrections, the per-feature tests and
the omnibus hold in every family.

**A dispersion difference alone loses size (`dispersion_excess`).** Within readings at 13
samples per stage or more in every cell, a rejection is evidence of a difference in trajectory
**or in dispersion**. For each statistic, the smallest scale whose reading is above its
family's ceiling, with rejections of 500 at s = 2 in brackets:

| design | `delta` | `angle` | `shape` |
|---|---|---|---|
| balanced, δ = 2.0 (n = 80 / 200 / 500) | 1.5 / 1.25 / 1.5 (334 / 332 / 295) | none up to 2 (27 / 27 / 29) | none / 2, translation only / none (15 / 27; 62 / 28) |
| balanced, δ = 0.5, n = 200 | 1.5 (287) | 2 (46) | none (15) |
| balanced, band (δ = 0.05, n = 320) | 1.5 (498) | 1.5 (229) | 1.5 (120) |
| wider group the smaller (share 0.8), every column but n = 80 | 1.25 at n = 200, 1.5 elsewhere (315–498) | 1.5 (78–263) | 1.5, 2 in the band (55–125) |
| wider group the larger (share 0.2), δ = 2.0 (n = 200 / 500) | 1.5 / 2 (109 / 76) | none: conservative (2 / 3) | none: conservative (0 / 1) |
| wider group the larger, δ = 0.5 | 2 (105) | none: conservative (4) | none: conservative (1) |
| wider group the larger, band | 1.5 (350) | 1.5 (110) | 1.5 (92) |

- **`delta` reads a dispersion difference in every direction.** Balanced groups are not
  protected: at n = 200 and δ = 2.0, s = 1.25 already gives 86 of 500.
- **`angle` and `shape` read it where the wider group is the smaller, or where the stage fit
  is weak.** Where the wider group is the larger they turn conservative at δ ≥ 0.5.
- **The per-feature tests are not protected either**, in a different direction: `fdr` and
  `total` hold with balanced groups and fail where the wider group is the smaller (`fdr` 134
  of 500 at n = 200, share 0.8, s = 1.25).

**Placing a cohort.** The scale acts on every feature, so the ratio of the two groups'
within-cell variances in the production scores is s² in every component.

1. Fit production. In the scores, take each group's residuals from its own group × stage cell
   means and pool them over stages.
2. The square root of the larger group variance over the smaller is the cohort's counterpart
   of s. Note whether the wider group is the smaller one.
3. Read the cell table, the CV rank and the held-out AUROC beside it, which place the cohort in
   the table above.

A case study that rejects reports this ratio, and which group is wider, beside the rejection.
Neither case study's dispersion has been read, and neither rejects.

**No repair is established.** Draws that permute the residuals within each group
(`RRPP(..., strata=<group>)`, exposed by neither the harness nor `motco analyze`) keep each
group's own dispersion. Rejections of 500 on the anchor at s = 2, unrestricted → within group:

| design (s = 2) | `delta` | `angle` | `shape` |
|---|---|---|---|
| n = 200, balanced | 332 → 319 | 27 → 29 | 27 → 28 |
| n = 200, wider group the smaller (share 0.8) | 412 → 288 | 94 → 22 | 118 → 10 |
| n = 200, wider group the larger (share 0.2) | 109 → 223 | 2 → 21 | 0 → 30 |

They bring `angle` and `shape` back where the wider group is the smaller, and leave `delta`
above its ceiling in every dispersion family. Where that `delta` excess comes from is still
unread. The [dispersion diagnosis](reports/dispersion-diagnosis-2026-11-30.md) measured the
units on a stage basis fitted to a second sample of the same population. Its verdict is
`reference_failed`, because that basis lost size on `angle` at equal dispersion in the
weak-stage band (42 of 500 against a ceiling of 39). Beside the verdict, deciding nothing, the
independent basis's `delta` read 13–34 of 500 in every design. No null that keeps production's
fitted basis fixed is known to hold size under unequal dispersion (roadmap open item 17).

**At a weak stage effect, the reference's excess comes from the Freedman–Lane draws, not from
the basis (`estimated_null`).** The
[independent-basis report](reports/independent-basis-2026-12-19.md) read that basis on 6,000
fresh null units, under several nulls that share its draws.

- **Freedman–Lane draws** keep the reduced model's fitted values. With no group effect, those
  are the stage means pooled over the groups, noise included. Every draw adds each cell's own
  noise on top, so the trajectory common to both groups is longer in the null than in the data.
- **The population nulls** put the generator's population cell means where the fitted values
  were. The population null also permutes the samples' deviations from those means.

Rejections of 1,000 at p < 0.05, `delta` / `angle` / `shape`. The independent basis is fitted
at the unit's cross-validated rank. Bold is above the ceiling of 68.

| design (n = 320, share 0.8, equal dispersion unless named) | independent, Freedman–Lane within group | independent, population means + residuals | independent, population null | production (own scores and draws) |
|---|---|---|---|---|
| band, δ = 0.05 | 46 / **76** / 37 | 45 / 60 / 47 | 42 / 61 / 49 | 53 / 58 / 53 |
| band, balanced | 19 / **69** / 39 | 55 / 49 / 46 | 55 / 48 / 46 | 44 / 46 / 46 |
| band, balanced, s = 2 | 40 / **103** / 51 | 59 / 43 / 54 | 56 / 41 / 54 | **989** / **441** / **217** |
| δ = 0.1 | 49 / 52 / 43 | 58 / 40 / 51 | 51 / 40 / 49 | 46 / 47 / 49 |
| δ = 0.2 | 51 / 51 / 58 | 54 / 50 / 53 | 54 / 48 / 53 | 47 / 50 / 52 |
| δ = 0.5 | 52 / 52 / 49 | 55 / 53 / 55 | 53 / 53 / 52 | 42 / 55 / 38 |

- **A basis the samples did not fit holds size under the population null in every design.** On
  the same basis and indices, Freedman–Lane draws exceed on `angle` in all three band designs
  and hold from δ = 0.1. Replacing only the fitted values removes the excess. On the units
  where the diagnosis read 42 and 49 of 500, the population null reads 24 and 23.
- **The common trajectory.** In the band, the Freedman–Lane draws make its squared length 1.30
  to 1.72 times the data's on the independent basis, and the population nulls 0.98 to 1.03
  times. The Freedman–Lane ratio is 1.09 at δ = 0.1, 1.02 at 0.2 and 1.01 at 0.5.
- **The excess grows with the measured dimension.** It is absent at a fixed rank of 2, and at
  rank 19 `angle` reads 76–120. The population null holds at both ranks.
- **Production holds at equal dispersion** in the band and on the ladder, at most 58 of 1,000.
  Its fit puts the samples' noise into the stage directions, so beside that apparent program
  the pooled means' noise is small: the Freedman–Lane ratio on its scores is 1.01–1.05.
- **At s = 2 in the band, production exceeds on every statistic.** Its `angle` reads 441 of
  1,000, against 27 of 500 at δ = 2.0. Where the stage fit is weak, a dispersion difference
  moves `angle` too.
- **`motco analyze` and the harness run what they ran.**
- **Neither population null is a remedy.** The population null needs the population's cell
  means, and the independent basis a second sample of the population. No cohort has either, so
  they locate the excess and repair nothing.
- **The exchange of rows within stage is the one null here a cohort could run.** It tests the
  absence of any group effect, a group offset included. Its labels are not exchangeable at
  unequal dispersion, and it was recorded only, with no power reading.
- **What it opens.** Open item 17 now names its reference: the independent basis under the
  population null, read on fresh units of the unequal-dispersion designs.

**Limits.** Simulated Gaussian noise at 658 features, one scale applied to every feature of one
group, three stages and no covariates. A dispersion that varies by feature, a difference in
correlation structure, and power under unequal dispersion were not read. `small_cells` rests on
one reading, and the re-read rule was written after the dispersion rates were known. The
independent-basis run read null units only, so no null's power was read. Its rule was written
after a pre-check that saw rejection rates. No real cohort's stage effect was read against its
nulls, although the case studies' held-out AUROC (0.60 and 0.64) is the band's.

### Many null features

The data MOTCO is meant for holds far more features than the generator's 658, most of them
with no stage or group signal. The [feature-count report](reports/feature-count-2026-12-01.md)
appends null copies of the reference to committed designs (`null_feature_copies`), at 4 and 16
times the reference features (2,632 and 10,528), and reads every unit against its own dataset
at 658 features.

**The verdict is `baseline_leads`.** At width 16 the per-feature test leads in 18 of 33 signal
cells and production in none. At width 4 the map is still complementary (production 5,
per-feature 17), and at width 1 it is the committed one (production 12, per-feature 8).

- **Size holds** for `delta`, `angle` and `shape` at every width. `delta` and `shape` turn
  conservative as null features are added at δ = 0.5 and 2.0. `angle` does not: at n = 80 its
  translation control reads 41 of 500 at widths 4 and 16, the family's ceiling.
- **What null features cost.** Against its own units at 658 features, the production omnibus
  loses power in 26 of 53 signal cells at width 4 and 25 of 33 at width 16; `fdr` in 11 and
  10.
- **The fit keeps separating the stages, along directions that carry noise:**

| design | features per sample (widths 1 / 4 / 16) | held-out AUROC | rank median | pooled-stage capture |
|---|---|---|---|---|
| `n80` | 8.2 / 32.9 / 131.6 | 1.000 / 1.000 / 0.988 | 2 / 3 / 6 | 0.934 / 0.767 / 0.433 |
| `n200` | 3.3 / 13.2 / 52.6 | 1.000 / 1.000 / 1.000 | 2 / 3 / 5 | 0.973 / 0.889 / 0.675 |
| `n500` | 1.3 / 5.3 / 21.1 | 1.000 / 1.000 / 1.000 | 2 / 2 / 4 | 0.989 / 0.945 / 0.839 |
| `n200_delta0.5` | 3.3 / 13.2 / 52.6 | 1.000 / 1.000 / 0.934 | 3 / 7 / 8 | 0.905 / 0.712 / 0.352 |
| `band_n320` | 2.1 / 8.2 / 32.9 | 0.664 / 0.536 / 0.506 | 10 / 3 / 2 | 0.288 / 0.038 / 0.009 |
| `band_n80` | 8.2 / 32.9 / 131.6 | 0.541 / 0.513 / 0.503 | 2 / 2 / 2 | 0.034 / 0.009 / 0.003 |

- **The held-out AUROC does not show the loss** at δ = 0.5 and 2.0; at the case studies' stage
  signal it falls to chance by width 4.
- **Reweightings within the stage program follow the selected rank.** A feature reweighting at e = 0.1, n = 80 is read by
  `angle` in 178 of 187 units at rank 2 and 0 of 13 at rank 3 at 658 features, so production's
  feature reweighting reading is not monotone in the number of features.

**Placing a cohort.** Two numbers place a cohort: its features per sample after any filtering,
and its held-out stage AUROC (`motco analyze` records it).

- **AUROC near 1 and up to about 13 features per sample:** the map is the complementary one.
  Production leads on small stage-effect scalings and single-stage shifts, the per-feature test on feature reweightings.
- **AUROC near 1 and 33 or more features per sample:** production led on no signal cell read
  there. Read the per-feature test first, or filter label-blind upstream to fewer features per
  sample. In simulation the opt-in sparse arm leads there on small stage-effect scalings and single-stage shifts
  ([the candidates at many null features](#the-candidates-at-many-null-features)).
- **AUROC near the case studies' 0.60–0.66:** at 2 features per sample production leads only on
  the largest stage-effect scalings; by 8 features per sample the stage signal is gone from the fit (AUROC
  0.536, capture 0.038).
- SEA-AD's 125 features per donor at n = 80 sits near the `band_n80` row at width 16, where
  every arm holds size and the span keeps 0.003 of the stage program.

**Limits.** The added features are independent null copies of the reference. Noise shared
between copies, a weak stage signal spread over many features, blocks widened unequally,
unbalanced groups and four stages were not read at width, and no real cohort was read.

### The permutation null: unrestricted or within stage

RRPP tests the group × stage interaction by permuting the reduced model's residuals
(Freedman–Lane). The two nulls the package offers differ in what they assume:

- **Unrestricted draws** (the default) assume the residuals are exchangeable across all
  samples.
- **Within-stage draws** (`permutation_strata="stage"`, `--permutation-strata stage`) assume
  they are exchangeable only within each stage, so only the group assignment within a stage is
  randomized.

**When the choice matters.** When the residual spread differs by stage, the unrestricted draws
mis-size the null in a direction the design sets. On Gaussian data with no group difference on
the SEA-AD cell table (rejections of 1,000 for `delta` / `angle` / `shape`):

| stage variances | unrestricted | within stage |
|---|---|---|
| equal (d = 2) | 66 / 59 / 55 | 66 / 57 / 53 |
| largest stage narrowest, doubled (d = 5) | 102 / 56 / 93 | 52 / 58 / 48 |
| largest stage widest, doubled (d = 2) | 34 / 28 / 24 | 57 / 38 / 38 |

Production's scores were read under stage-unequal noise on ten null designs and hold size with
the unrestricted draws ([the candidates in simulation alone](#the-candidates-in-simulation-alone)).

**The within-stage null is opt-in: `specificity_excess`**
([report](reports/within-stage-permutation-2026-11-16.md)). On production's scores it holds
size in all four families read and keeps protected power at its limit, but in the stage-effect
band it adds off-target `delta` and `shape` rejections on reweightings within the stage program (for example
`delta` 0.08 → 0.21 at the SEA-AD table, δ = 0.5, feature reweighting e = 0.5). On ADNI's noise it holds
at 80, 200 and 500 participants and fails at the full cohort (`delta` 35 and `angle` 38 of
500; [ADNI anchor](reports/adni-real-noise-anchor-2026-11-17.md) §5).

**What it means for an analysis.** The unrestricted draws stay the default of `RRPP`, the
harness and `motco analyze`. A within-stage `delta` or `shape` rejection beside an `angle`
difference is not evidence of a size or shape change, and no case study reports within-stage
p-values as its test. The split interaction test and the interaction scan draw their own nulls
unrestricted and reject the setting.

## Alternatives measured against production

Each alternative below was measured against production on matched units under a decision
fixed in advance. None replaced it, and each stays an opt-in setting or a harness diagnostic.

| alternative | what it changes | status | where it gains | where it fails |
|---|---|---|---|---|
| `pca`, `pls_within_group`, `pls_residual_pca`, `concat` | the measurement space | diagnostics only | `concat` keeps a reweighting onto stage-constant features | in-span power, or validity without a refit per permutation |
| orthonormal span coordinates | the metric inside the span | `power_loss` | removes the shear's off-target `shape` | 19 of 45 target cells lose power |
| block weighting (`equal_variance`) | the fitted span | opt-in; a sensitivity analysis | three of five simulated design families | size at a weak stage effect and under stage-unequal noise; no lead at 16 times the features |
| sparse stage-PLS (`sparse_block`) | the fitted span | opt-in; a sensitivity analysis at many features per sample | leads the per-feature test on 11 of 33 cells at 16 times the features | no gain at 658 features; no real-noise size reading at that design |
| `predictive_orthonormal` | the measured dimension (K − 1) | opt-in | three of five simulated design families; 7 of 33 cells at 16 times the features | specificity at unbalanced and ADNI designs; size under stage-unequal noise and on the SEA-AD anchor |
| `predictive`, `predictive_fitted` | the measured dimension | opt-in diagnostics | the pilot's simulated target cells | specificity, and size on the SEA-AD anchor |
| within-stage draws | the permutation null | opt-in | size under stage-unequal dispersion | off-target `delta` and `shape` on reweightings within the stage program ([above](#the-permutation-null-unrestricted-or-within-stage)) |

### Measurement spaces that keep the feature reweighting, and what they cost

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

The label-free and two-sided spaces keep the full feature reweighting because their bases are not
built only from the pooled stage means. Neither replaces the production space: `pca`
loses the shape test at small n, and the two-sided basis needs a refit inside every
permutation to be valid. The stage-PLS space stays the production measurement.

### Orthonormal span coordinates: measured, not adopted

Orthonormal span coordinates measure on `X_in·Q`, with `Q = qr(R)` an orthonormal basis of the
fitted span, rather than on the scores. The fit, rank and permutation draws are unchanged. The
setting is harness-only (`SimulationEvaluationParams.latent_coordinates = "orthonormal"`). The
[2026-11-09 validation](reports/orthonormal-coordinates-2026-11-09.md) measured both coordinate
systems on the same units; its verdict is **`power_loss`**.

- **Size holds**: 0.000–0.066 at the 60 paper-grade controls.
- **The leak is removed.** The 45° feature reweighting's off-target `shape` goes 0.070 → 0.000 at n = 200
  and 0.086 → 0.000 at four stages.
- **Target power is lost.** 19 of 45 target cells lose, 16 of them beyond the Bonferroni
  ceiling, nearly all at n = 80, on the SEA-AD table and at four stages: the SEA-AD table's
  45° feature reweighting reads `angle` 0.962 → 0.760, and its e = 0.1 magnitude `delta` 0.542 → 0.416.
- **Why the scores have more power is open.** The population `angle` and `shape` are equal in
  both coordinate systems. Where the orthonormal coordinates lose, their `angle` null is wider:
  at the SEA-AD anchor the 95th percentile is 34.6° against 26.1°.

Production stays on score coordinates. The shear is a measured trade-off: it lets a 45°
feature reweighting leak into `shape` at up to 0.086, and it buys up to 0.23 of target power at small,
unequal or four-stage designs. An off-target `shape` or `delta` rejection beside a strong
`angle` or `shape` rejection can be the shear's.

### Which stage-supervised space: weighting and sparsity

Two opt-in settings change the fitted span without changing its stage objective, so neither
can see outside the stage span:

- **Block weighting** (`block_weighting: equal_variance`; [API](api/analysis.md#block-weighting))
  multiplies each standardized block by 1/√p_b, so each block has unit total variance instead
  of a share that grows with its feature count. `delta` is then in the weighted metric.
- **Sparse stage-PLS** (`sparsity: {scope: block}`; [API](api/analysis.md#sparse-stage-pls))
  lets each component load on a budget of features per block, chosen with the rank by the same
  held-out AUROC. A budget can drop features that carry only noise, at the price of any stage
  signal they carry.

The production latent-space selection
([report](reports/production-latent-space-2026-11-10.md)) compared them with production on the
latent-space comparison's three designs and on the SEA-AD plasmode. Its verdict is
**`keep_production`**:

- **No gain where production has none.** At the weak design every arm rejects at 0.01–0.07 and
  keeps 0.08–0.10 of the stage program at the anchor.
- **Size.** Every arm holds size in simulation. On the plasmode anchor the sparse arms read
  `delta` 0.11, above the ceiling at 100 replicates, where production reads 0.11 on the same
  replicates; the decision counts it as `size_excess`.
- **A gain at a strong stage signal that follows the rank.** At δ = 2.0 the candidates reject
  more often where production is below saturation (`angle` 0.46 → 0.90–1.00 for the SEA-AD
  table's 22.5° feature reweighting), because production's CV picks rank 3 there and the candidates rank
  2.

Two later readings in simulation alone refine that. At 658 features
([the candidates in simulation alone](#the-candidates-in-simulation-alone)) block weighting
qualifies in three design families and sparse stage-PLS still reads `keep_production`. At 16
times the features ([the candidates at many null features](#the-candidates-at-many-null-features))
sparse stage-PLS leads the per-feature test on 11 of 33 signal cells where production leads on
none. A case study may declare either as a sensitivity analysis.

### The measured dimension: fit rank against predictive subspace

The production statistics are computed in as many dimensions as the cross-validation selects
components. The rank does two jobs: it regularizes the stage fit, and it sets the dimension of
the measurement. Dimensions beyond the stage program cost power on what the span sees: two
near-empty added components halve magnitude `delta` (0.74 → 0.37 at n = 200 in the
latent-space comparison).

**The predictive subspace.** The stage labels are one-hot, so the fit's Y loadings have rank
K − 1 whatever the fit rank is, and the fitted stage labels move only along K − 1 directions of
the score space. Measuring there keeps the fit, the CV and the rank, and drops the score
directions that do not move the fitted labels. At a fit rank of K − 1 or less it is the score
measurement. Three coordinate systems on that subspace are opt-in (`latent_coordinates`;
[analysis](api/analysis.md#predictive-subspace-coordinates)): `predictive` (the scores
projected on it), `predictive_orthonormal` (the input coordinates on an orthonormal basis of
it) and `predictive_fitted` (the fitted stage indicators).

**A lower fit rank is not the same thing.** Forcing the fit to K − 1 components truncates it,
and the later components are what aim the K − 1 directions: in the stage-effect band the forced
rank-2 fit keeps 0.34–0.48 of the pooled stage program, against 0.73–0.88 for production and
0.67–0.87 for the predictive subspace.

**What the predictive subspace gives up.** What production sees through its extra components:
the Phase 6 feature-set orientation surgery at e = 1.0 is read by production at `angle` 0.66
and by the predictive arms at 0.48–0.49. In the band the predictive arms also read a 45°
feature reweighting as 18–20° where the population reads 43–45° through the same map.

**The pilot's verdict: `keep_production`**
([report](reports/predictive-subspace-2026-11-12.md)).

- **Size fails on real noise.** On the SEA-AD plasmode's anchor all three reject `delta` at
  0.13–0.136 and `shape` at 0.076–0.078, where production reads 0.042 and 0.026 on the same
  replicates. Size holds at every simulated design.
- **No protected power is lost, and the gains are large.** All three gain in 10 of the 18
  δ = 2.0 target cells (the SEA-AD table's 22.5° feature reweighting goes from 0.41 to 1.00) and in 29–30
  of 36 target cells in the stage-effect band.
- **Specificity depends on the metric.** `predictive` adds to production's reweighting-into-`shape`
  leak in the band, and `predictive_fitted` leaks at δ = 2.0. `predictive_orthonormal` passes
  both families.
- **The CV rank sits next to a leak.** One more fit component turns the 45° feature reweighting's
  off-target `shape` at δ = 2.0 from 0.03–0.04 into 0.92–0.99.

Production and `motco analyze` therefore measure in the fitted span's scores. The real-noise
excess was then followed on two cohorts ([real-noise readings](#real-noise-readings)), and on
2026-11-25 the candidates were re-read in simulation alone, with the real-noise readings kept
as limits and not as vetoes. No default moved.

### The candidates in simulation alone

The run ([report](reports/candidate-simulation-2026-11-25.md)) read `predictive_orthonormal`,
`weighted` and `sparse_block` against production on the same datasets and draws, in five
design families, under a decision fixed before any unit ran.

**Verdict: `scoped_candidates`.** No arm qualifies everywhere, so no default changes. Labels by
family:

| arm | `core` (δ = 2.0, n = 80 / 200 / 500) | `weak_stage` (δ = 0.5, δ = 1.0 at n = 320, the band) | `four_stages` (n = 200, δ = 2.0 / 0.5) | `unbalanced` (SEA-AD table at δ = 2.0 / 0.5, share 0.8) | `adni_design` | stage dispersion |
|---|---|---|---|---|---|---|
| `predictive_orthonormal` | qualifies (2 of 27 gains) | qualifies (18 of 27) | qualifies (8 of 18) | specificity_excess | specificity_excess | fails |
| `weighted` | qualifies (8 of 27) | size_excess | qualifies (7 of 18) | qualifies (10 of 27) | no_gain | fails |
| `sparse_block` | no_gain (`n200` only) | specificity_excess (two designs) | not run | not run | not run | not run |

- **`predictive_orthonormal` gains where production's CV rank exceeds K − 1**, and only there:
  the 9° feature reweighting at n = 200, δ = 0.5 (rank 3) goes from 0.080 to 1.000. It fails specificity
  in `unbalanced` (single-stage shifts read as `angle` in up to 0.110 of units, against a ceiling of 0.100)
  and at ADNI's design (a doubled stage-effect scaling read as `shape` in 0.295 against production's 0.060).
- **`weighted` gains a few points broadly** (mean paired difference +0.04 to +0.08 over a
  family's target cells). It fails size in `weak_stage`: `angle` at δ = 1.0, n = 320 reads
  0.082 and 0.090 against a ceiling of 0.078.
- **`sparse_block`** gains nothing at n = 200, where its CV keeps the dense fit, and on the
  band it reads a doubled stage-effect scaling as `shape` (0.135 against 0.050).
- **Production** holds size in every family, and no arm loses protected power.

**Unequal noise by stage.** Ten null designs scale the noise SD by stage, in both groups.
Production holds: 2 of 60 readings above the bound and none above the ceiling. Both candidates
fail where the largest stage has the narrowest noise, the direction of the SEA-AD excess
(`predictive_orthonormal` up to 45 of 500 against a ceiling of 42).

**How far it carries.** Simulated Gaussian noise on 658 features, at 1 to 8 features per
sample. The real-noise readings did not enter the decision and stand as limits. A rule that
recommends an arm from a cohort's design would read the CV rank against K − 1 and the residual
dispersion by stage; it is a separate change.

### The candidates at many null features

The [candidate feature-count report](reports/candidate-feature-count-2026-12-02.md) reads the
three candidates on the feature-count validation's units, so each candidate, production and
the per-feature test are compared within unit.

**The verdict is `candidate_restores`.** At 10,528 features `sparse_block` leads the
per-feature test on 11 of 33 signal cells and `predictive_orthonormal` on 7 (both
`restores_leads`); `weighted` leads on none (`baseline_leads`), as production. A candidate's
lead is judged at 0.025 / 99, three times as strict as production's 0.025 / 33.

**Size holds for every candidate at every width.** Each family of 36 readings allows 3 above
the bound and none above 41 of 500; no candidate uses more than two. The sparse and predictive
arms' statistics stay near nominal at width, where production's and `weighted`'s `delta` and
`shape` turn conservative.

**The map** (candidate leads / per-feature test leads / unresolved):

| arm | width 1 (53 cells) | width 4 (53) | width 16 (33) | width 16 by family: stage-effect scaling / reweighting within the stage program / single-stage shift / reweighting onto stage-constant features |
|---|---|---|---|---|
| production | 12 / 8 / 33 | 5 / 17 / 31 | 0 / 18 / 15 | 0/2/7 · 0/7/2 · 0/3/6 · 0/6/0 |
| `predictive_orthonormal` | 17 / 5 / 31 | 16 / 6 / 31 | 7 / 9 / 17 | 3/1/5 · 1/2/6 · 3/1/5 · 0/5/1 |
| `weighted` | 13 / 4 / 36 | 9 / 9 / 35 | 0 / 17 / 16 | 0/1/8 · 0/7/2 · 0/3/6 · 0/6/0 |
| `sparse_block` | 13 / 6 / 34 | 15 / 7 / 31 | 11 / 6 / 16 | 6/0/3 · 0/2/7 · 5/0/4 · 0/4/2 |

- **`sparse_block` at width 16 leads where production led at 658 features**: on all nine of
  production's width-1 cells among the three designs read there, and on two more. A stage-effect scaling at
  e = 0.1, n = 80 reads 0.590 against production's 0.040 and `fdr`'s 0.095.
- **`predictive_orthonormal`** leads on 7 cells at n = 200 and at δ = 0.5, and on no `n80`
  cell.
- **The per-feature test keeps the feature reweightings.** No candidate leads on a reweighting onto stage-constant features
  at any width. The sparse arm detects the `n80` reweighting onto stage-constant features through `shape` (0.805)
  and `delta` (0.345), not `angle` (0.150), so its rejection names a difference, not its kind.
- **No candidate loses the omnibus to production on the same units.**
- **The sparse fit keeps the stage program**: 0.84–0.94 at width 16 against production's
  0.35–0.84. At 658 features it keeps the full budget in most units and reads like production.
  At δ = 0.5 the ladder's floor binds at width 16 (93 % of units).
- **At the case studies' stage signal no fit recovers the stage program** once null features
  are added: capture below 0.05 for every arm at widths 4 and 16.

**Placing a cohort, by candidate.**

- **AUROC near 1, up to about 8 features per sample:** every candidate leads on at least as
  many cells as production, and the sparse fit is mostly the dense one.
- **AUROC near 1, 33 to 132 features per sample:** `sparse_block` leads on small stage-effect scalings and
  single-stage shifts, and `predictive_orthonormal` on 7 cells at 53 per sample and none at 132. The
  per-feature test still leads on feature reweightings, so a case study that declares the sparse arm reads
  the per-feature test beside it under a multiplicity policy fixed in advance.
- **AUROC near the case studies' 0.60–0.66:** no candidate changes the reading.

**How far it carries.** The added features are independent null copies of the reference with
no signal, the case a sparse fit is built for, and no real cohort was read. `sparse_block`'s
one real-noise reading is the SEA-AD plasmode anchor (`delta` 0.11 against the ceiling 0.10,
where production also read 0.11), and its selection is made in sample with no permutation draw
refitting it. A rule that would recommend the sparse arm from a cohort's features per sample,
with real-noise size at that design as its condition, is roadmap open item 20.

## Real-noise readings

Real-noise readings come from two convenience exports, SEA-AD astrocytes and ADNI's
metabolomics panels, each read with the group labels permuted within stage. Each reading
speaks for its export and the design points it was read at: cohorts do not vouch for one
another, and size alone admits nothing without a gain and specificity at the same design.

### The real-noise size excess, diagnosed

The predictive coordinates exceed size on the SEA-AD plasmode anchor and not in simulation. A
diagnosis re-read the pilot's 800 plasmode units
([report](reports/predictive-size-excess-2026-11-13.md)). The guess: the two predictive
directions of the rank-5 fit hold its in-sample stage fit (stage R² 0.84 against a held-out
AUROC of 0.636), and the reduced model's residuals in them are not exchangeable across stages,
which RRPP's draws assume.

**Verdict: `both_restore`.** Restricting the draws within stage, or fitting the coordinates
out of fold, each brings the anchor within the size rule. Rejections in 500 anchor units for
`delta` / `angle` / `shape`:

| coordinates | pilot (unrestricted draws) | within-stage draws |
|---|---|---|
| `predictive` | 68 / 11 / 38 | 31 / 17 / 33 |
| `predictive_orthonormal` | 67 / 9 / 38 | 29 / 17 / 32 |
| `predictive_fitted` | 65 / 10 / 39 | 28 / 17 / 33 |
| out-of-fold fitted indicators | — | 8 / 7 / 17 (unrestricted draws) |
| production (`pls_cv`) | 21 / 24 / 13 | 19 / 27 / 19 |

The within-stage draws remove the whole `delta` excess but little of the `shape` excess, and
the out-of-fold coordinates carry almost no stage signal. The diagnosis validates no test; it
opened the [within-stage null](#the-permutation-null-unrestricted-or-within-stage).

### A second cohort: the ADNI anchor

The diagnosis predicted that the excess shrinks as participants per feature grow and is absent
on ADNI. The ADNI anchor ([report](reports/adni-real-noise-anchor-2026-11-17.md)) read that on
`adni_sexdiff`'s metabolomics export (1,501 participants on 298 features), at the case study's
configuration with the `df` correction, with participants subsampled within cells.

**Verdict: `excess_absent`.** Production and `predictive_orthonormal` both hold size at every
point under the unrestricted draws. Rejections of 500 for `delta` / `angle` / `shape`:

| cohort, point | features per participant | fit rank | in-sample stage R² | `pls_cv` | `predictive_orthonormal` |
|---|---|---|---|---|---|
| SEA-AD anchor | 125 | 5 | 0.840 | 21 / 24 / 13 | 67 / 9 / 38 |
| ADNI, 80 | 3.7 | 2 (median) | 0.152 | 14 / 12 / 23 | 10 / 16 / 22 |
| ADNI, 200 | 1.5 | 3 | 0.088 | 26 / 20 / 26 | 25 / 10 / 27 |
| ADNI, 500 | 0.6 | 5 | 0.085 | 17 / 20 / 20 | 17 / 21 / 29 |
| ADNI, cohort | 0.2 | 8 | 0.086 | 25 / 32 / 28 | 29 / 20 / 18 |

- **Production has a second real-noise size reading**, at the case study's configuration. The
  cohort's rates are conditional on its one fit, as SEA-AD's anchor rates are.
- **The mechanism stays unread.** ADNI's stage signal is weak (held-out AUROC 0.52–0.60), so
  its in-sample fit is far below SEA-AD's. Forced to ranks 8 and 19 the scores themselves
  exceed (`shape` 41 of 500 at rank 8 and 200 participants; grade `reference_exceeds`), so
  whether an over-fitted fit on ADNI's noise reproduces SEA-AD's excess is unread, and
  production's size depends on a rank its CV does not select here.

### Gain and specificity at ADNI's design

The next reading ([report](reports/adni-gain-specificity-2026-11-17.md)) planted known
differences of the stage program on ADNI's own blocks, at 750 participants and the full
cohort, and in the simulation of ADNI's design. A plant edits the covariate-adjusted stage
configuration and adds the edit to the second group's rows: a stage-effect scaling (intended `delta`), a
feature reweighting by 90°·e (`angle`) or a single-stage shift (`shape`). Each plant has two references:

- **In sample**: the edit of the analysed sample's own configuration. Its off-target truth is
  exact, and it lies where the fit already looks (the span keeps 0.925 of it at 750
  participants).
- **Held out**: the edit of the configuration of the 751 participants outside the sample,
  which no fit was built on (the span keeps 0.536 of it). Only about 0.3 of its energy is the
  cohort's stage program, so no off-target rate of a held-out plant was judged.

A difference along the cohort's true program lies between the two.

**Verdict on `predictive_orthonormal`: `power_loss`.** Size and the gain hold (in simulation 5
of 8 target cells, `delta` 0.12 → 0.485 at a stage-effect scaling of 0.5). It loses protected power on an
in-sample feature reweighting of 90°: production's `angle` rejects it in 0.285 of units at the cohort and
the candidate in 0.05. In simulation it reads stage-effect scalings as `shape` (0.295 against production's
0.06 for a doubled stage-effect scaling). On ADNI's in-sample plants it adds no off-target rejection and
removes most of production's reweighting-into-`shape` leak.

**What production detects on ADNI's noise.** These are production's rates alone. A held-out
plant bounds the detectable effect from above, an in-sample one from below. Target rejection
rates against the 0.80 floor:

| point, reference | `delta`, stage-effect scaling 0.25 / 0.5 / 1.0 / 2.0 | `angle`, feature reweighting 0.25 / 0.5 / 1.0 | `shape`, single-stage shift 0.5 / 1.0 |
|---|---|---|---|
| 750, in sample | 0.175 / 0.665 / **0.995** / — | 0.025 / 0.14 / 0.235 | 0.115 / 0.22 |
| 750, held out | — / 0.22 / **0.855** / 1.0 | — / 0.075 / 0.345 | — / 0.055 |
| cohort, in sample | 0.255 / **0.825** / 1.0 / — | 0.10 / 0.23 / 0.285 | 0.185 / 0.40 |

- **`delta`** reaches the floor from a stage-effect scaling of e = 1 at 750 participants on both
  references, and from e = 0.5 in sample at the cohort.
- **`angle` and `shape`** reach it nowhere, so a non-rejection of either stays uninformative on
  ADNI's noise.
- **Off-target, production leaks.** Of its 32 off-target readings on the in-sample plants, 10
  are above the bound and 7 above the ceiling. A feature reweighting of the stage program is read by
  `shape` more often than by `angle` (0.395 against 0.235 at 750 participants, e = 1). On
  ADNI's noise a production rejection says that the trajectories differ, not how.

A feature reweighting toward a direction orthogonal to the sample's stage span does not stay outside the
fit on ADNI's noise: the CV selects rank 19 and the span keeps about half the plant (recorded,
not judged). The reading speaks for ADNI's export and the two design points.

### The latent plasmode on ADNI: gate failed

The held-out reference above keeps 0.536 in the span, but it is mostly estimation noise, so its
share is not the share of ADNI's stage program. The latent plasmode
([report](reports/adni-latent-plasmode-2026-11-18.md)) estimated the program's own share from
two independent halves of the participants outside the analysed sample, calibrated on Gaussian
cohorts with ADNI's design and a known program.

**Verdict: `gate_failed`, so no capture is stated.** The gate's bias criterion failed, and the
reading would not have resolved either: no interval is narrower than ±1.13 against the limit
±0.15.

**The diagnosis: `information_limited`**
([report](reports/adni-latent-plasmode-diagnosis-2026-11-18.md)). The estimator is sound: its
parts are unbiased, and pooled over the calibration's 24 cohorts the ratio sits on its truth.
The spread belongs to the cohort (89 to 99 % of it is between cohorts), so more units or
splits of ADNI do not narrow it, and ADNI's program energy is 1.2 to 1.9 cohort-level standard
deviations from zero. No two-sided 95 % interval for the capture is bounded.

**What ADNI can say: an upper bound** (recorded, not judged). Production's span holds at most
0.46 to 0.57 of ADNI's program at 80 participants and 0.52 to 0.65 at 200. These are bounds,
not estimates. The only capture of a weak stage program stays the simulated 0.10, and a
resolved real-noise capture waits for a larger cohort or several cohorts.
