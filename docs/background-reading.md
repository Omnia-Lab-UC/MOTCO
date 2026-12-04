# Background reading: from features to the latent space

A curated reading list on one recurring problem of the simulation strategy: a perturbation
applied in feature space (the feature-set surgeries on the per-stage differential
indicators) is meant to move one trajectory statistic (`delta`, `angle` or `shape`), and it
often does not move the latent trajectory the way intuition says. The entries explain why,
give the lineage of the three statistics, and place the generator among other simulators.

This page is background. What MOTCO itself measured about the problem is in
[Measurement visibility](measurement-visibility.md), and each mechanism below links to the
section that measured it.

Compiled 2026-06-10 from PubMed and Google Scholar searches. Checked and extended
2026-12-04: every
entry's bibliographic record was matched against Crossref, DataCite, mEDRA or PubMed, and
the annotations were re-read against the abstracts and against the current pipeline.

## 1. Why a feature change need not move the latent trajectory

The intuition "perturb these features by this much and the latent trajectory moves
*thus*" assumes the feature → latent map transmits the perturbation faithfully. It does
not, through at least four mechanisms that fail in different ways:

1. **The projection drops dimensions.** A linear map onto a few components keeps the part
   of a difference inside the fitted span and discards the rest. A perturbation in a
   dropped direction vanishes (§1.1).
2. **The span is fitted, and estimated.** PCA picks directions by variance. MOTCO's
   stage-PLS picks them by covariance with the **stage** label, both groups pooled. Neither
   criterion follows the direction a group perturbation moves, and with many features per
   sample the fitted directions are themselves poorly estimated (§1.2).
3. **The similarity graph is a modelling choice.** For affinity-based methods (SNF), the
   kernel bandwidth, the neighbour count and the Laplacian normalization shape the spectral
   embedding as much as the data does (§1.3).
4. **High-dimensional geometry is counterintuitive.** Distances concentrate, and lengths
   and angles depend on how the variables are scaled, before any projection (§1.4).

In MOTCO's terms, §1.1 and §1.2 govern the production measurement: the stage-PLS latent
space is where `delta`, `angle` and `shape` are estimated, so a perturbation outside its
span is not measured at all. §1.3 concerns the SNF path, whose use with the Euclidean
statistics is deferred ([roadmap](roadmap.md#phases), Phase 7). §1.4 concerns the
standardized concatenation (`concat`), which is a baseline and not the measurement.

> **Why almost no t-SNE/UMAP literature.** The critiques of neighbour embeddings (Kobak &
> Berens; Kobak & Linderman) are left out. t-SNE and UMAP optimize a low-dimensional layout
> to match a similarity matrix through attractive and repulsive forces, and their known
> pathologies (initialization dependence, exaggerated cluster separation, a global layout
> driven by hyperparameters) belong to that optimization. PCA and PLS are linear maps: they
> truncate, and their failure is "the signal was in a discarded direction". SNF is
> similarity-based, but its embedding is an eigendecomposition of a graph Laplacian, so its
> distortions are spectral (graph construction, eigenvector instability). Two papers from
> that literature are kept for stated reasons: Chari & Pachter (§1.1) for its general
> argument about extreme dimension reduction, and Wang et al. (§1.5) for its protocol.

### 1.1 The projection drops dimensions

- Chari, T., & Pachter, L. (2023). The specious art of single-cell genomics. *PLOS
  Computational Biology, 19*(8), e1011288.
  [doi:10.1371/journal.pcbi.1011288](https://doi.org/10.1371/journal.pcbi.1011288)
  (erratum 2025, [doi:10.1371/journal.pcbi.1013655](https://doi.org/10.1371/journal.pcbi.1013655))

    Shows that reducing hundreds or thousands of dimensions to 2 inevitably distorts the
    data, so claims read off a 2D scatter are often products of the compression. Its
    targets are mostly t-SNE and UMAP. The part that transfers to a linear map is the
    truncation: a 2-component view shows two directions, and a real perturbation can sit
    almost entirely in the others.

**For MOTCO.** The operative question is whether the perturbation lies in the fitted span
([the span principle](measurement-visibility.md#the-span-principle)). The feature-set
orientation and shape surgeries keep about the share a random direction keeps, which is why
their power is low. A second point is specific to PLS. An orthonormal projection (PCA
scores) preserves lengths and angles inside the span it keeps. PLS scores do not: they are
the span seen through a shear, so a difference that is pure in one statistic can leak into
another ([score coordinates](measurement-visibility.md#score-coordinates-the-span-is-seen-through-a-shear)).

### 1.2 Variance, covariance with the label, and features per sample

- Johnstone, I. M., & Lu, A. Y. (2009). On consistency and sparsity for principal
  components analysis in high dimensions. *Journal of the American Statistical Association,
  104*(486), 682–693. [doi:10.1198/jasa.2009.0121](https://doi.org/10.1198/jasa.2009.0121)

    The classic result: when the number of features grows in proportion to the sample size
    (p/n does not go to 0), the leading sample principal component is an inconsistent
    estimate of the population one. Sparsity is the remedy, not the cause: if the signal
    is concentrated in a few coordinates, selecting them first restores consistency. It
    explains "the features changed but the latent space barely moved" as an estimation
    problem and not only a truncation problem.

- Johnstone, I. M., & Paul, D. (2018). PCA in high dimensions: An orientation. *Proceedings
  of the IEEE, 106*(8), 1277–1292.
  [doi:10.1109/JPROC.2018.2846730](https://doi.org/10.1109/JPROC.2018.2846730)

    A review of the spiked-covariance model that makes the previous result quantitative.
    Below a threshold set by the features per sample and the signal's strength, the sample
    direction carries no information about the population one. Above it, the angle between
    them has a nonzero limit that depends on both. It is the unsupervised picture of a
    capture share falling as features per sample grow or the stage effect weakens.

- Chun, H., & Keleş, S. (2010). Sparse partial least squares regression for simultaneous
  dimension reduction and variable selection. *Journal of the Royal Statistical Society:
  Series B, 72*(1), 3–25.
  [doi:10.1111/j.1467-9868.2009.00723.x](https://doi.org/10.1111/j.1467-9868.2009.00723.x)

    The same result for PLS: the estimated PLS direction is inconsistent unless p/n goes to
    0, which motivates sparse PLS. This is the entry closest to the production space, whose
    fitted span degrades as null features are added
    ([many null features](measurement-visibility.md#many-null-features)) and for which
    sparse stage-PLS is an opt-in candidate.

- Lê Cao, K.-A., Boitard, S., & Besse, P. (2011). Sparse PLS discriminant analysis:
  Biologically relevant feature selection and graphical displays for multiclass problems.
  *BMC Bioinformatics, 12*, 253.
  [doi:10.1186/1471-2105-12-253](https://doi.org/10.1186/1471-2105-12-253)

    The multiclass discriminant form of sparse PLS, implemented in mixOmics as `splsda`.
    It is the reference `motco.stats.sparse_pls.SparsePLSDA` is checked against
    ([weighting and sparsity](measurement-visibility.md#which-stage-supervised-space-weighting-and-sparsity)).

- Barker, M., & Rayens, W. (2003). Partial least squares for discrimination. *Journal of
  Chemometrics, 17*(3), 166–173. [doi:10.1002/cem.785](https://doi.org/10.1002/cem.785)

    States what PLS-DA optimizes: its directions come from the between-class structure of
    the label, which ties it to linear discriminant analysis. For MOTCO the label is the
    stage, so the span is built from the pooled stage means and a group difference is seen
    only through its component along them.

- Trygg, J., & Wold, S. (2002). Orthogonal projections to latent structures (O-PLS).
  *Journal of Chemometrics, 16*(3), 119–128.
  [doi:10.1002/cem.695](https://doi.org/10.1002/cem.695)

    Separates the variation in X that predicts the label from the variation orthogonal to
    it, which ordinary PLS components mix. The prediction is unchanged, and the number of
    predictive directions is fixed by the label, not by the number of components. This is
    the idea behind the predictive-subspace coordinates: components beyond K − 1 follow
    within-stage covariance and do not move the fitted stage labels
    ([fit rank against predictive subspace](measurement-visibility.md#the-measured-dimension-fit-rank-against-predictive-subspace)).

- Westerhuis, J. A., Hoefsloot, H. C. J., Smit, S., Vis, D. J., Smilde, A. K., van Velzen,
  E. J. J., van Duijnhoven, J. P. M., & van Dorsten, F. A. (2008). Assessment of PLSDA
  cross validation. *Metabolomics, 4*(1), 81–89.
  [doi:10.1007/s11306-007-0099-6](https://doi.org/10.1007/s11306-007-0099-6)

    Shows how readily PLS-DA overfits when features outnumber samples: the scores of the
    training samples separate the classes even without a real difference. It argues for
    double cross-validation, with the number of components chosen in an inner loop, and for
    permutation tests of the classification. `plsda_doubleCV` selects the rank by a scheme
    of this kind.

- Szymańska, E., Saccenti, E., Smilde, A. K., & Westerhuis, J. A. (2012). Double-check:
  Validation of diagnostic statistics for PLS-DA models in metabolomics studies.
  *Metabolomics, 8*(Suppl 1), 3–16.
  [doi:10.1007/s11306-011-0330-3](https://doi.org/10.1007/s11306-011-0330-3)

    Compares the statistics used to select and judge a PLS-DA model (misclassifications,
    AUROC, Q² and a discriminant Q²) under double cross-validation and permutation.
    Relevant because the rank that the held-out AUROC selects sets the dimension of the
    measurement, and the AUROC can sit at its ceiling while the rank keeps growing.

- Ruiz-Perez, D., Guan, H., Madhivanan, P., Mathee, K., & Narasimhan, G. (2020). So you
  think you can PLS-DA? *BMC Bioinformatics, 21*(Suppl 1), 2.
  [doi:10.1186/s12859-019-3310-7](https://doi.org/10.1186/s12859-019-3310-7)

    Synthetic experiments comparing PLS-DA with PCA across signal-to-noise ratios and data
    models, with cases where the label-free PCA does better. A worked example that the
    choice of projector is part of the experiment.

**Several blocks.** With concatenated omics, a block's share of every fitted direction
grows with its feature count and its leading variance, whatever signal it carries.

- Escofier, B., & Pagès, J. (1994). Multiple factor analysis (AFMULT package).
  *Computational Statistics & Data Analysis, 18*(1), 121–140.
  [doi:10.1016/0167-9473(94)90135-X](https://doi.org/10.1016/0167-9473%2894%2990135-X)

    Multiple factor analysis: each block is divided by the first singular value of its own
    PCA before the joint analysis, so no block sets the first axis alone. The `mfa` value
    of MOTCO's opt-in `block_weighting`.

- Singh, A., Shannon, C. P., Gautier, B., Rohart, F., Vacher, M., Tebbutt, S. J., & Lê Cao,
  K.-A. (2019). DIABLO: An integrative approach for identifying key molecular drivers from
  multi-omics assays. *Bioinformatics, 35*(17), 3055–3062.
  [doi:10.1093/bioinformatics/bty1054](https://doi.org/10.1093/bioinformatics/bty1054)

    The supervised alternative to concatenation: one sparse discriminant component set per
    block, linked across blocks by a design matrix. A comparison point for what MOTCO's
    single concatenated stage-PLS gives up and keeps. MOTCO does not implement it.

**For MOTCO.** The same perturbation can be prominent in one space and absent in another.
The latent-space comparison measured it: PCA at the production rank keeps 0.53–0.54 of the
pooled stage means where stage-PLS keeps 0.93–0.97
([visibility profiles](measurement-visibility.md#visibility-profiles-across-alignment)).

### 1.3 The similarity graph is a modelling choice (SNF)

SNF builds one affinity matrix per omic, fuses them by iterative message passing, and
takes its coordinates from the eigenvectors of the fused graph's Laplacian. The geometry
read off it inherits how the affinity graph is built and how the Laplacian is normalized,
whatever the perturbation.

- Wang, B., Mezlini, A. M., Demir, F., Fiume, M., Tu, Z., Brudno, M., Haibe-Kains, B., &
  Goldenberg, A. (2014). Similarity network fusion for aggregating data types on a genomic
  scale. *Nature Methods, 11*(3), 333–337.
  [doi:10.1038/nmeth.2810](https://doi.org/10.1038/nmeth.2810)

    The method `motco.stats.snf` implements. The affinity construction (the kernel
    bandwidth hyperparameter μ and the K nearest neighbours) sets what "close" means before
    any eigenvector is computed, so a feature perturbation moves the embedding only as far
    as it survives that encoding.

- von Luxburg, U. (2007). A tutorial on spectral clustering. *Statistics and Computing,
  17*(4), 395–416. [doi:10.1007/s11222-007-9033-z](https://doi.org/10.1007/s11222-007-9033-z)

    What the spectral step does: it embeds samples by the leading eigenvectors of a graph
    Laplacian, and the result depends on the graph-construction rule and on the Laplacian
    used (unnormalized, symmetric or random-walk). Spectral coordinates are defined only up
    to sign, and up to rotation within near-degenerate eigenspaces, and are unstable when
    eigenvalues are close. A trajectory's orientation in an SNF embedding is therefore not
    a fixed property.

### 1.4 High-dimensional and flat-Euclidean geometry

- Aggarwal, C. C., Hinneburg, A., & Keim, D. A. (2001). On the surprising behavior of
  distance metrics in high dimensional space. In *Database Theory — ICDT 2001* (Lecture
  Notes in Computer Science, Vol. 1973, pp. 420–434). Springer.
  [doi:10.1007/3-540-44503-X_27](https://doi.org/10.1007/3-540-44503-X_27)

    Distance concentration: as dimension grows, pairwise distances become nearly equal and
    the contrast between near and far collapses, less so for L1 and fractional norms than
    for L2. Lengths and angles measured on all features carry the noise of every feature,
    which is one reason `concat` is a baseline and not the measurement.

- Hall, P., Marron, J. S., & Neeman, A. (2005). Geometric representation of high dimension,
  low sample size data. *Journal of the Royal Statistical Society: Series B, 67*(3),
  427–444.
  [doi:10.1111/j.1467-9868.2005.00510.x](https://doi.org/10.1111/j.1467-9868.2005.00510.x)

    With the sample size fixed and the dimension growing, the data points tend to the
    vertices of a regular simplex: every pairwise distance is nearly the same and is set by
    the noise. For means over a few samples this is a predictable excess in every squared
    length, about tr(Σ) / n per cell. It is the excess the roadmap's bias-corrected
    trajectory estimates subtract in closed form ([roadmap](roadmap.md#open-item-3-bias-corrected-trajectory-estimates-in-the-full-feature-space)).

- Xu, Y., Zang, Z., Hu, B., Yuan, Y., Tan, C., Xia, J., & Li, S. Z. (2024). Complex
  hierarchical structures analysis in single-cell data with Poincaré deep manifold
  transformation. *Briefings in Bioinformatics, 26*(1), bbae687.
  [doi:10.1093/bib/bbae687](https://doi.org/10.1093/bib/bbae687)

    Maps single-cell data to a hyperbolic (Poincaré) disk, on the argument that flat
    Euclidean embeddings distort hierarchical and branching structure. The method is out of
    scope for a linear pipeline. The assumption it questions is MOTCO's too: `delta`,
    `angle` and `shape` are computed under a flat Euclidean metric, so on a curved
    trajectory they measure chords. Nonlinear maps are deferred in the roadmap.

### 1.5 A template for characterizing a black-box map

Included for its method, not its conclusions.

- Wang, Y., Huang, H., Rudin, C., & Shaposhnik, Y. (2021). Understanding how dimension
  reduction tools work: An empirical approach to deciphering t-SNE, UMAP, TriMap, and
  PaCMAP for data visualization. *Journal of Machine Learning Research, 22*(201), 1–73.
  <https://jmlr.org/papers/v22/20-1061.html>

    Decomposes neighbour-embedding methods into attractive and repulsive forces, then
    varies one design choice at a time and records which aspect of the output geometry
    moves. The protocol is the projection-side counterpart of the feature-surgery program:
    vary one knob, hold the rest fixed, attribute the geometric change.

## 2. Trajectory geometry: size, orientation and shape

The decomposition MOTCO uses (`delta`, `angle` and Procrustes `shape` on LS-mean
trajectories) comes from phenotypic trajectory analysis. These papers define each statistic
and the kind of change that moves it.

- Collyer, M. L., & Adams, D. C. (2007). Analysis of two-state multivariate phenotypic
  change in ecological studies. *Ecology, 88*(3), 683–692.
  [doi:10.1890/06-0727](https://doi.org/10.1890/06-0727)

    The two-state case: a change vector is decomposed into magnitude (length) and direction
    (the angle between vectors), with a residual-permutation test. The cleanest statement
    of the separation of size from orientation.

- Adams, D. C., & Collyer, M. L. (2009). A general framework for the analysis of
  phenotypic trajectories in evolutionary studies. *Evolution, 63*(5), 1143–1154.
  [doi:10.1111/j.1558-5646.2009.00649.x](https://doi.org/10.1111/j.1558-5646.2009.00649.x)

    Generalizes to trajectories over several levels and introduces the three attributes
    (size, direction, shape) that MOTCO's estimators mirror. The paper takes a
    trajectory's direction from its first principal component; `motco analyze` defaults to
    the net displacement from the first stage to the last
    ([Real-Data Analysis](api/analysis.md)).

- Collyer, M. L., & Adams, D. C. (2013). Phenotypic trajectory analysis: Comparison of
  shape change patterns in evolution and ecology. *Hystrix, 24*(1), 75–83.
  [doi:10.4404/hystrix-24.1-6298](https://doi.org/10.4404/hystrix-24.1-6298)

    An accessible synthesis with worked comparisons of trajectory size, direction and
    shape. Good for seeing what a shape difference looks like next to a size or
    orientation difference.

- Collyer, M. L., Sekora, D. J., & Adams, D. C. (2015). A method for analysis of phenotypic
  change for phenotypes described by high-dimensional data. *Heredity, 115*(4), 357–365.
  [doi:10.1038/hdy.2014.75](https://doi.org/10.1038/hdy.2014.75)

    Extends the machinery to more variables than subjects, where parametric MANOVA
    statistics cannot be computed, with a permutation-based effect size. The methods paper
    closest to the shape of omics data.

- Schönemann, P. H. (1966). A generalized solution of the orthogonal Procrustes problem.
  *Psychometrika, 31*(1), 1–10. [doi:10.1007/BF02289451](https://doi.org/10.1007/BF02289451)

    The closed-form solution, by a singular value decomposition, for the orthogonal
    transform that best aligns one configuration with another, reflections included. The
    alignment step of the `shape` statistic, which MOTCO takes over all orthogonal
    transforms.

## 3. Trajectory methods beyond Adams and Collyer

Two largely independent lineages compare ontogenetic trajectories. They formalize
direction and size–shape space differently, which is useful for testing which feature
change should move which statistic.

**The Vienna school: trajectories in size–shape space**

- Mitteroecker, P., Gunz, P., Bernhard, M., Schaefer, K., & Bookstein, F. L. (2004).
  Comparison of cranial ontogenetic trajectories among great apes and humans. *Journal of
  Human Evolution, 46*(6), 679–697.
  [doi:10.1016/j.jhevol.2004.03.006](https://doi.org/10.1016/j.jhevol.2004.03.006)

    Compares multi-stage ontogenetic trajectories with relative warps in size–shape space
    and finds that pure heterochrony (species differing only in rate or timing along one
    shared trajectory) does not explain the differences. An empirical case of extent along
    a path and direction of the path not being interchangeable.

- Mitteroecker, P., Gunz, P., Windhager, S., & Schaefer, K. (2013). A brief review of
  shape, form, and allometry in geometric morphometrics, with applications to human facial
  morphology. *Hystrix, 24*(1), 59–66.
  [doi:10.4404/hystrix-24.1-6369](https://doi.org/10.4404/hystrix-24.1-6369)

    A compact review of the distinction between shape, form and size and of how allometric
    trajectories sit in each space. It shows why the same trajectory looks different
    depending on whether size is in the space.

- Huttegger, S. M., & Mitteroecker, P. (2011). Invariance and meaningfulness in phenotype
  spaces. *Evolutionary Biology, 38*(3), 335–351.
  [doi:10.1007/s11692-011-9123-x](https://doi.org/10.1007/s11692-011-9123-x)

    Argues that many phenotype spaces have only an affine structure: when the variables
    have no common scale, distances and angles change with the scaling and are not
    meaningful as such. The counterpoint to the `angle` statistic. In MOTCO the metric is
    set by pooled standardization and then by the PLS score coordinates, and the choice has
    measured consequences
    ([score coordinates](measurement-visibility.md#score-coordinates-the-span-is-seen-through-a-shear)).

**Parallel transport: removing between-group variation before comparing deformation**

- Piras, P., Teresi, L., Traversetti, L., Varano, V., Gabriele, S., Kotsakis, T., Raia, P.,
  Puddu, P. E., & Scalici, M. (2016). The conceptual framework of ontogenetic trajectories:
  Parallel transport allows the recognition and visualization of pure deformation patterns.
  *Evolution & Development, 18*(3), 182–200.
  [doi:10.1111/ede.12186](https://doi.org/10.1111/ede.12186)

    Argues that Procrustes analysis followed by PCA on pooled groups mixes intra- and
    inter-group variation, and uses parallel transport to isolate each group's deformation.
    The outside reference closest to the worry that a pooled projection confounds a
    group's own trajectory with the differences between groups.

**Allometry and disparity**

- Klingenberg, C. P. (2016). Size, shape, and form: Concepts of allometry in geometric
  morphometrics. *Development Genes and Evolution, 226*(3), 113–137.
  [doi:10.1007/s00427-016-0539-2](https://doi.org/10.1007/s00427-016-0539-2)

    Compares how allometry, a size-driven trajectory, is represented in shape space, form
    space and size–shape space. Relevant to the `magnitude` construction: a pure size
    change is expressed differently depending on the space.

- Zelditch, M. L., Sheets, H. D., & Fink, W. L. (2003). The ontogenetic dynamics of shape
  disparity. *Paleobiology, 29*(1), 139–156.
  [doi:10.1666/0094-8373(2003)029<0139:TODOSD>2.0.CO;2](https://doi.org/10.1666/0094-8373%282003%29029%3C0139:TODOSD%3E2.0.CO;2)

    Treats trajectories as what makes disparity (the spread in shape space) grow or shrink
    along development. A view of the cloud and not only the mean vector, useful when an
    effect appears as dispersion.

## 4. Permutation inference for high-dimensional trajectories

Whether a latent difference is called real depends on the null as much as on the
statistic. These entries cover the permutation scheme, what it assumes to be exchangeable,
and what happens when the groups' dispersions differ.

- Collyer, M. L., & Adams, D. C. (2018). RRPP: An R package for fitting linear models to
  high-dimensional data using residual randomization. *Methods in Ecology and Evolution,
  9*(7), 1772–1779. [doi:10.1111/2041-210X.13029](https://doi.org/10.1111/2041-210X.13029)

    The residual-randomization procedure `motco.stats.permutation.RRPP` reimplements. Read
    it for which residuals are assumed exchangeable: a misspecified reduced model, or
    residuals that are not exchangeable across stages or groups, is a common reason an
    effect appears or vanishes
    ([the permutation null](measurement-visibility.md#the-permutation-null-unrestricted-or-within-stage)).

- Freedman, D., & Lane, D. (1983). A nonstochastic interpretation of reported significance
  levels. *Journal of Business & Economic Statistics, 1*(4), 292–298.
  [doi:10.1080/07350015.1983.10509354](https://doi.org/10.1080/07350015.1983.10509354)

    The origin of the scheme RRPP uses: fit the reduced model, permute its residuals, add
    them back to its fitted values and refit the full model.

- Anderson, M. J., & ter Braak, C. J. F. (2003). Permutation tests for multi-factorial
  analysis of variance. *Journal of Statistical Computation and Simulation, 73*(2), 85–113.
  [doi:10.1080/00949650215733](https://doi.org/10.1080/00949650215733)

    Works out which units are exchangeable under each null hypothesis of a multi-factor
    design. No exact permutation test exists for an interaction, and permuting the
    residuals of the reduced model is the approximate test that behaves best. The
    group × stage interaction is the hypothesis every MOTCO statistic tests.

- Winkler, A. M., Ridgway, G. R., Webster, M. A., Smith, S. M., & Nichols, T. E. (2014).
  Permutation inference for the general linear model. *NeuroImage, 92*, 381–397.
  [doi:10.1016/j.neuroimage.2014.01.060](https://doi.org/10.1016/j.neuroimage.2014.01.060)

    Compares the permutation schemes for a linear model with nuisance variables, recommends
    Freedman–Lane, and formalizes exchangeability blocks: permuting only within blocks when
    observations are not exchangeable across them. The framework for the within-stage and
    within-group draws.

- Anderson, M. J. (2001). A new method for non-parametric multivariate analysis of
  variance. *Austral Ecology, 26*(1), 32–46.
  [doi:10.1111/j.1442-9993.2001.01070.pp.x](https://doi.org/10.1111/j.1442-9993.2001.01070.pp.x)

    The pseudo-F statistic computed from sums of squares in any number of variables and
    tested by permutation. The statistic of the
    [split interaction test](measurement-visibility.md#testing-outside-the-span-the-split-interaction-test).

- Anderson, M. J., & Walsh, D. C. I. (2013). PERMANOVA, ANOSIM, and the Mantel test in the
  face of heterogeneous dispersions: What null hypothesis are you testing? *Ecological
  Monographs, 83*(4), 557–574. [doi:10.1890/12-2010.1](https://doi.org/10.1890/12-2010.1)

    Shows by simulation that a permutation test of location tolerates unequal dispersions
    when the design is balanced and not when it is unbalanced: it is liberal when the
    smaller group is the more dispersed and conservative when the larger one is. The
    outside reference for the question MOTCO measured on its own statistics
    ([unequal group dispersion and unbalance](measurement-visibility.md#unequal-group-dispersion-and-unbalance)).

## 5. Latent factors and generative factors

The disentanglement literature formalizes the assumption the intuition makes, that a
change in one generative factor changes the representation in a sparse, localized way, and
documents when it fails.

- Wang, X., Chen, H., Tang, S., Wu, Z., & Zhu, W. (2024). Disentangled representation
  learning. *IEEE Transactions on Pattern Analysis and Machine Intelligence, 46*(12),
  9677–9696. [doi:10.1109/TPAMI.2024.3420937](https://doi.org/10.1109/TPAMI.2024.3420937)
  ([arXiv:2211.11695](https://arxiv.org/abs/2211.11695))

    A survey that gives the two standard definitions of disentanglement (the intuitive one,
    one latent variable per generative factor, and the group-theoretic one) and catalogues
    the methods and their limits. The vocabulary for the mismatch between features and
    latent dimensions.

- Liu, J., Huang, Y., Singh, R., Vert, J.-P., & Noble, W. S. (2019). Jointly embedding
  multiple single-cell omics measurements. In *19th International Workshop on Algorithms in
  Bioinformatics (WABI 2019)* (LIPIcs, Vol. 143, pp. 10:1–10:13).
  [doi:10.4230/LIPIcs.WABI.2019.10](https://doi.org/10.4230/LIPIcs.WABI.2019.10)

    A manifold-alignment method (MMD-MA) whose objective includes a distortion term that
    penalizes a mismatch between the structure of the input and of the latent space. A
    concrete form of "structure preservation" when modalities are integrated.

## 6. Multi-omic simulators and semi-synthetic benchmarks

Comparison points for the generator: how other groups parameterize cross-omic
relationships and inject effects.

- Chalise, P., Raghavan, R., & Fridley, B. L. (2016). InterSIM: Simulation tool for
  multiple integrative 'omic datasets'. *Computer Methods and Programs in Biomedicine, 128*,
  69–74. [doi:10.1016/j.cmpb.2016.02.011](https://doi.org/10.1016/j.cmpb.2016.02.011)

    The generative model `motco.simulations.generator` reimplements, with its intra- and
    inter-omic correlation structure (methylation → expression → protein). Its
    effect-injection mechanism is what the surgeries edit.

- Chung, R.-H., & Kang, C.-Y. (2019). A multi-omics data simulator for complex disease
  studies and its application to evaluate multi-omics data analysis methods for disease
  classification. *GigaScience, 8*(5), giz045.
  [doi:10.1093/gigascience/giz045](https://doi.org/10.1093/gigascience/giz045)

    OmicsSIMLA: models QTL-style links (meQTL, eQTL, methylation on expression) and their
    coupling to disease status. A more mechanistic parameterization of which feature
    changes cause which downstream changes.

- Wieder, C., Lai, R. P. J., & Ebbels, T. M. D. (2022). Single sample pathway analysis in
  metabolomics: Performance evaluation and application. *BMC Bioinformatics, 23*, 481.
  [doi:10.1186/s12859-022-05005-1](https://doi.org/10.1186/s12859-022-05005-1)

    Benchmarks pathway-scoring methods on semi-synthetic metabolomics data with controlled
    effect sizes. The methods based on clustering or dimension reduction gain precision
    only at moderate to high effects: a worked example of the relation between effect size
    and detectability.

- Li, Z., Katz, S., Saccenti, E., Fardo, D. W., Claes, P., Martins Dos Santos, V. A. P.,
  Van Steen, K., & Roshchupkin, G. V. (2024). Novel multi-omics deconfounding variational
  autoencoders can obtain meaningful disease subtyping. *Briefings in Bioinformatics,
  25*(6), bbae512. [doi:10.1093/bib/bbae512](https://doi.org/10.1093/bib/bbae512)

    Simulates linear, nonlinear and categorical confounding effects on real TCGA omics and
    follows how each reaches the latent clustering, and which ones a model can remove. A
    direct study of a feature-level perturbation's path into latent geometry.

**Real noise with a planted truth, and reporting a simulation study**

- Vaughan, L. K., Divers, J., Padilla, M. A., Redden, D. T., Tiwari, H. K., Pomp, D., &
  Allison, D. B. (2009). The use of plasmodes as a supplement to simulations: A simple
  example evaluating individual admixture estimation methodologies. *Computational
  Statistics & Data Analysis, 53*(5), 1755–1766.
  [doi:10.1016/j.csda.2008.02.032](https://doi.org/10.1016/j.csda.2008.02.032)

    Makes the case for plasmodes: real datasets in which some truth is known by
    construction, used beside simulations because a simulation's noise model is only as
    realistic as its assumptions.

- Franklin, J. M., Schneeweiss, S., Polinski, J. M., & Rassen, J. A. (2014). Plasmode
  simulation for the evaluation of pharmacoepidemiologic methods in complex healthcare
  databases. *Computational Statistics & Data Analysis, 72*, 219–226.
  [doi:10.1016/j.csda.2013.10.018](https://doi.org/10.1016/j.csda.2013.10.018)

    The usual modern form: resample real records, keep their covariance structure and plant
    a known effect. MOTCO's SEA-AD and ADNI plasmodes follow it, with within-stage-permuted
    labels as the null and edits of the stage configuration as the plant.

- Morris, T. P., White, I. R., & Crowther, M. J. (2019). Using simulation studies to
  evaluate statistical methods. *Statistics in Medicine, 38*(11), 2074–2102.
  [doi:10.1002/sim.8086](https://doi.org/10.1002/sim.8086)

    A tutorial on planning and reporting simulation studies (aims, data-generating
    mechanisms, estimands, methods, performance measures), with the Monte Carlo standard
    error of each measure. The standard the validation reports' predeclared decisions and
    bounds answer to.

## Suggested reading order

1. Chari & Pachter (2023), Johnstone & Lu (2009) and Chun & Keleş (2010): why the
   projection defeats the naive expectation, by truncation and by estimation. Trygg & Wold
   (2002) for what the components beyond K − 1 hold.
2. Adams & Collyer (2009) and Collyer et al. (2015): the definitions of the statistics the
   surgeries are meant to move.
3. Chalise et al. (2016): what the generator does to features.
4. Huttegger & Mitteroecker (2011): what an angle means once the metric is a choice.
5. Anderson & ter Braak (2003) and Anderson & Walsh (2013): what the permutation null
   assumes, and when unequal dispersion breaks it.
6. Wang et al. (2024) and Li et al. (2024): when a controlled feature change does and does
   not appear as a clean latent change.
