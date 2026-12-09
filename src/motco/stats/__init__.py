"""Statistical utilities for MOTCO.

Modules
-------
pls
    Partial Least Squares (PLS-DA) utilities.
sparse_pls
    Sparse PLS-DA: components loading on a budget of features, jointly or per block.
snf
    Similarity Network Fusion and spectral embedding.
design
    Design matrix and LS-means construction.
trajectory
    Trajectory estimation and geometric metrics.
permutation
    RRPP permutation infrastructure.
interaction
    Group × stage interaction tests: split into a linear span and its orthogonal complement, and a
    per-feature scan combined by the maximum F with step-down max-T adjusted p-values.
attribution
    Feature attribution for two-group trajectories in a shared PLS space.
corrected
    Bias-corrected trajectory estimates in the full feature space: the Gram matrix of the LS means minus
    its closed-form noise excess, with jackknife intervals. They measure and do not test.
"""

from .attribution import (  # noqa: F401
    AggregateEffect,
    AttributionConfig,
    AttributionError,
    AttributionResult,
    BootstrapSummary,
    ComponentAttribution,
    FeatureEffect,
    InterpretationMetadata,
    OrientationAttributionResult,
    PrincipalOrientationAttribution,
    TransitionAttribution,
    analyze_orientation_attribution,
    attribution_frames,
    run_orientation_attribution,
    write_attribution_outputs,
)
from .corrected import (  # noqa: F401
    CorrectedDifference,
    GramStatistics,
    LSMeanGram,
    estimate_corrected_difference,
    gram_statistics,
    ls_mean_gram,
)
from .design import build_ls_means, center_matrix, get_model_matrix  # noqa: F401
from .interaction import (  # noqa: F401
    InteractionScanBlock,
    InteractionScanResult,
    InteractionSplitPart,
    InteractionSplitResult,
    interaction_feature_scan,
    interaction_split_test,
)
from .permutation import RRPP  # noqa: F401
from .pls import calculate_vips, fit_plsda_model, fit_plsda_transform, plsda_doubleCV  # noqa: F401
from .snf import SNF, get_affinity_matrix, get_spectral  # noqa: F401
from .sparse_pls import DEFAULT_KEEP_FRACTIONS, SPARSITY_SCOPES, SparsePLSDA, SparsityDesign  # noqa: F401
from .trajectory import (  # noqa: F401
    configuration_spectra,
    configuration_spectrum,
    estimate_betas,
    estimate_difference,
    get_observed_vectors,
    pair_difference,
    principal_orientation,
)

__all__ = [
    # pls
    "plsda_doubleCV",
    "calculate_vips",
    "fit_plsda_model",
    "fit_plsda_transform",
    # sparse_pls
    "DEFAULT_KEEP_FRACTIONS",
    "SPARSITY_SCOPES",
    "SparsePLSDA",
    "SparsityDesign",
    # design
    "build_ls_means",
    "center_matrix",
    "get_model_matrix",
    # trajectory
    "configuration_spectra",
    "configuration_spectrum",
    "estimate_betas",
    "estimate_difference",
    "get_observed_vectors",
    "pair_difference",
    "principal_orientation",
    # attribution
    "AggregateEffect",
    "AttributionConfig",
    "AttributionError",
    "AttributionResult",
    "BootstrapSummary",
    "ComponentAttribution",
    "FeatureEffect",
    "InterpretationMetadata",
    "OrientationAttributionResult",
    "PrincipalOrientationAttribution",
    "TransitionAttribution",
    "analyze_orientation_attribution",
    "attribution_frames",
    "run_orientation_attribution",
    "write_attribution_outputs",
    # permutation
    "RRPP",
    # interaction
    "InteractionScanBlock",
    "InteractionScanResult",
    "InteractionSplitPart",
    "InteractionSplitResult",
    "interaction_feature_scan",
    "interaction_split_test",
    # corrected
    "CorrectedDifference",
    "GramStatistics",
    "LSMeanGram",
    "estimate_corrected_difference",
    "gram_statistics",
    "ls_mean_gram",
    # snf
    "SNF",
    "get_affinity_matrix",
    "get_spectral",
]
