"""Human-readable labels for structural model IDs."""


# The four-character prefix is the stable first segment of a model hash.  Keep
# this mapping here so plots and result collection label model variants alike.
# Each entry contains the variant and its model version.
MODEL_ID_TO_VARIANT = {
    'PIRL': ('A', '0.1'),   # default
    '6FY6': ('B', '0.1'),   # no thermodynamics (fitted)
    'KX3J': ('C', '0.1'),   # no Hydro (mit thermodynamics)
    'XIYF': ('old', '0.1'),
    'FA75': ('A', '0.1'),
    'EM33': ('B', '0.1'),
    '3NWE': ('B', '0.1'),   # equivalent to B
    'DXOO': ('C', '0.1'),

    # model version 0.2
    'ZCJ4': ('A', '0.2'),
    'LDHK': ('B', '0.2'),
    '6V72': ('E', '0.2'),  # carbon use efficiency constant at 0.5 for all pathways.
    'O26L': ('F', '0.2'),  # like E CUE = 0.5 for all AND all _v_max = 1.0

    # model version 0.3
    '3T3P': ('A', '0.3'),  # v_max variable
    '3CXX': ('A', '0.3'),  # v_max == 1

    # model version 0.4.2
    'UQ5A': ('A', '0.4.2'),  # v_max variable

    # model version 0.4.3
    'NO3D': ('A', '0.4.3'),
    'XHXK': ('G', '0.4.3'),  # M_* == 1, *_CUE == 0

    # model version 0.5.0
    '57H5': ('A', '0.5.0'),
}


def _variant_and_version(model_id):
    return MODEL_ID_TO_VARIANT.get(model_id.removeprefix('model-')[:4], ('?', None))


def model_variant_from_id(model_id):
    """Return the variant name used for selection, or `?` for an unmapped ID."""
    variant, _ = _variant_and_version(model_id)
    return variant


def model_variant_label(model_id, version=None, *, variant=None):
    """Format a display label using the checkpoint version when available."""
    known_variant, known_version = _variant_and_version(model_id)
    label = variant or (model_id if known_variant == '?' else known_variant)
    version = version or known_version
    if version:
        release = '.'.join((str(version).split('.') + ['0', '0'])[:3])
        return f'{label} (v{release})'
    return label
