"""Common CLI filters for experimental replicas and saved checkpoints."""

from fnmatch import fnmatchcase
from math import isfinite
from operator import ge, gt, le, lt
from pathlib import Path
import re


REPLICA_FILTERS = ('samples', 'replicas', 'sites', 'origins', 'depth')
CHECKPOINT_FILTERS = ('checkpoint_ids', 'model_ids', 'fit_modes', 'loss_ids',
                      'run_ids', 'model_versions', 'excluded_ids', 'loss_upper')
FIT_MODES = ('single', 'split', 'multi')
SAMPLE_COMPARISON = re.compile(r'([^<>]*?)\s*(>=|<=|>|<)\s*([0-9]+)')
SAMPLE_OPERATORS = {'>=': ge, '>': gt, '<=': le, '<': lt}


def add_arguments(parser, *, checkpoints=True, fit_modes=None):
    group = parser.add_argument_group(
        'candidate filters', 'Values of one filter are ORed, different filters are ANDed. '
        'Repeat a flag or use a quoted pipe expression to supply alternatives.')
    group.add_argument('--sample', '--samples', dest='samples', action='extend', nargs='+',
                       metavar='SAMPLE', help='Sample ID, glob, or numeric comparison (e.g. "13*>=1359").')
    group.add_argument('--replica', '--replicas', dest='replicas', action='extend', nargs='+',
                       metavar='REPLICA', help='Replica number or full ID (e.g. 13514 or 1351/4).')
    group.add_argument('--site', '--location', dest='sites', action='extend', nargs='+',
                       metavar='SITE')
    group.add_argument('--origin', dest='origins', action='extend', nargs='+', metavar='ORIGIN')
    group.add_argument('--depth', nargs=2, type=float, metavar=('MIN', 'MAX'),
                       help='Inclusive sample depth interval.')
    if checkpoints:
        group.add_argument('--checkpoint', dest='checkpoint_ids', action='extend', nargs='+',
                           metavar='ID_OR_PATH', help='Checkpoint path or full/partial ID.')
        for option, destination in (('model-id', 'model_ids'), ('loss-id', 'loss_ids'),
                                    ('run-id', 'run_ids'), ('model-version', 'model_versions'),
                                    ('exclude', 'excluded_ids')):
            group.add_argument('--' + option, dest=destination, action='extend', nargs='+')
        group.add_argument('--loss-upper', type=float, metavar='LOSS')
    if checkpoints or fit_modes:
        group.add_argument('--fit-mode', dest='fit_modes', action='extend', nargs='+',
                           metavar='MODE',
                           help='Available modes: ' + ', '.join(fit_modes or FIT_MODES) + '.')
    group.add_argument('--yes', '-y', action='store_true', help='Approve the candidate list.')
    group.add_argument('--dry-run', action='store_true', help='List candidates and exit.')


def alternatives(values):
    if isinstance(values, str):
        values = (values,)
    return tuple(part.strip() for value in (values or ()) for part in str(value).split('|')
                 if part.strip())


def matches(value, patterns, *, partial=False):
    if not patterns:
        return True
    if value is None:
        return False
    value = str(value).casefold()
    return any(fnmatchcase(value, pattern.casefold())
               if any(char in pattern for char in '*?[')
               else (pattern.casefold() in value if partial else pattern.casefold() == value)
               for pattern in patterns)


def matches_sample(value, patterns, *, partial=False):
    """Match sample alternatives, optionally combining a pattern and numeric bound."""
    if not patterns:
        return True
    for pattern in patterns:
        comparison = SAMPLE_COMPARISON.fullmatch(pattern)
        if comparison is None:
            if matches(value, (pattern,), partial=partial):
                return True
            continue
        prefix, operator, bound = comparison.groups()
        sample = str(value)
        if (sample.isascii() and sample.isdecimal()
                and SAMPLE_OPERATORS[operator](int(sample), int(bound))
                and (not prefix or matches(sample, (prefix,), partial=partial))):
            return True
    return False


def sample_metadata(dataset):
    return {(str(sample.sample_name), str(replica.replica_number)):
            {field: getattr(sample, field, None) for field in ('site', 'origin', 'depth')}
            for sample in dataset.samples for replica in sample.replicas}


def record_replica(record):
    sample = str(record.get('sample', ''))
    number = record.get('replica_number')
    if number is None:
        number = str(record.get('replica', ''))
        number = number.removeprefix(sample).lstrip('/-:') if sample else number
    return sample, str(number)


def checkpoint_replicas(checkpoint):
    metadata = getattr(checkpoint, 'metadata', None) or {}
    conversion = metadata.get('unit_conversion') or {}
    if isinstance(conversion.get('replica'), dict):
        return [record_replica(conversion['replica'])]
    records = getattr(checkpoint, 'multi_replica_results', ())
    return [record_replica(record) for record in records] or [checkpoint.replica]


class Filters:
    def __init__(self, *, dataset=None, metadata=None, **criteria):
        for field in (*REPLICA_FILTERS, *CHECKPOINT_FILTERS):
            value = criteria.get(field)
            setattr(self, field, value if field in ('depth', 'loss_upper') else alternatives(value))
        if self.depth is not None and (
                not all(map(isfinite, self.depth)) or self.depth[0] > self.depth[1]):
            raise ValueError('--depth requires finite bounds with MIN <= MAX.')
        if self.loss_upper is not None and not isfinite(self.loss_upper):
            raise ValueError('--loss-upper must be finite.')
        self.fit_modes = tuple(dict.fromkeys(mode.casefold() for mode in self.fit_modes))
        if any(mode not in FIT_MODES for mode in self.fit_modes):
            raise ValueError('--fit-mode must be single, split, or multi.')
        self.metadata = metadata
        if self.metadata is None and (self.sites or self.origins or self.depth is not None):
            if dataset is None:
                from data import get_data_before_day
                dataset = get_data_before_day()
            self.metadata = sample_metadata(dataset)

    @classmethod
    def from_args(cls, args, **overrides):
        return cls(**{**vars(args), **overrides})

    @property
    def has_replica_filters(self):
        return bool(self.samples or self.replicas or self.sites or self.origins
                    or self.depth is not None)

    def matches_replica(self, sample, replica):
        sample, replica = str(sample), str(replica)
        replica_ids = (replica, sample + replica, f'{sample}/{replica}',
                       f'{sample}-{replica}', f'{sample}:{replica}')
        if not matches_sample(sample, self.samples) or not any(
                matches(value, self.replicas) for value in replica_ids):
            return False
        metadata = (self.metadata or {}).get((sample, replica), {})
        site = metadata.get('site')
        if not matches(site, self.sites, partial=True):
            return False
        # Older commands also accept historical site names as origins.
        if not (matches(metadata.get('origin'), self.origins, partial=True)
                or matches(site, self.origins, partial=True)):
            return False
        depth = metadata.get('depth')
        return self.depth is None or (
            depth is not None and self.depth[0] <= float(depth) <= self.depth[1])

    def matches_filename(self, metadata):
        """Reject known mismatches without loading canonical checkpoint JSON."""
        for field, criteria in (('model_id', self.model_ids), ('run_id', self.run_ids),
                                ('loss_id', self.loss_ids), ('fit_mode', self.fit_modes)):
            if metadata.get(field) and not matches(
                    metadata[field], criteria, partial=field != 'fit_mode'):
                return False
        if metadata.get('fit_mode') in ('single', 'split') and all(
                metadata.get(field) for field in ('sample', 'replica')):
            return self.matches_replica(metadata['sample'], metadata['replica'])
        return True

    def matches_checkpoint(self, checkpoint):
        for field, criteria in (('model_id', self.model_ids), ('run_id', self.run_ids),
                                ('loss_id', self.loss_ids), ('fit_mode', self.fit_modes)):
            if criteria and not matches(getattr(checkpoint, field), criteria,
                                        partial=field != 'fit_mode'):
                return False
        if self.model_versions:
            metadata = getattr(checkpoint, 'metadata', None) or {}
            converted = metadata.get('converted_checkpoint') or {}
            version = (converted.get('replay_model_version')
                       or (checkpoint.run_config.get('model') or {}).get('version'))
            if metadata.get('unit_conversion') and not converted:
                from converted_checkpoint import REPLAY_MODEL_VERSION
                version = REPLAY_MODEL_VERSION
            if not matches(version, self.model_versions):
                return False
        if self.excluded_ids and matches(checkpoint.id, self.excluded_ids, partial=True):
            return False
        if self.loss_upper is not None and not checkpoint.loss <= self.loss_upper:
            return False
        return not self.has_replica_filters or any(
            self.matches_replica(*pair) for pair in checkpoint_replicas(checkpoint))

    def select_replicas(self, dataset):
        return [replica for sample in dataset.samples for replica in sample.replicas
                if self.matches_replica(sample.sample_name, replica.replica_number)]

    def explicit_paths(self, root, identifiers=()):
        """Resolve path and ID arguments once, in the requested order."""
        from checkpoint_io import resolve_checkpoints

        paths = {}
        for path in resolve_checkpoints((*identifiers, *self.checkpoint_ids), root):
            paths.setdefault(path.resolve(), path)
        return list(paths.values())

    def select_checkpoints(self, root, identifiers=(), *, allow_parameters_only=False):
        """Resolve explicit IDs in input order, or discover matching files under root."""
        import checkpoint_report

        paths = self.explicit_paths(root, identifiers)
        if paths:
            checkpoints = []
            for path in paths:
                if allow_parameters_only:
                    import json
                    from checkpoint_io import checkpoint_id

                    with path.open() as handle:
                        document = json.load(handle)
                    if isinstance(document, dict) and 'run_config' not in document:
                        from types import SimpleNamespace
                        checkpoints.append(SimpleNamespace(
                            id=checkpoint_id(path) or path.name, source=path, replica=('?', '?'),
                            fit_mode=None, model_id=None, loss_id=None, run_id=None,
                            run_config={}, loss=float('inf')))
                        continue
                    checkpoints.append(checkpoint_report.checkpoint_from_document(path, document))
                else:
                    checkpoints.append(checkpoint_report.read_checkpoint(path))
        else:
            if not Path(root).is_dir():
                raise ValueError(f'Checkpoint directory does not exist: {root}')
            checkpoints = checkpoint_report.collect_all(
                root, verbose=False, filename_filter=self.matches_filename, include_json=True)
        return [checkpoint for checkpoint in checkpoints if self.matches_checkpoint(checkpoint)]


def replica_label(replica):
    return f'{replica.sample.sample_name}/{replica.replica_number}'


def checkpoint_label(checkpoint):
    pairs = checkpoint_replicas(checkpoint)
    sample, replica = pairs[0]
    identity = f'{sample}/{replica}' if len(pairs) == 1 else f'{len(pairs)} replicas'
    return f'{checkpoint.id}  {checkpoint.fit_mode or ""}  {identity}'


def confirm(candidates, args, *, label=None, kind='candidate', input_function=None):
    """Report the final work list and confirm before starting work."""
    count = len(candidates)
    candidate_type = "candidate" if kind == "candidate" else f"{kind} candidate"
    print(f"{count} {candidate_type}(s) selected")
    preview = getattr(args, 'dry_run', False)
    if label is not None and (preview or count <= 12):
        for candidate in candidates:
            print(f'  {label(candidate)}')
    if not count or preview:
        return False
    if getattr(args, 'yes', False):
        return True
    if input_function is None:
        input_function = input
    try:
        return input_function('Proceed? [y/N] ').strip().casefold() in ('y', 'yes')
    except (EOFError, KeyboardInterrupt):
        return False
