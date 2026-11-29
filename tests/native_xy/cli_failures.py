"""Expected native CLI failures; assertions are independent of implementation text."""
from dataclasses import dataclass


@dataclass(frozen=True)
class CliFailure:
    name: str
    argv_delta: tuple[str, ...]
    expected_error: str


CLI_FAILURES: tuple[CliFailure, ...] = (
    CliFailure('explicit_false_is_rejected', ('--ypar-masked=false',), 'invalid'),
    CliFailure('masked_requires_par_dir', ('--child-sex', 'male', '--ypar-masked'), 'par'),
    CliFailure('missing_par_resource', ('--child-sex', 'male', '--par-dir', 'missing'), 'par'),
    CliFailure('missing_bed_class', ('--child-sex', 'male', '--par-dir', 'incomplete_bed'), 'bed'),
    CliFailure('duplicate_bed_match', ('--child-sex', 'male', '--par-dir', 'duplicate_bed'), 'duplicate'),
    CliFailure('overlapping_bed', ('--child-sex', 'male', '--par-dir', 'overlap_bed'), 'overlap'),
    CliFailure('invalid_bed_coordinates', ('--child-sex', 'male', '--par-dir', 'invalid_bed'), 'coordinate'),
    CliFailure('ped_child_sex_conflict', ('--child-sex', 'female'), 'sex'),
    CliFailure('mixed_family_sex_ambiguity', ('--child-sex', 'male'), 'ambiguous'),
    CliFailure('incompatible_xy_header', ('--child-sex', 'male'), 'header'),
)

# Non-error semantic cases stay in oracle_cases.py: unknown excludes XY but keeps
# autosomes, absent XY resources excludes XY only, and legacy no-new-argument mode
# is a separate regression invocation. Error matching should inspect exit status and
# stderr only, never infer correctness from a missing output record.
