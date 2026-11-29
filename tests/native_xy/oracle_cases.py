"""Independent hand-derived native XY oracle; never imports production policy."""
from dataclasses import dataclass


@dataclass(frozen=True)
class Case:
    name: str
    chrom: str
    sex: str
    mother: str
    father: str
    child: str
    status: str = 'consistent'
    reason: str = 'pass'
    region: str = 'X_nonPAR'
    masked: bool = False
    pos: int = 201
    ref: str = 'A'
    alt: str = 'C'


# Synthetic BED: PAR [10,100), [900,1000); nonPAR [200,800).
# Expectations are literal biological counterexamples, not production-derived.
CASES: tuple[Case, ...] = (
    Case('male_x_maternal', 'X', 'male', '0/1', '.', '1'),
    Case('male_x_father_ignored', 'X', 'male', '0/1', '2', '1', alt='C,G'),
    Case('male_x_mismatch', 'X', 'male', '0/0', '1', '1', 'violation', 'mendelian_violation'),
    Case('male_y_paternal', 'Y', 'male', '.', '1', '1', region='Y_nonPAR'),
    Case('male_y_mother_ignored', 'Y', 'male', '2/2', '1', '1', region='Y_nonPAR', alt='C,G'),
    Case('male_y_mismatch', 'Y', 'male', '1/1', '0', '1', 'violation', 'mendelian_violation', 'Y_nonPAR'),
    Case('female_x_distinct_contributions', 'X', 'female', '0/1', '1', '0/1'),
    Case('female_x_cannot_reuse_alt', 'X', 'female', '1/1', '1', '0/1', 'violation', 'mendelian_violation'),
    Case('female_x_cannot_reuse_ref', 'X', 'female', '0/0', '0', '0/1', 'violation', 'mendelian_violation'),
    Case('female_x_father_contributes', 'X', 'female', '0/1', '2', '0/1', 'violation', 'mendelian_violation', alt='C,G'),
    Case('male_x_pseudo2', 'X', 'male', '0/1', '.', '1/1'),
    Case('male_y_pseudo2', 'Y', 'male', '.', '1/1', '1/1', region='Y_nonPAR'),
    Case('female_x_pseudo2_father', 'X', 'female', '0/1', '1/1', '0/1'),
    Case('male_x_required_missing', 'X', 'male', './.', '0', '1', 'not_evaluable', 'required_gt_missing'),
    Case('male_y_required_missing', 'Y', 'male', '0/0', '.', '1', 'not_evaluable', 'required_gt_missing', 'Y_nonPAR'),
    Case('female_x_required_missing', 'X', 'female', '0/1', '.', '0/1', 'not_evaluable', 'required_gt_missing'),
    Case('male_x_hetero', 'X', 'male', '0/1', '.', '0/1', 'not_evaluable', 'haploid_heterozygous'),
    Case('male_y_hetero_father', 'Y', 'male', '.', '0/1', '1', 'not_evaluable', 'haploid_heterozygous', 'Y_nonPAR'),
    Case('female_x_hetero_father', 'X', 'female', '0/1', '0/1', '0/1', 'not_evaluable', 'haploid_heterozygous'),
    Case('male_x_alt_only_father', 'X', 'male', '0/0', '1', '0', 'not_evaluable', 'all_required_reference'),
    Case('male_y_alt_only_mother', 'Y', 'male', '1/1', '0', '0', 'not_evaluable', 'all_required_reference', 'Y_nonPAR'),
    Case('male_x_wrong_maternal_ploidy', 'X', 'male', '1', '.', '1', 'not_evaluable', 'unexpected_ploidy'),
    Case('female_y_excluded', 'Y', 'female', '0/0', '1', '1', 'unsupported', 'female_y_nonpar', 'Y_nonPAR'),
    Case('unknown_x', 'X', 'unknown', '0/1', '1', '1', 'not_evaluable', 'unknown_child_sex'),
    Case('unknown_y', 'Y', 'unknown', '0/1', '1', '1', 'not_evaluable', 'unknown_child_sex', 'Y_nonPAR'),
    Case('gap', 'X', 'male', '0/1', '.', '1', 'not_evaluable', 'unclassified_region', 'unclassified', pos=151),
    Case('deletion_crosses_edge', 'X', 'male', '0/1', '0/1', '1/1', 'not_evaluable', 'boundary_crossing', 'unclassified', True, 100, 'AA', 'A'),
    Case('insertion_last_par_anchor', 'X', 'male', '0/1', '0/1', '1/1', region='X_PAR', masked=True, pos=100, alt='AC'),
) + tuple(
    Case(f'{sex}_x_par_{masked}', 'X', sex, '0/1', '0/1', '1/1',
         'consistent' if masked else 'not_evaluable',
         'pass' if masked else 'par_requires_ypar_masked', 'X_PAR', masked, 21)
    for sex in ('male', 'female') for masked in (False, True)
) + tuple(
    Case(f'{sex}_y_par_{masked}', 'Y', sex, '0/1', '0/1', '1/1',
         'not_evaluable', 'y_par_excluded', 'Y_PAR', masked, 21)
    for sex in ('male', 'female') for masked in (False, True)
)

# Separate suites: these need tool-specific event mapping or CLI error assertions.
PENDING_SUITES: dict[str, tuple[str, ...]] = {
    'cli': ('reject --ypar-masked=false', 'PED sex conflict', 'multi-family ambiguity',
            'unknown autosome continuation', 'legacy CLI regression'),
    'resources': ('gzip', 'chr aliases', 'invalid/missing/duplicate/overlap BED',
                  'masked without resources', 'fragmented PAR manifest labels',
                  'GRCh38 and CHM13 actual references without invented nonPAR'),
    'vbt_events': ('MNP versus split SNVs', 'shifted equivalent indels',
                   'overlapping and adjacent records', 'phase-constrained female X',
                   'replay boundary isolation', 'nonparticipant absent contig'),
}
