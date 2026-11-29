"""Representation-aware VBT scenarios, with hand-derived sequence expectations.

These are event-domain tests, NOT row-for-row sitewise oracle comparisons.
A tuple is (1-based POS, REF, ALT, GT); synthetic reference is A except where
reference_edits explicitly supplies bases. Samples use independent VCF records.
Native adapters must preserve phase, use the supplied reference and report domain
outcomes; changed record representation must never be aligned by POS alone.
"""
from dataclasses import dataclass

Record = tuple[int, str, str, str]


@dataclass(frozen=True)
class EventCase:
    name: str
    sex: str
    mother: tuple[Record, ...]
    father: tuple[Record, ...]
    child: tuple[Record, ...]
    expected: str
    explanation: str
    chrom: str = 'X'
    reference_edits: tuple[tuple[int, str], ...] = ()
    # Eligibility differs from event consistency: excluded records are explicit.
    excluded_child_ids: tuple[int, ...] = ()


EVENT_CASES: tuple[EventCase, ...] = (
    EventCase('male_x_mnp_vs_snvs', 'male',
              ((301, 'AA', 'CG', '0/1'),), (),
              ((301, 'A', 'C', '1'), (302, 'A', 'G', '1')),
              'consistent', 'Maternal ALT haplotype and child both spell CG.'),
    EventCase('male_x_shifted_deletion', 'male',
              ((301, 'AA', 'A', '0/1'),), (),
              ((304, 'AA', 'A', '1'),), 'consistent',
              'Deleting one A anywhere in the homopolymer gives the same sequence.'),
    EventCase('male_y_shifted_insertion', 'male', (),
              ((301, 'A', 'AA', '1'),), ((304, 'A', 'AA', '1'),),
              'consistent', 'Father and son insert one A in the same homopolymer.', chrom='Y'),
    EventCase('female_x_joint_distinct_paths_equivalent', 'female',
              ((301, 'AA', 'CG', '0|1'),),
              ((301, 'A', 'C', '1'), (302, 'A', 'G', '1')),
              ((301, 'A', 'C', '0|1'), (302, 'A', 'G', '0|1')),
              'consistent', 'Mother contributes reference AA, father contributes CG.'),
    EventCase('female_x_joint_path_reuse_forbidden', 'female',
              ((301, 'AA', 'CG', '1|1'),),
              ((301, 'A', 'C', '1'), (302, 'A', 'G', '1')),
              ((301, 'A', 'C', '0|1'), (302, 'A', 'G', '0|1')),
              'violation', 'Both parents can match only child CG; child AA has no contributor.'),
    EventCase('female_x_phase_switch_forbidden', 'female',
              ((301, 'A', 'C', '1|1'), (302, 'A', 'G', '0|0')),
              ((301, 'A', 'C', '0'), (302, 'A', 'G', '1')),
              ((301, 'A', 'C', '0|1'), (302, 'A', 'G', '0|1')),
              'violation', 'Parents spell CA and AG; phased child spells AA and CG.'),
    EventCase('female_x_phase_valid_complement', 'female',
              ((301, 'A', 'C', '1|1'), (302, 'A', 'G', '0|0')),
              ((301, 'A', 'C', '0'), (302, 'A', 'G', '1')),
              ((301, 'A', 'C', '1|0'), (302, 'A', 'G', '0|1')),
              'consistent', 'Phased child spells CA and AG, one contribution from each parent.'),
    EventCase('male_x_adjacent_records', 'male',
              ((301, 'A', 'C', '0|1'), (302, 'A', 'G', '0|1')),
              (), ((301, 'AA', 'CG', '1'),), 'consistent',
              'Adjacent maternal variants on one phase form child MNP.'),
    EventCase('male_x_overlapping_alternatives', 'male',
              ((301, 'AA', 'CG', '0|1'),), (),
              ((301, 'AA', 'CG', '1'),), 'consistent',
              'Overlapping two-base event is replayed as one ALT; not two independent SNP decisions.'),
    EventCase('male_x_nonparticipant_contig_absent', 'male',
              ((301, 'A', 'C', '0/1'),), (), ((301, 'A', 'C', '1'),),
              'consistent', 'Empty father VCF must not remove maternal X replay domain.'),
    EventCase('male_y_nonparticipant_contig_absent', 'male', (),
              ((301, 'A', 'C', '1'),), ((301, 'A', 'C', '1'),),
              'consistent', 'Empty mother VCF must not remove paternal Y replay domain.', chrom='Y'),
    EventCase('cross_boundary_event_excluded', 'male',
              ((100, 'AA', 'A', '0/1'), (201, 'A', 'C', '0/1')),
              (), ((100, 'AA', 'A', '1'), (201, 'A', 'C', '1')),
              'consistent', 'Boundary-crossing deletion excluded; separate nonPAR SNP remains consistent.',
              excluded_child_ids=(0,)),
)

EVENT_CASES += (
    EventCase('overlap_end_context', 'male',
              ((301, 'AAA', 'AA', '1/1'), (303, 'A', 'C', '1/1')), (),
              ((301, 'AAA', 'AC', '1'),), 'consistent',
              'Deletion must trim toward the beginning to preserve terminal SNP context.'),
    EventCase('overlap_begin_context', 'male',
              ((301, 'A', 'C', '1/1'), (301, 'AAA', 'AA', '1/1')), (),
              ((301, 'AAA', 'CA', '1'),), 'consistent',
              'Deletion must trim toward the end to preserve first-base SNP context.'),
    EventCase('multiallelic_selected_slot', 'male',
              ((301, 'AA', 'CC,CG', '2/2'),), (),
              ((301, 'A', 'C', '1'), (302, 'A', 'G', '1')), 'consistent',
              'Actual allele 2, not ALT[0], must form the maternal replay chromosome.'),
)

# A violation is a domain verdict, not a prescribed number of VBT violation rows.
# Adapter must record observed event counts separately; no N/E equality with SNP
# tools is asserted for different but equivalent representations.
