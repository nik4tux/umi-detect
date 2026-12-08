"""Published technical motifs and their roles in sequencing read structures."""

from dataclasses import dataclass
from typing import Optional


# Equal-length fragments preserve FastQC Adapter Content coverage near read ends.
FASTQC_ADAPTERS = (
    ('Illumina Universal Adapter', 'AGATCGGAAGAG'),
    ("Illumina Small RNA 3' Adapter", 'TGGAATTCTCGG'),
    ("Illumina Small RNA 5' Adapter", 'GATCGTCGGACT'),
    ('Nextera Transposase Sequence', 'CTGTCTCTTATA'),
    ('PolyA', 'AAAAAAAAAAAA'),
    ('PolyG', 'GGGGGGGGGGGG'),
)


@dataclass(frozen=True)
class ReadStructure:
    """Describe a UMI and its adjoining technical bases in sequencing orientation."""

    umi_length: int
    motifs: tuple = ()
    offset: Optional[int] = 0
    umi_before_motif: bool = False
    extra_bases: int = 0


# Offsets are zero-based. None means that the insert determines the motif position.
WENG_RNA_SEQ = ReadStructure(5, ('ATC', 'GGG', 'TCA'), 5, True, 1)
SMART_SEQ3 = ReadStructure(8, ('ATTGCGCAATG',), extra_bases=3)
QIASEQ_MIRNA = ReadStructure(12, ('AACTGTAGGCACCATCAAT',), offset=None)
QIASEQ_MIRNA_INSERT_LENGTHS = (15, 55)
QUANTSEQ_FWD = ReadStructure(6, ('TATA',), offset=6, umi_before_motif=True)
R1_PROTOCOL_LANDMARKS = (('SMART-seq3', SMART_SEQ3), ('QIAseq miRNA', QIASEQ_MIRNA))

# FastQC's adapter table uses an exact 12-base seed. The full motif is checked separately.
FASTQC_ADAPTERS += (('QIAseq miRNA common-sequence prefix', QIASEQ_MIRNA.motifs[0][:12]),)
