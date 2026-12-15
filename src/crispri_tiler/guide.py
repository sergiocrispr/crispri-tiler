"""Guide RNA enumeration and scoring for CRISPRi tiling screens.

Scoring follows GuideScan2 (Schmidt, Zhang et al., Genome Biology 2025):
- Specificity: 1 / (1 + sum(CFD(o, g))) over all off-targets
- Cutting efficiency: Rule Set 2 (Doench et al. 2016)
- Library score: min(specificity, specificity_G, 1.25 * efficiency)
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Iterator

import numpy as np

COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")

PAM_PATTERNS = {
    "NGG": re.compile(r"(?=([ACGT]{20})([ACGT]GG))", re.IGNORECASE),
    "NAG": re.compile(r"(?=([ACGT]{20})([ACGT]AG))", re.IGNORECASE),
}


@dataclass
class Guide:
    sequence: str  # 20-mer protospacer (5'→3')
    pam: str  # 3-nt PAM
    chrom: str
    start: int  # 0-based, genomic coordinate of the protospacer 5' end
    end: int  # exclusive end of PAM
    strand: str  # '+' or '-'
    gc_content: float = 0.0
    has_homopolymer: bool = False
    specificity: float | None = None
    cutting_efficiency: float | None = None
    library_score: float | None = None

    @property
    def full_sequence(self) -> str:
        return self.sequence + self.pam

    def to_bed_fields(self) -> dict:
        return {
            "chrom": self.chrom,
            "start": self.start,
            "end": self.end,
            "name": self.sequence,
            "score": int((self.library_score or 0) * 1000),
            "strand": self.strand,
        }


def reverse_complement(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]


def gc_fraction(seq: str) -> float:
    s = seq.upper()
    return (s.count("G") + s.count("C")) / len(s) if s else 0.0


def has_homopolymer(seq: str, max_run: int = 4) -> bool:
    for base in "ACGT":
        if base * (max_run + 1) in seq.upper():
            return True
    return False


def enumerate_guides(
    sequence: str,
    chrom: str,
    region_start: int,
    pam: str = "NGG",
    guide_length: int = 20,
) -> Iterator[Guide]:
    """Find all candidate guide RNAs in a sequence on both strands.

    Args:
        sequence: Genomic DNA sequence (5'→3' of the + strand).
        chrom: Chromosome name.
        region_start: 0-based genomic coordinate of the first base in `sequence`.
        pam: PAM pattern key (default "NGG").
        guide_length: Length of the protospacer (default 20).

    Yields:
        Guide objects for every PAM-adjacent protospacer found on + and − strands.
    """
    seq_upper = sequence.upper()
    pat = PAM_PATTERNS[pam]

    # + strand: 5'-[20mer][PAM]-3'  → PAM is downstream
    for m in pat.finditer(seq_upper):
        spacer = m.group(1)
        pam_seq = m.group(2)
        genomic_start = region_start + m.start()
        genomic_end = genomic_start + guide_length + len(pam_seq)
        gc = gc_fraction(spacer)
        yield Guide(
            sequence=spacer,
            pam=pam_seq,
            chrom=chrom,
            start=genomic_start,
            end=genomic_end,
            strand="+",
            gc_content=gc,
            has_homopolymer=has_homopolymer(spacer),
        )

    # − strand: reverse-complement the sequence, find PAM matches,
    # then map coordinates back to + strand
    rc_seq = reverse_complement(seq_upper)
    for m in pat.finditer(rc_seq):
        spacer_rc = m.group(1)
        pam_seq_rc = m.group(2)
        # Position in rc_seq → position on + strand
        rc_pos = m.start()
        plus_end = region_start + len(seq_upper) - rc_pos
        plus_start = plus_end - guide_length - len(pam_seq_rc)
        gc = gc_fraction(spacer_rc)
        yield Guide(
            sequence=spacer_rc,
            pam=pam_seq_rc,
            chrom=chrom,
            start=plus_start,
            end=plus_end,
            strand="-",
            gc_content=gc,
            has_homopolymer=has_homopolymer(spacer_rc),
        )


def filter_guides(
    guides: Iterator[Guide] | list[Guide],
    min_gc: float = 0.20,
    max_gc: float = 0.80,
    exclude_homopolymers: bool = True,
    min_specificity: float | None = None,
) -> list[Guide]:
    """Apply basic quality filters to candidate guides."""
    result = []
    for g in guides:
        if g.gc_content < min_gc or g.gc_content > max_gc:
            continue
        if exclude_homopolymers and g.has_homopolymer:
            continue
        if min_specificity is not None and g.specificity is not None:
            if g.specificity < min_specificity:
                continue
        result.append(g)
    return result


def tile_region(
    sequence: str,
    chrom: str,
    region_start: int,
    pam: str = "NGG",
    guide_length: int = 20,
    min_gc: float = 0.20,
    max_gc: float = 0.80,
    exclude_homopolymers: bool = True,
    step_size: int | None = None,
) -> list[Guide]:
    """Enumerate and filter guides tiling across a genomic region.

    If step_size is given, guides are downsampled so that consecutive
    guides on the same strand are at least step_size bp apart.
    """
    raw = enumerate_guides(sequence, chrom, region_start, pam, guide_length)
    filtered = filter_guides(
        raw,
        min_gc=min_gc,
        max_gc=max_gc,
        exclude_homopolymers=exclude_homopolymers,
    )

    if step_size is None:
        return sorted(filtered, key=lambda g: (g.start, g.strand))

    # Downsample: greedily pick guides spaced ≥ step_size apart per strand
    plus = sorted([g for g in filtered if g.strand == "+"], key=lambda g: g.start)
    minus = sorted([g for g in filtered if g.strand == "-"], key=lambda g: g.start)

    def spaced(guides: list[Guide], step: int) -> list[Guide]:
        kept: list[Guide] = []
        last_pos = -step
        for g in guides:
            if g.start - last_pos >= step:
                kept.append(g)
                last_pos = g.start
        return kept

    result = spaced(plus, step_size) + spaced(minus, step_size)
    return sorted(result, key=lambda g: (g.start, g.strand))
