"""Genome sequence retrieval from local FASTA or Ensembl REST API."""

from __future__ import annotations

import json
import re
import urllib.request
import urllib.error

ENSEMBL_REST = "https://rest.ensembl.org"

REGION_RE = re.compile(
    r"^(chr)?(\w+):(\d[\d,]*)-(\d[\d,]*)$", re.IGNORECASE
)


def parse_region(region: str) -> tuple[str, int, int]:
    """Parse 'chr9:100-200' or '9:100-200' into (chrom, start, end).

    Returns 0-based half-open coordinates.
    """
    m = REGION_RE.match(region.replace(",", ""))
    if not m:
        raise ValueError(
            f"Cannot parse region '{region}'. Expected format: chr9:100-200"
        )
    chrom = m.group(2)
    start = int(m.group(3))
    end = int(m.group(4))
    if start >= end:
        raise ValueError(f"Region start ({start}) must be less than end ({end})")
    chrom_label = f"chr{chrom}" if not m.group(1) else f"chr{chrom}"
    return chrom_label, start, end


def fetch_sequence_fasta(fasta_path: str, chrom: str, start: int, end: int) -> str:
    """Fetch sequence from a local indexed FASTA file (requires pyfaidx)."""
    from pyfaidx import Fasta

    fa = Fasta(fasta_path)
    # pyfaidx uses 0-based, end-exclusive when slicing
    # Try both 'chr9' and '9' naming conventions
    for name in [chrom, chrom.replace("chr", "")]:
        if name in fa:
            return str(fa[name][start:end]).upper()
    raise KeyError(
        f"Chromosome '{chrom}' not found in {fasta_path}. "
        f"Available: {list(fa.keys())[:10]}..."
    )


def fetch_sequence_ensembl(chrom: str, start: int, end: int) -> str:
    """Fetch sequence from Ensembl REST API (hg38 / GRCh38).

    Limited to regions ≤ 10 Mb by the API. For larger regions,
    use a local FASTA.
    """
    chrom_num = chrom.replace("chr", "")
    region_size = end - start
    if region_size > 10_000_000:
        raise ValueError(
            f"Region size ({region_size:,} bp) exceeds Ensembl REST limit of 10 Mb. "
            "Use a local FASTA file with --fasta."
        )

    url = (
        f"{ENSEMBL_REST}/sequence/region/human/"
        f"{chrom_num}:{start}..{end}:1"
        f"?content-type=application/json"
    )
    req = urllib.request.Request(url)
    try:
        with urllib.request.urlopen(req, timeout=120) as resp:
            data = json.loads(resp.read().decode())
            return data["seq"].upper()
    except urllib.error.HTTPError as e:
        raise RuntimeError(
            f"Ensembl API error fetching {chrom}:{start}-{end}: {e.code} {e.reason}"
        ) from e


def fetch_sequence(
    chrom: str,
    start: int,
    end: int,
    fasta_path: str | None = None,
) -> str:
    """Fetch genomic sequence, from local FASTA if provided, else Ensembl."""
    if fasta_path:
        return fetch_sequence_fasta(fasta_path, chrom, start, end)
    return fetch_sequence_ensembl(chrom, start, end)
