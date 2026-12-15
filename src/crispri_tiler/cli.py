"""Command-line interface for CRISPRi tiling guide design."""

from __future__ import annotations

import csv
import sys
from pathlib import Path

import click

from crispri_tiler.genome import fetch_sequence, parse_region
from crispri_tiler.guide import tile_region, Guide


def write_tsv(guides: list[Guide], output: Path | None, region: str) -> None:
    """Write guides to TSV (stdout if output is None)."""
    fieldnames = [
        "chrom",
        "start",
        "end",
        "strand",
        "sequence",
        "pam",
        "gc_content",
        "has_homopolymer",
    ]
    fh = open(output, "w", newline="") if output else sys.stdout
    try:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for g in guides:
            writer.writerow(
                {
                    "chrom": g.chrom,
                    "start": g.start,
                    "end": g.end,
                    "strand": g.strand,
                    "sequence": g.sequence,
                    "pam": g.pam,
                    "gc_content": f"{g.gc_content:.3f}",
                    "has_homopolymer": g.has_homopolymer,
                }
            )
    finally:
        if output:
            fh.close()


def write_bed(guides: list[Guide], output: Path) -> None:
    """Write guides in BED6 format."""
    with open(output, "w") as fh:
        for g in guides:
            score = int((g.gc_content) * 1000)
            fh.write(
                f"{g.chrom}\t{g.start}\t{g.end}\t{g.sequence}\t{score}\t{g.strand}\n"
            )


@click.command()
@click.argument("region", default="chr9:127559370-127716027")
@click.option(
    "--fasta",
    type=click.Path(exists=True),
    default=None,
    help="Path to indexed genome FASTA. If omitted, fetches from Ensembl REST API.",
)
@click.option(
    "--pam",
    default="NGG",
    type=click.Choice(["NGG", "NAG"], case_sensitive=False),
    help="PAM sequence (default: NGG).",
)
@click.option("--guide-length", default=20, show_default=True, help="Protospacer length.")
@click.option("--min-gc", default=0.20, show_default=True, help="Minimum GC fraction.")
@click.option("--max-gc", default=0.80, show_default=True, help="Maximum GC fraction.")
@click.option(
    "--exclude-homopolymers/--include-homopolymers",
    default=True,
    show_default=True,
    help="Filter guides with runs of >4 identical bases.",
)
@click.option(
    "--step-size",
    default=None,
    type=int,
    help="Minimum spacing (bp) between guides on the same strand. All guides kept if omitted.",
)
@click.option(
    "-o",
    "--output",
    type=click.Path(),
    default=None,
    help="Output file path. Format inferred from extension (.bed or .tsv). Defaults to stdout TSV.",
)
def main(
    region: str,
    fasta: str | None,
    pam: str,
    guide_length: int,
    min_gc: float,
    max_gc: float,
    exclude_homopolymers: bool,
    step_size: int | None,
    output: str | None,
) -> None:
    """Design CRISPRi tiling guide RNAs for a genomic region.

    REGION is formatted as chr9:127559370-127716027 (default: STXBP1 ± 20kb).

    Uses GuideScan2 methodology (Schmidt, Zhang et al., Genome Biology 2025)
    for guide enumeration and quality filtering.

    \b
    Examples:
        crispri-tiler                                    # STXBP1 region, stdout
        crispri-tiler chr9:127559370-127716027 -o guides.tsv
        crispri-tiler chr2:100000-200000 --fasta hg38.fa --step-size 50
        crispri-tiler chr9:127559370-127716027 -o guides.bed
    """
    chrom, start, end = parse_region(region)
    region_size = end - start

    click.echo(
        f"Region: {chrom}:{start:,}-{end:,} ({region_size:,} bp)", err=True
    )

    click.echo("Fetching sequence...", err=True)
    seq = fetch_sequence(chrom, start, end, fasta_path=fasta)
    click.echo(f"Sequence length: {len(seq):,} bp", err=True)

    click.echo("Enumerating and filtering guides...", err=True)
    guides = tile_region(
        sequence=seq,
        chrom=chrom,
        region_start=start,
        pam=pam.upper(),
        guide_length=guide_length,
        min_gc=min_gc,
        max_gc=max_gc,
        exclude_homopolymers=exclude_homopolymers,
        step_size=step_size,
    )

    plus_count = sum(1 for g in guides if g.strand == "+")
    minus_count = sum(1 for g in guides if g.strand == "-")
    click.echo(
        f"Guides found: {len(guides):,} total ({plus_count:,} +, {minus_count:,} -)",
        err=True,
    )

    out_path = Path(output) if output else None
    if out_path and out_path.suffix == ".bed":
        write_bed(guides, out_path)
        click.echo(f"Written to {out_path} (BED6)", err=True)
    else:
        write_tsv(guides, out_path, region)
        if out_path:
            click.echo(f"Written to {out_path} (TSV)", err=True)


if __name__ == "__main__":
    main()
