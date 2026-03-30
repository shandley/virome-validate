"""Extract protein sequences from phold FASTA output files."""

from __future__ import annotations

from pathlib import Path


def extract_sequences_from_phold_fastas(
    fasta_dirs: list[str | Path],
    target_ids: set[str],
    max_seqs: int = 500,
) -> dict[str, str]:
    """Extract protein sequences matching target CDS IDs from phold FASTA chunks.

    phold FASTAs use header format: >genome_id:cds_id
    We match on the cds_id part.
    """
    sequences: dict[str, str] = {}

    for fasta_dir in fasta_dirs:
        fasta_dir = Path(fasta_dir)
        if not fasta_dir.exists():
            continue

        for chunk_dir in sorted(fasta_dir.glob("chunk_*")):
            fasta_file = chunk_dir / "phold_aa.fasta"
            if not fasta_file.exists():
                continue

            current_id: str | None = None
            current_seq: list[str] = []

            with open(fasta_file) as f:
                for line in f:
                    line = line.strip()
                    if line.startswith(">"):
                        if current_id and current_id in target_ids:
                            sequences[current_id] = "".join(current_seq)
                        header = line[1:].split()[0]
                        current_id = header.split(":", 1)[1] if ":" in header else header
                        current_seq = []
                    else:
                        current_seq.append(line)

                if current_id and current_id in target_ids:
                    sequences[current_id] = "".join(current_seq)

            if len(sequences) >= max_seqs:
                break

        if len(sequences) >= max_seqs:
            break

    return sequences
