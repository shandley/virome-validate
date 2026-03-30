"""Active site conservation analysis via MAFFT alignment."""

from __future__ import annotations

import subprocess
from collections import Counter
from pathlib import Path
from typing import Any


def fetch_reference_sequence(uniprot_id: str) -> str | None:
    """Fetch protein sequence from UniProt REST API."""
    import urllib.request

    url = f"https://rest.uniprot.org/uniprotkb/{uniprot_id}.fasta"
    try:
        with urllib.request.urlopen(url, timeout=30) as response:
            fasta = response.read().decode()
            lines = fasta.strip().split("\n")
            return "".join(lines[1:])
    except Exception:
        return None


def run_mafft_alignment(
    ref_seq: str,
    ref_id: str,
    phage_seqs: dict[str, str],
    output_dir: Path,
    family_name: str,
    threads: int = 8,
) -> Path:
    """Align phage sequences against reference using MAFFT."""
    input_fasta = output_dir / f"{family_name}_aln_input.fasta"
    output_aln = output_dir / f"{family_name}_alignment.fasta"

    with open(input_fasta, "w") as f:
        f.write(f">{ref_id}_REFERENCE\n{ref_seq}\n")
        for seq_id, seq in phage_seqs.items():
            f.write(f">{seq_id}\n{seq}\n")

    cmd = f"mafft --auto --thread {threads} {input_fasta} > {output_aln} 2>/dev/null"
    subprocess.run(cmd, shell=True, check=True)

    return output_aln


def parse_alignment(aln_file: Path) -> dict[str, str]:
    """Parse FASTA alignment file."""
    sequences: dict[str, str] = {}
    current_id: str | None = None
    current_seq: list[str] = []

    with open(aln_file) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if current_id:
                    sequences[current_id] = "".join(current_seq)
                current_id = line[1:].split()[0]
                current_seq = []
            else:
                current_seq.append(line)
        if current_id:
            sequences[current_id] = "".join(current_seq)

    return sequences


def analyze_conservation(
    aln_file: Path,
    active_site_residues: list[dict[str, Any]],
) -> dict[str, dict[str, Any]] | None:
    """Check conservation of active site residues in alignment.

    Returns dict mapping residue name to conservation stats.
    """
    sequences = parse_alignment(aln_file)

    # Find reference sequence
    ref_key = None
    for key in sequences:
        if "REFERENCE" in key:
            ref_key = key
            break
    if ref_key is None:
        return None

    ref_aln = sequences[ref_key]

    # Map reference positions to alignment positions
    ref_pos = 0
    pos_map: dict[int, int] = {}
    for aln_pos, char in enumerate(ref_aln):
        if char != "-":
            ref_pos += 1
            pos_map[ref_pos] = aln_pos

    phage_seqs = {k: v for k, v in sequences.items() if k != ref_key}
    n_phage = len(phage_seqs)

    results: dict[str, dict[str, Any]] = {}
    for residue in active_site_residues:
        pos = residue["position"]
        wt = residue["wildtype"]
        name = f"{wt}{pos}"

        if pos not in pos_map:
            results[name] = {
                "position": pos,
                "wildtype": wt,
                "function": residue.get("function", ""),
                "essential": residue.get("essential", False),
                "conserved": 0,
                "pct_conserved": 0.0,
                "n_phage": n_phage,
                "top_substitutions": [],
                "status": "POSITION_NOT_FOUND",
            }
            continue

        aln_pos = pos_map[pos]
        substitutions: Counter[str] = Counter()
        conserved = 0

        for seq in phage_seqs.values():
            if aln_pos < len(seq):
                aa = seq[aln_pos]
                if aa == wt:
                    conserved += 1
                elif aa != "-":
                    substitutions[aa] += 1

        pct = conserved / n_phage * 100 if n_phage > 0 else 0.0
        status = "RETAINED" if pct > 50 else "LOST"

        results[name] = {
            "position": pos,
            "wildtype": wt,
            "function": residue.get("function", ""),
            "essential": residue.get("essential", False),
            "conserved": conserved,
            "pct_conserved": pct,
            "n_phage": n_phage,
            "top_substitutions": substitutions.most_common(5),
            "status": status,
        }

    return results


def classify_family(
    conservation_results: dict[str, dict[str, Any]],
    threshold: float = 50.0,
) -> str:
    """Classify a protein family based on active site conservation.

    Returns: FUNCTIONAL, NEOFUNCTIONALIZED, or PARTIAL
    """
    essential_residues = [r for r in conservation_results.values() if r.get("essential", False)]

    if not essential_residues:
        # No essential residues defined; check all
        all_conserved = all(r["pct_conserved"] > threshold for r in conservation_results.values())
        any_conserved = any(r["pct_conserved"] > threshold for r in conservation_results.values())
    else:
        all_conserved = all(r["pct_conserved"] > threshold for r in essential_residues)
        any_conserved = any(r["pct_conserved"] > threshold for r in essential_residues)

    if all_conserved:
        return "FUNCTIONAL"
    elif any_conserved:
        return "PARTIAL"
    else:
        return "NEOFUNCTIONALIZED"
