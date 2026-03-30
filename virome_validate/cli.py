"""Command-line interface for virome-validate."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import pandas as pd

from virome_validate.steps.extract import extract_from_multiple_catalogs
from virome_validate.steps.sequences import extract_sequences_from_phold_fastas
from virome_validate.steps.active_site import (
    fetch_reference_sequence,
    run_mafft_alignment,
    analyze_conservation,
    classify_family,
)


def load_family_database(db_path: Path | None = None) -> dict:
    """Load the active site database."""
    if db_path is None:
        db_path = Path(__file__).parent / "databases" / "active_sites.json"
    with open(db_path) as f:
        return json.load(f)


def cmd_active_site(args: argparse.Namespace) -> None:
    """Run active site analysis for a single family."""
    db = load_family_database(args.database)
    if args.family not in db:
        print(f"ERROR: Family '{args.family}' not in database.")
        print(f"Available families: {', '.join(db.keys())}")
        sys.exit(1)

    family = db[args.family]
    output_dir = Path(args.output)
    output_dir.mkdir(parents=True, exist_ok=True)

    # Check for required fields
    if "active_site_residues" not in family:
        print(
            f"Family '{args.family}' uses {family.get('validation_method', 'unknown')} validation, not active site analysis."
        )
        sys.exit(1)

    # Build prediction paths
    pred_paths = [(p, f"catalog_{i}") for i, p in enumerate(args.predictions)]

    # Extract CDS
    print(f"Extracting {family['name']} CDS...", flush=True)
    cds_df = extract_from_multiple_catalogs(pred_paths, family["search_terms"])
    print(f"  Found {len(cds_df)} CDS", flush=True)

    if len(cds_df) == 0:
        print("No CDS found. Check search terms.")
        sys.exit(1)

    # Filter to standard-length proteins
    cds_df["qLen_num"] = pd.to_numeric(cds_df.get("qLen", pd.Series(dtype=float)), errors="coerce")
    median_len = cds_df["qLen_num"].median()
    standard = cds_df[(cds_df["qLen_num"] > median_len * 0.5) & (cds_df["qLen_num"] < median_len * 2.0)]

    # Extract sequences
    sample_ids = standard["cds_id"].astype(str).tolist()[: args.n_sequences]
    print(f"  Extracting {len(sample_ids)} sequences...", flush=True)
    sequences = extract_sequences_from_phold_fastas(args.fasta_dirs, set(sample_ids), max_seqs=args.n_sequences)
    print(f"  Got {len(sequences)} sequences", flush=True)

    if len(sequences) < 10:
        print("Too few sequences for analysis.")
        sys.exit(1)

    # Fetch reference
    print(f"  Fetching reference {family['reference_uniprot']}...", flush=True)
    ref_seq = fetch_reference_sequence(family["reference_uniprot"])
    if ref_seq is None:
        print("Could not fetch reference sequence.")
        sys.exit(1)

    # Align
    print("  Running MAFFT alignment...", flush=True)
    aln_file = run_mafft_alignment(
        ref_seq, family["reference_uniprot"], sequences, output_dir, args.family, threads=args.threads
    )

    # Analyze
    print("  Analyzing active site conservation...", flush=True)
    results = analyze_conservation(aln_file, family["active_site_residues"])
    if results is None:
        print("Alignment analysis failed.")
        sys.exit(1)

    # Classify
    verdict = classify_family(results)

    # Print results
    print(f"\n  === {family['name']} ({len(sequences)} phage sequences) ===")
    for name, data in results.items():
        status = data["status"]
        pct = data["pct_conserved"]
        subs = (
            ", ".join(f"{aa}:{n}" for aa, n in data["top_substitutions"][:3]) if data["top_substitutions"] else "none"
        )
        ess = " [ESSENTIAL]" if data.get("essential") else ""
        print(f"    {name}: {pct:.1f}% conserved -- {status}{ess}")
        print(f"      Function: {data['function']}")
        print(f"      Top substitutions: {subs}")

    print(f"\n  VERDICT: {verdict}")

    # Save results
    results_rows = []
    for name, data in results.items():
        subs_str = ", ".join(f"{aa}:{n}" for aa, n in data["top_substitutions"]) if data["top_substitutions"] else ""
        results_rows.append(
            {
                "family": args.family,
                "residue": name,
                "position": data["position"],
                "wildtype": data["wildtype"],
                "function": data["function"],
                "essential": data.get("essential", False),
                "conserved": data["conserved"],
                "n_phage": data["n_phage"],
                "pct_conserved": data["pct_conserved"],
                "status": data["status"],
                "top_substitutions": subs_str,
            }
        )

    results_df = pd.DataFrame(results_rows)
    results_df.to_csv(output_dir / f"{args.family}_active_site.tsv", sep="\t", index=False)

    summary = {
        "family": args.family,
        "name": family["name"],
        "category": family.get("category", "unknown"),
        "n_cds_total": len(cds_df),
        "n_sequences_aligned": len(sequences),
        "verdict": verdict,
    }
    with open(output_dir / f"{args.family}_verdict.json", "w") as f:
        json.dump(summary, f, indent=2)

    print(f"\n  Results saved to {output_dir}")


def cmd_scan(args: argparse.Namespace) -> None:
    """Scan all families in the database."""
    db = load_family_database(args.database)
    output_dir = Path(args.output)
    output_dir.mkdir(parents=True, exist_ok=True)

    results_summary = []
    for family_key, family in db.items():
        if "active_site_residues" not in family:
            print(f"\nSkipping {family['name']} (no active site residues defined)")
            continue

        print(f"\n{'=' * 60}")
        print(f"=== {family['name']} ===")

        # Run the same logic as active-site command
        scan_args = argparse.Namespace(
            family=family_key,
            predictions=args.predictions,
            fasta_dirs=args.fasta_dirs,
            output=str(output_dir / family_key),
            n_sequences=args.n_sequences,
            threads=args.threads,
            database=args.database,
        )
        try:
            cmd_active_site(scan_args)
            # Load the verdict
            verdict_file = Path(scan_args.output) / f"{family_key}_verdict.json"
            if verdict_file.exists():
                with open(verdict_file) as f:
                    results_summary.append(json.load(f))
        except SystemExit:
            print("  Skipped (insufficient data)")
            continue

    # Summary table
    if results_summary:
        print(f"\n{'=' * 60}")
        print("=== SCAN SUMMARY ===")
        print(f"{'=' * 60}")
        summary_df = pd.DataFrame(results_summary)
        summary_df.to_csv(output_dir / "scan_summary.tsv", sep="\t", index=False)
        print(summary_df.to_string(index=False))


def cmd_list_families(args: argparse.Namespace) -> None:
    """List available protein families."""
    db = load_family_database(args.database)
    print(f"{'Family key':<30} {'Name':<35} {'Category':<12} {'Residues':<8} {'Reference'}")
    print("-" * 100)
    for key, family in db.items():
        n_res = len(family.get("active_site_residues", []))
        ref = family.get("reference_uniprot", "N/A")
        print(f"{key:<30} {family['name']:<35} {family.get('category', 'N/A'):<12} {n_res:<8} {ref}")


def main() -> None:
    parser = argparse.ArgumentParser(
        prog="virome-validate",
        description="Active site validation for structure-based virome annotation",
    )
    subparsers = parser.add_subparsers(dest="command", required=True)

    # active-site command
    p_active = subparsers.add_parser("active-site", help="Validate a single protein family")
    p_active.add_argument("--predictions", nargs="+", required=True, help="phold prediction TSV file(s)")
    p_active.add_argument("--fasta-dirs", nargs="+", required=True, help="phold FASTA output directories")
    p_active.add_argument("--family", required=True, help="Protein family key (use 'list' command to see options)")
    p_active.add_argument("--output", required=True, help="Output directory")
    p_active.add_argument("--n-sequences", type=int, default=500, help="Number of sequences to align (default: 500)")
    p_active.add_argument("--threads", type=int, default=8, help="MAFFT threads (default: 8)")
    p_active.add_argument("--database", default=None, help="Path to active sites JSON database")
    p_active.set_defaults(func=cmd_active_site)

    # scan command
    p_scan = subparsers.add_parser("scan", help="Validate all protein families")
    p_scan.add_argument("--predictions", nargs="+", required=True, help="phold prediction TSV file(s)")
    p_scan.add_argument("--fasta-dirs", nargs="+", required=True, help="phold FASTA output directories")
    p_scan.add_argument("--output", required=True, help="Output directory")
    p_scan.add_argument("--n-sequences", type=int, default=500, help="Sequences per family (default: 500)")
    p_scan.add_argument("--threads", type=int, default=8, help="MAFFT threads (default: 8)")
    p_scan.add_argument("--database", default=None, help="Path to active sites JSON database")
    p_scan.set_defaults(func=cmd_scan)

    # list command
    p_list = subparsers.add_parser("list", help="List available protein families")
    p_list.add_argument("--database", default=None, help="Path to active sites JSON database")
    p_list.set_defaults(func=cmd_list_families)

    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
