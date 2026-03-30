# virome-validate

Active site validation for structure-based virome annotation.

## The problem

Structure-based annotation tools like [phold](https://github.com/gbouras13/phold) detect phage proteins by fold similarity to known enzymes. But fold similarity does not guarantee functional conservation. In our analysis of 107,173 phage genomes from the human gut virome, **78% of structurally annotated proteins have lost the catalytic residues required for their predicted function**.

## What this tool does

`virome-validate` takes phold annotation output and checks whether phage proteins retain the active site residues of their predicted function. It ships with a database of 15 validated protein families covering AMGs, toxins, nucleases, and resistance determinants.

## Installation

```bash
pip install virome-validate
```

Requires [MAFFT](https://mafft.cbrc.jp/alignment/software/) for sequence alignment.

## Quick start

```bash
# List available protein families
virome-validate list

# Validate a single family
virome-validate active-site \
    --predictions phold_per_cds_predictions.tsv \
    --fasta-dirs phold_jobs/ \
    --family PAPS_reductase \
    --output results/paps/

# Validate all families at once
virome-validate scan \
    --predictions phold_per_cds_predictions.tsv \
    --fasta-dirs phold_jobs/ \
    --output results/full_scan/
```

## Output

Per-family TSV with conservation at each active site position:

```
family              residue  position  wildtype  pct_conserved  status   essential
PAPS_reductase      C239     239       C         1.4            LOST     True
PAPS_reductase      K236     236       K         7.0            LOST     False
...
```

Summary verdict: `FUNCTIONAL`, `PARTIAL`, or `NEOFUNCTIONALIZED`.

## Shipped families

| Family | Category | Reference | Key residue | Typical result |
|--------|----------|-----------|------------|----------------|
| PAPS reductase | AMG | E. coli CysH | Cys239 | 98.6% lost |
| Thymidylate synthase | AMG | E. coli ThyA | Cys146 | 60.2% lost |
| Ribonucleotide reductase | AMG | E. coli NrdA | Cys439 | 19.8% lost |
| dUTPase | AMG | E. coli Dut | Arg64 | 99.8% lost |
| Thioredoxin | AMG | E. coli TrxA | CGPC motif | 99% lost |
| Acyl carrier protein | AMG | E. coli AcpP | Ser36 | 97.8% lost |
| MazF | TA toxin | E. coli MazF | Glu24/Arg86 | 75% lost |
| BLIP | AMR | S. clavuligerus | Glu73/Lys74 | 100% lost |
| RNase H | Nuclease | E. coli RnhA | DEDD tetrad | 100% lost |
| + 6 more | | | | |

## Adding custom families

Create a JSON file following the format in `virome_validate/databases/active_sites.json`:

```json
{
    "my_enzyme": {
        "name": "My enzyme",
        "search_terms": ["my enzyme product name"],
        "reference_uniprot": "P12345",
        "category": "AMG",
        "active_site_residues": [
            {"position": 100, "wildtype": "C", "function": "catalytic", "essential": true}
        ]
    }
}
```

Then run with `--database my_families.json`.

## Citation

If you use virome-validate, please cite:

> Handley SA. Pervasive neofunctionalization of structurally annotated proteins in the human gut virome. *Nature* (2026). [in preparation]

## License

MIT
