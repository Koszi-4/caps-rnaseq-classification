# Reference data

## `gene_id_mapping.csv`

Mapping between **Entrez Gene IDs** and **HGNC gene symbols** for the genes referenced in the
analysis (reproduced from Appendix A of the thesis).

| Column | Meaning |
|--------|---------|
| `entrez_id` | NCBI Entrez Gene identifier |
| `hgnc_symbol` | Official HGNC gene symbol |

The main pipeline works with gene **symbols** (the `Symbol` column of the GEO expression matrix);
this table is provided for cross-referencing symbols back to Entrez IDs.
