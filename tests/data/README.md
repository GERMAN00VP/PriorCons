# Test data

- `RSV_AD_ref.fasta`: RSV-A (A.D lineages, 72-nt G duplication) reference.
- `RSV_AD_db.aln.fasta.gz` (the `--database` of the regression): reference + 104 open-access RSV-A.D genomes from Pathoplexus (max 3 per lineage, collected up to 2024-12-31, completeness >= 0.95), aligned with `mafft --6merpair --keeplength --addfragments`. `RSV_AD_db.metadata.tsv` lists accessions and authors, `RSV_AD_db.provenance.json` the query and LAPIS data version. Pathoplexus open data, see https://pathoplexus.org/about/terms-of-use/open-data
- `sim_truth.fasta`: one open-access RSV-A.D genome collected in 2025, not in the database.
- `sim1.aln.fasta`: reference, trusted (truth with masked blocks: 5' end, 2000-2400, 6500-6900, 9000-9250, last 180 nt) and candidate (truth with 9150-9250 masked), aligned with `mafft --localpair --maxiterate 1000`.
- `sim2.aln.fasta`: same trusted; candidate carries 4 substitutions inside 6600-6700.
