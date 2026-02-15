# haplovar

`haplovar.sh` is an end-to-end long-read haplotyping workflow that processes barcode FASTQ files to detect and resolve mixed viral populations into haplotype-specific consensus sequences. It supports `sars-cov-2`, `flu-h1`, and `flu-h3` targets, each with target-specific references, BED intervals, mapping windows, and downstream consensus handling. It filters high-quality target-spanning reads, maps to a bundled reference genome, calls variants, identifies positions of variation, and clusters reads into haplotypes. For supported haplotypes, it runs the target-appropriate Nextflow workflow (`wf-artic` or `wf-flu`) and can optionally run phylogenetic analysis.

## Usage

```bash
./haplovar.sh --target sars-cov-2 --q 30 --trees no
./haplovar.sh --target flu-h1 --q 30 --trees yes
./haplovar.sh --target flu-h3 --q 25 --trees no
```

## Bundled References

- `refgenomes/sarscov2_wuhan.fasta`
- `refgenomes/influenzah1_ha.fasta`
- `refgenomes/influenzah3_ha.fasta`
- `refgenomes/sarscov2_spike.bed`
- `refgenomes/flu_h1_ha.bed`
- `refgenomes/flu_h3_ha.bed`

## Machine-Specific Paths To Change

`haplovar.sh` still contains several absolute local paths from the development machine. Update these before running on another system.

Hardcoded local paths currently used in the script:

- Nextflow binary: `/home/lbs/nextflow`
- Conda init/profile: `/home/lbs/exe/miniforge3/etc/profile.d/conda.sh`
- User shell init: `/home/lbs/.bashrc`
- Tool binaries:
  - `/home/lbs/exe/miniforge3/bin/NanoFilt`
  - `/home/lbs/exe/miniforge3/bin/gofasta`
  - `/home/lbs/exe/miniforge3/bin/iqtree2`
- Kraken resources:
  - `/home/lbs/transcriptomics_script/PlusPFP-8/k2_pluspfp_08gb_20230314_db`
  - `/home/lbs/transcriptomics_script/PlusPFP-8/new_taxdump_2023-03-01_db`
- SARS-CoV-2 ARTIC scheme directory fallback:
  - `/home/lbs/Documents/SARS-CoV-2`

Recommended approach:

- Replace absolute paths with tools on `PATH` where possible.
- Or define environment variables (for example `NEXTFLOW_BIN`, `CONDA_SH`, `SCHEME_DIR`) and reference those in the script.
