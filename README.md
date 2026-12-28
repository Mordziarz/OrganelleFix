# OrganelleFix

A modular Nextflow DSL2 pipeline for quality control, standardization, circular orientation, and comprehensive comparative analysis of plant **plastomes** and **mitogenomes**.

---

## Key Features

- **Unified Input Standardization (`PREPARE_GENOME`)**: Accepts annotated GenBank (`.gb`/`.gbk`) files or `FASTA + 6-column BED` pairs—and allows mixing both formats in the same run. Automatically standardizes contig IDs, rRNA nomenclature (`16S`/`23S`/`4.5S`/`5S`/`18S`/`26S`, `rnl`/`rns`, `rrs`/`rrl`/`rrf` → `rrn*`), tRNA anticodon notation (`trnX-NNN` in RNA alphabet, reading GenBank `/anticodon`, `/product`, and `/note` qualifiers), official gene synonyms (`ycf3`→`pafI`, `ycf4`→`pafII`, `psbN`→`pbf1`, `clpP1`→`clpP`, `lhbA`→`psbZ`, `cytb`→`cob`, `orfX`→`mttB`, `rps12_3end/5end`→`rps12`), and exon/intron hierarchy.
- **Circular Genome Orientation (`ORIENT_GENOME`)**: Optional, organelle-specific circular rotation and reverse-complementation relative to a chosen reference (`--orient_ref_plastome`, `--orient_ref_mitogenome`), automatically recalculating BED coordinates and strands.
- **Sequence-Based Gene & Intron Reconciliation (`GENE_CONTENT`)**: Performs 3-stage BLASTN reconciliation across samples to resolve bare tRNA names (`trnG`, `trnI`, `trnL`, `trnV` → `trnX-NNN`), match orphan/synonym CDS & rRNA loci, and recover unannotated introns in unsplit single-block BED spans, logging every action in `*_gene_reconciliation.tsv`.
- **13 Selectable Analytical Modules**:
  1. `qc` — Automated genome and CDS quality control (`OK` / `INFO` / `WARNING` / `ERROR` / `ABSENT` CDS statuses and curation report)
  2. `map` — Publication-ready circular genome maps (`circlize`) per genome
  3. `ir` — Plastome quadripartite structure (`LSC`/`IRb`/`SSC`/`IRa`) and `JLB`/`JSB`/`JSA`/`JLA` boundary schematics
  4. `gene_content` — Pan-organelle gene copy-number and intron-count matrices, sequence reconciliation log, and heatmaps
  5. `synteny` — Pairwise BLASTN collinearity ribbon plots and dotplots
  6. `rscu` — Relative Synonymous Codon Usage (`RSCUcaller`)
  7. `codon_bias` — Mutational pressure vs. selection (ENC-plot, Neutrality plot, PR2-bias, ENC ratio)
  8. `ssr` — Microsatellite (SSR) mining + automatic plastome IR-region counts & density (SSRs/kb)
  9. `repeats` — Dispersed repeat detection (Forward, Reverse, Complement, Palindromic) with vectorized low-complexity/SSR filtering + plastome IR region-pair distribution
  10. `pi` — Per-gene nucleotide diversity ($\pi$, $S$, PIS, $\theta_W$) with intra-gene sliding windows
  11. `kaks` — Pairwise $K_a/K_s$ selection analysis by gene and functional category
  12. `phylogeny` — Codon-aware concatenated CDS maximum-likelihood phylogenetics (MAFFT + IQ-TREE) with NEXUS gene partitions
  13. `transgenomes` — Intracellular DNA transfer detection between mitogenome and plastome (`transgenomes`)
- **Group-Level Statistics (`comparison_group`)**: Automatically runs Wilcoxon rank-sum (2 groups) or Kruskal–Wallis (3+ groups) tests in `SSR`, `REPEATS`, `KAKS`, and `IR`, and stratifies visualizations in `PHYLOGENY`, `GENE_CONTENT`, and `CODON_BIAS`.
- **Reproducible & Resource-Safe Execution**: Containerized (`docker`), cgroup-aware dynamic CPU/RAM capping (50% host limit, `queueSize <= 4`), customizable plot formats (`pdf`, `png`, `svg`), and central color palettes (`assets/plot_colors.csv`).

---

## Requirements & Installation

1. **Nextflow** (`>= 24.04.4`, recommended via Conda/Mamba):
  
  ```bash
   conda create -n nf-env -c bioconda -c conda-forge nextflow=24.04.4
   conda activate nf-env
  ```

   ```bash
   export NXF_VER=24.04.4
   ```
2. **Container runtime**: Docker (default `-profile standard` / `-profile docker`). Ensure the Docker daemon is running before execution.

---

## Quick Start (Built-in Test Dataset)

Run the entire pipeline end-to-end on the bundled `test_data/` dataset (paired plastomes and mitogenomes in both GenBank and `FASTA + BED` formats):

```bash
nextflow run mordziarz/OrganelleFix -profile test,docker -r main -latest
```

---

## Input Configuration

### 1. Samples Sheet (`--samples_table`)

The CSV samples sheet controls all input genomes and supports mixing GenBank (`.gb`/`.gbk`) and `FASTA + BED` inputs within the same run. Each `(sample_id, organelle)` pair must be unique.

| Column | Required | Description |
| :--- | :---: | :--- |
| `sample_id` | Yes | Unique sample or species identifier (used in output names). To run `transgenomes`, provide both `plastome` and `mitogenome` rows with the exact same `sample_id`. |
| `organelle` | Yes | Organellar genome type: `plastome` or `mitogenome`. |
| `comparison_group` | No | Biological or taxonomic group (e.g., `Marchantia`, `Riccia`, `Brassicaceae`). Enables between-group statistical tests and faceted plots when $\ge 2$ groups are present; empty values default to `Unassigned`. |
| `fasta_path` | Conditional | Path to genome FASTA file (required in `FASTA + BED` mode; leave empty if using `gbk_path`). |
| `gbk_path` | Conditional | Path to annotated GenBank file (required in `GBK` mode; leave empty if using `FASTA + BED`). |
| `bed_path` | Conditional | Path to 6-column BED annotation file (required in `FASTA + BED` mode; leave empty if using `gbk_path`). |

#### Example `samples_table.csv`

```csv
sample_id,organelle,comparison_group,fasta_path,gbk_path,bed_path
Species_1,plastome,Group_A,,data/Species_1_plastome.gb,
Species_1,mitogenome,Group_A,,data/Species_1_mitogenome.gb,
Species_2,plastome,Group_A,,data/Species_2_plastome.gb,
Species_2,mitogenome,Group_A,,data/Species_2_mitogenome.gb,
Species_3,plastome,Group_B,/path/to/Species_3_plastome.fasta,,/path/to/Species_3_plastome.bed
Species_3,mitogenome,Group_B,/path/to/Species_3_mitogenome.fasta,,/path/to/Species_3_mitogenome.bed
```

### 2. Annotation BED Format (`bed_path`)

Provide a tab-separated **6-column BED** file (`chrom`, `start` [0-based], `end` [1-based], `gene_name`, `feature_type`, `strand`). Supported feature types are `gene`, `CDS`, `tRNA`, `rRNA`, and `exon` (explicit `intron` rows are used to reconstruct exons when split exon rows are absent; non-coding placeholders such as `repeat_region` or `misc_feature` are ignored).

```tsv
genome	5000	5400	rrn26	rRNA	+
genome	35000	35400	ccmB	gene	+
genome	35000	35400	ccmB	CDS	+
genome	35500	36000	cox2	gene	+
genome	35500	36000	cox2	CDS	+
genome	122000	122300	trnS-UGA	tRNA	+
```

---

## Usage

### Full Pipeline Run

```bash
nextflow run mordziarz/OrganelleFix \
  -profile standard -r main -latest \
  --samples_table samples_table.csv \
  --orient_ref_plastome "Species_1" \
  --orient_ref_mitogenome "Species_1" \
  --ks_ka_reference_plastome "Species_1" \
  --ks_ka_reference_mitogenome "Species_1" \
  --outgroup_plastome "Species_1" \
  --outgroup_mitogenome "Species_1"
```

### Run Selected Modules Only

```bash
# Quality control only
nextflow run mordziarz/OrganelleFix -profile standard --samples_table samples_table.csv --qc_only

# Subset of modules (comma-separated)
nextflow run mordziarz/OrganelleFix \
  -profile standard -resume \
  --samples_table samples_table.csv \
  --modules qc,map,ir,synteny,codon_bias,gene_content \
  --plot_format png --plot_dpi 300
```

---

## Pipeline Parameters

### Core & Execution

| Parameter | Default | Description |
| :--- | :--- | :--- |
| `--samples_table` | `null` *(required)* | Path to input CSV samples sheet. |
| `--outdir` | `results` | Output directory path. |
| `--modules` | `all` | Modules to run: `all` or comma-separated list from `qc,rscu,codon_bias,transgenomes,ssr,repeats,kaks,pi,ir,map,synteny,gene_content,phylogeny`. |
| `--qc_only` | `false` | Shortcut to run only `PREPARE_GENOME` and `GENOME_QC`/`QC_SUMMARY`. |
| `--max_cpus` | `null` | Optional upper cap on CPUs per process. |
| `--max_memory_gb` | `null` | Optional upper cap on memory (GB) per process. |

### Circular Orientation (`ORIENT_GENOME`)

| Parameter | Default | Description |
| :--- | :--- | :--- |
| `--orient_ref_plastome` | `null` | Reference for circular plastome orientation (`sample_id` from `samples_table` or external FASTA path; `null` disables rotation). |
| `--orient_ref_mitogenome` | `null` | Reference for circular mitogenome orientation (`sample_id` from `samples_table` or external FASTA path; `null` disables rotation). |
| `--orient_anchor_len` | `5000` | Prefix length (bp) of the reference used as the primary origin anchor. |
| `--orient_min_identity` | `70.0` | Minimum BLASTN identity (%) for anchor matching. |
| `--orient_min_hit_len` | `300` | Minimum BLASTN alignment length (bp) for anchor matching. |

### Quality Control (`qc`) & Genome Maps (`map`)

| Parameter | Default | Description |
| :--- | :--- | :--- |
| `--qc_plastome_code` | `11` | NCBI genetic code table for plastome CDS validation and codon analyses. |
| `--qc_mitogenome_code` | `1` | NCBI genetic code table for plant mitogenome CDS validation and codon analyses. |
| `--qc_length_dev_pct` | `20` | Maximum allowed CDS length deviation (%) before flagging. |
| `--qc_max_n_pct` | `1.0` | Maximum allowed ambiguous base (`N`) percentage. |
| `--qc_min_plastome_bp` / `--qc_max_plastome_bp` | `80000` / `250000` | Expected plastome length range (bp). |
| `--qc_min_mitogenome_bp` | `100000` | Expected minimum plant mitogenome length (bp). |
| `--map_gc_window` | `500` | Sliding-window size (bp) for GC% and GC skew tracks on circular genome maps. |

### Plastome IR Boundaries (`ir`), Synteny (`synteny`) & Codon Usage (`rscu`, `codon_bias`)

| Parameter | Default | Description |
| :--- | :--- | :--- |
| `--ir_min_len` | `5000` | Minimum inverted repeat arm length (bp). |
| `--ir_min_identity` | `95.0` | Minimum percent identity between IR arms. |
| `--ir_max_gap` | `500` | Maximum gap (bp) allowed when chaining split IR HSPs. |
| `--ir_junction_window` | `3000` | Window ($\pm$ bp) around `JLB`/`JSB`/`JSA`/`JLA` junctions |
| `--synteny_min_len` | `500` | Minimum syntenic BLASTN block length (bp). |
| `--synteny_min_identity` | `80.0` | Minimum syntenic block identity (%). |
| `--synteny_evalue` | `1e-10` | BLASTN E-value threshold for synteny blocks. |
| `--rscu_heatmap_color` | `red_blue` | Color scheme passed to `RSCUcaller`. |
| `--codon_min_len` | `300` | Minimum CDS length (bp) for ENC, Neutrality, and PR2-bias calculations. |

### SSRs (`ssr`), Repeats (`repeats`) & Organellar Transfers (`transgenomes`)

| Parameter | Default | Description |
| :--- | :--- | :--- |
| `--ssr_min_mono` ... `--ssr_min_hexa` | `12, 6, 4, 3, 3, 3` | Minimum repeat unit counts for mono- to hexanucleotide SSRs. |
| `--repeat_min_len` / `--repeat_min_identity` | `30` / `90` | Minimum dispersed repeat length (bp) and percent identity. |
| `--repeat_max_gap` / `--repeat_min_spacer` | `50` / `20` | Gap chaining limit and minimum spacer between repeat copies (bp). |
| `--repeat_evalue` / `--repeat_word_size` | `0.001` / `7` | BLASTN parameters for dispersed repeat search. |
| `--trans_min_length` / `--trans_min_identity` / `--trans_evalue` | `40` / `70` / `1e-6` | Filtering thresholds for intracellular transfers in `transgenomes`. |
| `--trans_gene_buffer` / `--trans_buffer` | `20` / `20` | Coordinate buffers (bp) for gene overlap annotation in `transgenomes`. |

### Selection (`kaks`), Diversity (`pi`), Phylogeny (`phylogeny`) & Plotting

| Parameter | Default | Description |
| :--- | :--- | :--- |
| `--ks_ka_reference_plastome` / `--ks_ka_reference_mitogenome` | `null` | Reference `sample_id` for pairwise $K_a/K_s$ calculation. |
| `--kaks_min_ks` | `0.005` | Minimum $K_s$ threshold for $K_a/K_s$ plots and per-sample group statistics (prevents near-zero $K_s$ ratio inflation). |
| `--pi_min_occupancy` | `1.0` | Minimum fraction of samples sharing a gene (`0–1`) for `PI_DIVERSITY`. |
| `--pi_gene_window` / `--pi_gene_step` | `90` / `15` | Intra-gene sliding-window size and step (bp). |
| `--outgroup_plastome` / `--outgroup_mitogenome` | `null` | Outgroup `sample_id` for rooting the IQ-TREE phylogeny. |
| `--iqtree_model` / `--iqtree_bootstrap` | `MFP` / `1000` | Substitution model selection and ultrafast bootstrap replicates. |
| `--phylo_min_occupancy` | `1.0` | Minimum fraction of samples sharing a gene (`0–1`) for phylogenetic concatenation. |
| `--phylo_partitioned` | `false` | Pass `*_partitions.nex` (`-p`) to IQ-TREE for gene-partitioned phylogenetic inference. |
| `--plot_colors` | `assets/plot_colors.csv` | Custom module/category color palette CSV. |
| `--plot_format` | `pdf` | Output figure format: `pdf`, `png`, or `svg`. |
| `--plot_width` / `--plot_height` / `--plot_dpi` | `10` / `6` / `300` | Base figure dimensions (inches) and raster resolution (DPI). |

---

## Quality Control Notice

Although **OrganelleFix** includes automated genome and CDS quality checks (`results/qc/`), unified BED/GBK name standardization (`results/prepared_genomes/`), and sequence-based gene/intron reconciliation (`*_gene_reconciliation.tsv`), it is still recommended to inspect the QC summary tables and extracted CDS files before publication, especially when combining annotations from different tools (e.g., GeSeq, CPGAVAS2, PGA, Geneious) or analyzing plant mitogenomes with extensive trans-splicing and RNA editing.

---

## Output Directory Structure

```text
results/
├── codon_bias/
│   ├── plastome/                 # ENC, Neutrality, PR2-bias plots & TSVs
│   └── mitogenome/
├── gene_content/
│   ├── plastome/                 # Pan-gene copy & intron matrices, reconciliation log & heatmaps
│   └── mitogenome/
├── genome_maps/
│   ├── plastome/                 # One circular circlize map per plastome
│   └── mitogenome/               # One circular circlize map per mitogenome
├── ir_boundaries/
│   ├── per_sample/               # Per-sample IR TSVs, *_ir_junction_genes.tsv & *_ir_regions.bed
│   └── summary/                  # Structure, proportion & JLB/JSB/JSA/JLA plots + group stats
├── kaks/                         # Ka, Ks, Ka/Ks tables, plots & group stats
├── oriented_genomes/             # Present when --orient_ref_* is set (rotated FASTA, BED, reports)
├── phylogeny/                    # Supermatrix FASTA, *_partitions.nex, IQ-TREE outputs & tree plots
├── pi_diversity/
│   ├── plastome/                 # Per-gene Pi tables, overview & per_gene_sliding_windows/
│   └── mitogenome/
├── pipeline_info/                # Nextflow execution report, timeline, trace & DAG
├── prepared_genomes/             # Standardized genome FASTA, CDS FASTA & 6-col BED per sample
├── qc/                           # Per-sample & summary QC reports + plots
├── repeats/
│   ├── plastome/ir_regions/      # Plastome repeats classified by IR region pair (LSC/IR/SSC)
│   └── ...                       # Dispersed repeat tables, plots & group stats
├── rscu_results/                 # RSCUcaller tables, heatmaps & histograms
├── ssr/
│   ├── plastome/ir_regions/      # Plastome SSR counts, density (SSRs/kb) & types across LSC/IR/SSC
│   └── ...                       # SSR tables, plots & group stats
├── synteny/
│   ├── plastome/                 # Collinearity ribbon plots, pairwise dotplots & block tables
│   └── mitogenome/
└── transgenomes_results/
    └── <sample_id>/              # transfers_table.csv, transfers_plot1.*, transfers_plot2.*
```

---

## Module Overviews & Example Outputs

### 1. Quality Control (`qc`)

Validates assembly size, GC content, ambiguous base (`N`) fraction, BED coordinate validity, and CDS translation integrity (start/stop codons and absence of internal stop codons under NCBI table 11 for plastomes and table 1 for plant mitogenomes). Across multi-sample cohorts, `QC_SUMMARY` also flags ortholog length outliers and missing core genes, assigning per-gene CDS statuses (`OK`, `INFO`, `WARNING`, `ERROR`, `ABSENT`) and issue severities (`ERROR`, `WARNING`, `INFO`) in the curation report.

![qc_summary](plots/mitogenome_qc_gene_status_heatmap.png)

---

### 2. Circular Genome Maps (`map`)

Generates an individual circular map (`circlize`) for every plastome and mitogenome:
- **Outer ring**: Genes on the `+` (clockwise, outward) and `−` (counter-clockwise, inward) strands colored by functional category, distinguishing exons (filled blocks) from introns (connecting lines).
- **Middle grey ring**: Sliding-window GC content relative to the genome-wide mean (red dashed line).
- **Innermost ring**: Automatically detected `LSC`/`IRb`/`SSC`/`IRa` architecture for plastomes, or GC skew `(G−C)/(G+C)` for mitogenomes and IR-lacking plastomes.

![genome_map_plastome](plots/Riccia_subbifurca_plastome_genome_map.png)

![genome_map_mitogenome](plots/Riccia_subbifurca_mitogenome_genome_map.png)

---

### 3. Plastome IR Boundaries (`ir`)

Detects inverted repeat arms via minus-strand self-BLASTN chaining, summarizes quadripartite region lengths and proportions (`LSC`, `IRb`, `SSC`, `IRa`), annotates genes spanning or flanking the `JLB`, `JSB`, `JSA`, and `JLA` junctions, and tests region length differences across `comparison_group` levels (`plastome_ir_group_stats.tsv`).

![ir_structure](plots/plastome_ir_structure.png)

![ir_junctions](plots/plastome_ir_junctions.png)

---

### 4. Gene Content & Intron Matrices (`gene_content`)

Constructs pan-organelle gene copy-number (`*_gene_copy_matrix.tsv`) and intron-count (`*_intron_matrix.tsv`) matrices after 3-stage BLASTN sequence reconciliation (`*_gene_reconciliation.tsv`), producing a full pan-genome heatmap, a focused heatmap of variable genes, and an intron-content heatmap.

---

### 5. Synteny & Structural Rearrangements (`synteny`)

Computes pairwise BLASTN synteny blocks (best used together with `--orient_ref_plastome` and `--orient_ref_mitogenome`). To prevent redundant cross-alignments from duplicated regions (such as plastome `IRb`/`IRa`) from inflating rearrangement counts, hits undergo greedy 1-to-1 block filtering (maximum 20% arm overlap) for stacked adjacent-genome ribbon plots and summary metrics (`*_synteny_summary.tsv`), while all unfiltered BLASTN hits are retained for faceted pairwise dotplots (all-vs-all for $\le 8$ genomes; adjacent pairs for larger cohorts).

---

### 6. RSCU Analysis (`rscu`)

Computes Relative Synonymous Codon Usage across all plastome and mitogenome CDS sets using `RSCUcaller`.

| Species | Lys \| aaa | Asn \| aac | Thr \| aca | Met \| atg | Ala \| gct | ... |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **Rorippa_indica_plastome** | 1.5208 | 0.4474 | 1.2222 | 1.0000 | 1.8901 | ... |
| **Descurainia_sophia_plastome** | 1.5424 | 0.4556 | 1.2154 | 1.0000 | 1.8500 | ... |
| **Capsella_bursa_pastoris_plastome** | 1.5745 | 0.4871 | 1.2383 | 1.0000 | 1.9042 | ... |

![rscu_heatmap_plastome](plots/rscu_heatmap_plastome.png)

![rscu_histogram_Arabidopsis_thaliana_mitogenome](plots/rscu_histogram_Riccia_beyrichiana_plastome.png)

---

### 7. Codon Usage Bias: Mutation vs. Selection (`codon_bias`)

Evaluates evolutionary forces shaping codon usage on CDS $\ge$ `--codon_min_len` bp:
- **ENC-plot** (`*_enc_plot.*`): Effective Number of Codons vs. `GC3s` compared against Wright's (1990) neutral expectation curve.
- **Neutrality plot** (`*_neutrality_plot.*`): `GC12` vs. `GC3` with OLS linear regression equation, $R^2$, and $p$-value.
- **PR2-bias plot** (`*_pr2_bias_plot.*`): `A3/(A3+T3)` vs. `G3/(G3+C3)` at four-fold degenerate sites.
- **ENC-ratio distribution** (`*_enc_ratio_dist.*`): `(ENC_exp − ENC_obs) / ENC_exp` stratified by sample and `comparison_group`.

![enc_plot](plots/plastome_enc_plot.png)

![neutrality_plot](plots/plastome_neutrality_plot.png)

![pr2_bias_plot](plots/plastome_pr2_bias_plot.png)

---

### 8. SSR Analysis (`ssr`)

Detects mono- to hexanucleotide microsatellites with gene/intergenic context, performs between-group statistical tests (`*_ssr_group_stats.tsv`), and automatically summarizes plastome SSR counts, **SSR density (SSRs / kb)**, and motif types across `LSC`, `IRb`, `SSC`, and `IRa` (`results/ssr/plastome/ir_regions/`).

| ID | Class | Base | Start | End | Len | Count | SSR | Gene_Context | Species |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- | :--- | :--- |
| Arabidopsis_thaliana_mitogenome | Tetra | TTCT | 2934 | 2945 | 12 | 3 | TTCTTTCTTTCT | Intergenic (Start - rrn26) | Arabidopsis_thaliana |
| Arabidopsis_thaliana_mitogenome | Penta | CATTC | 3007 | 3021 | 15 | 3 | CATTCCATTCCATTC | Intergenic (Start - rrn26) | Arabidopsis_thaliana |
| Arabidopsis_thaliana_mitogenome | Tri | GAA | 8507 | 8521 | 15 | 5 | GAAGAAGAAGAAGAA | Intergenic (Start - rrn26) | Arabidopsis_thaliana |
| Arabidopsis_thaliana_mitogenome | Tetra | AATG | 26935 | 26946 | 12 | 3 | AATGAATGAATG | rps3 (CDS) | Arabidopsis_thaliana |

![ssr_1](plots/plastome_ssr_counts.png)

![ssr_2](plots/plastome_ssr_lengths.png)

---

### 9. Dispersed Repeat Analysis (`repeats`)

Identifies Forward, Reverse, Complement, and Palindromic repeats with genomic context, sequence-level low-complexity/SSR filtering, between-group statistical comparisons (`*_repeats_group_stats.tsv`), and plastome IR region-pair classification (`LSC-LSC`, `IR-IR`, `SSC-SSC`, `LSC-IR`, `IR-SSC`, `LSC-SSC` in `results/repeats/plastome/ir_regions/`).

| Sequence | Type | Orientation | Start1 | End1 | Start2 | End2 | Length | Identity | Mismatches | GapOpens | Gap | Evalue | BitScore | Context1 | Context2 | Species |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| Arabidopsis_thaliana_mitogenome | Forward | Direct | 5508 | 5541 | 171706 | 171739 | 34 | 91.176 | 3 | 0 | 166164 | 0.007 | 44.1 | Intergenic (Start - rrn26) | Intergenic (nad4 - atp4) | Arabidopsis_thaliana |
| Arabidopsis_thaliana_mitogenome | Forward | Direct | 7557 | 7596 | 35251 | 35287 | 40 | 92.5 | 0 | 1 | 27654 | 2.92e-05 | 52 | Intergenic (Start - rrn26) | Intergenic (ccmB - cox2) | Arabidopsis_thaliana |
| Arabidopsis_thaliana_mitogenome | Forward | Direct | 7867 | 7896 | 122376 | 122405 | 30 | 100 | 0 | 0 | 114479 | 1.2e-07 | 60 | Intergenic (Start - rrn26) | Intergenic (trnS - trnI) | Arabidopsis_thaliana |


![repeat1](plots/plastome_repeats_counts.png)

![repeat2](plots/plastome_repeats_lengths.png)

---

### 10. Per-Gene Nucleotide Diversity ($\pi$) (`pi`)

Aligns shared CDS (codon-aware alignment via MAFFT with nucleotide fallback), calculates per-gene pairwise-deletion $\pi$, complete-deletion $\pi$ (`pi_complete`), segregating sites ($S$), parsimony-informative sites (PIS), and gap-adjusted Watterson's $\theta_W$, flags divergence hotspots ($\pi > \text{mean} + 1\text{ SD}$ in `*_pi_hotspots.tsv`), and profiles intra-gene diversity via sliding windows (faceted overview + individual plot per gene in `per_gene_sliding_windows/`).

![pi_sliding_window_per_gene](plots/plastome_psab_pi_sliding_window.png)

---

### 11. Ka/Ks Selection Analysis (`kaks`)

Computes pairwise $K_a$, $K_s$, and $K_a/K_s$ across shared CDS relative to the specified reference sample, grouped by functional category and `comparison_group`.

| gene | parameter | Functional_Category | Rorippa_indica | Descurainia_sophia | Capsella_bursa_pastoris | Brassica_rapa_purpuraria | Crucihimalaya_lasiocarpa | Arabidopsis_thaliana |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| accd | Ka | Other plastid CDS | 0.00076 | 0.02385 | 0.03664 | 0.00076 | 0.02924 | 0.0348 |
| accd | Ks | Other plastid CDS | 0 | 0.04075 | 0.07885 | 0 | 0.03537 | 0.0719 |
| accd | Ka/Ks | Other plastid CDS | NA | 0.5852 | 0.4647 | NA | 0.8267 | 0.4841 |


![pA](plots/mitogenome_kaks_density.png)

![pB](plots/mitogenome_kaks_ridges.png)

![pC](plots/mitogenome_kaks_scatter.png)

![pD](plots/mitogenome_kaks_selection.png)

---

### 12. Phylogenetic Tree (`phylogeny`)

Builds codon-aware concatenated CDS supermatrices (MAFFT) with NEXUS gene partition files (`*_partitions.nex`) and infers maximum-likelihood phylogenies using IQ-TREE (`ModelFinder` and ultrafast bootstrap for $\ge 4$ taxa; ML tree without UFBoot for 3 taxa). Supports optional gene-partitioned inference (`--phylo_partitioned`), outgroup rooting, and `comparison_group` tip annotation via `ggtree`.


![tree](plots/plastome_phylogeny_tree.png)

---

### 13. Organellar DNA Transfers (`transgenomes`)

Identifies intracellular DNA transfers between paired plastomes and mitogenomes (`MT -> PT`, `PT -> MT`, or `Unidentified`) using locus-collapsed standardized annotations so GenBank and `FASTA + BED` inputs yield identical transfer tables and circular plots.

| mt_id | pt_id | perc_identity | alig_length | mt_start | mt_end | pt_start | pt_end | mt_genes | pt_genes | direction |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- | :--- | :--- |
| JF729200.1 | OP474144.1 | 96.805 | 939 | 105009 | 105941 | 109937 | 109008 | tRNA-Asn (g_len=62, ov_len=62, g_perc=100%, t_perc=6.6%) | trnN-GUU (g_len=72, ov_len=72, g_perc=100%, t_perc=7.7%); ycf1 (g_len=1029, ov_len=530, g_perc=51.5%, t_perc=56.4%) | PT -> MT |
| JF729200.1 | OP474144.1 | 97.038 | 574 | 77540 | 78108 | 56072 | 55500 | none | rbcL (g_len=1440, ov_len=572, g_perc=39.7%, t_perc=99.7%) | PT -> MT |
| JF729200.1 | OP474144.1 | 99.608 | 510 | 364676 | 365185 | 105187 | 105695 | none | rrn23 (g_len=2810, ov_len=508, g_perc=18.1%, t_perc=99.6%) | Unidentified |
| JF729200.1 | OP474144.1 | 95.257 | 506 | 334343 | 334837 | 898 | 394 | none | psbA (g_len=1062, ov_len=504, g_perc=47.5%, t_perc=99.6%) | PT -> MT |

![transfers_plot1](plots/transfers_plot1.png)

![transfers_plot2](plots/transfers_plot2.png)

---

## Citation

If you use **OrganelleFix** in your research, please cite the underlying tools and packages integrated into this pipeline:

- **Workflow:** Nextflow ([10.1038/nbt.3820](https://doi.org/10.1038/nbt.3820))
- **RSCU Analysis:** RSCUcaller ([10.1186/s12859-025-06166-5](https://doi.org/10.1186/s12859-025-06166-5))
- **Transfer Analysis:** transgenomes ([10.1007/s10265-026-01709-0](https://doi.org/10.1007/s10265-026-01709-0))
- **BLAST Wrapper for Transfers:** metablastr ([10.1007/978-1-0716-1134-0_1](https://doi.org/10.1007/978-1-0716-1134-0_1))
- **Ka/Ks Calculation:** seqinr ([10.1007/978-3-540-35306-5_10](https://doi.org/10.1007/978-3-540-35306-5_10))
- **Tree Visualization:** ggtree ([10.1111/2041-210X.12628](https://doi.org/10.1111/2041-210X.12628))
- **Sequence Manipulation (R):** Biostrings ([10.18129/B9.bioc.Biostrings](https://doi.org/10.18129/B9.bioc.Biostrings))
- **Phylogenetic Analysis:** IQ-TREE ([10.1093/molbev/msag117](https://doi.org/10.1093/molbev/msag117))
- **Multiple Sequence Alignment:** MAFFT ([10.1093/nar/gkf436](https://doi.org/10.1093/nar/gkf436))
- **Sequence Similarity (Orientation, IR, Repeats, Synteny, Reconciliation):** BLAST+ ([10.1186/1471-2105-10-421](https://doi.org/10.1186/1471-2105-10-421))
- **Effective Number of Codons (ENC):** Wright, 1990 ([10.1016/0378-1119(90)90491-9](https://doi.org/10.1016/0378-1119(90)90491-9))
- **Circular Visualization:** circlize ([10.1093/bioinformatics/btu393](https://doi.org/10.1093/bioinformatics/btu393))
- **Graphics/plots:** ggplot2 ([10.1007/978-3-319-24277-4](https://doi.org/10.1007/978-3-319-24277-4))
- **Sequence Parsing:** Biopython ([10.1093/bioinformatics/btp163](https://doi.org/10.1093/bioinformatics/btp163))

> *Note:* A dedicated scientific publication for **OrganelleFix** is currently in preparation.
