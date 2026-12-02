# LR-PCR from eDNA

This repository holds the bioinformatic workflow and statistical analyses for:

> Matthews SA\*, Scott OM\*, Ip YCA, Allan EA, Kelly RP. Long-range PCR amplification and nanopore sequencing of 8-10 kb mitochondrial fragments from environmental DNA. (\*equal contribution)

The workflow assigns taxonomy to long Oxford Nanopore (ONT) reads from long-range PCR (LR-PCR) of eDNA.
It BLASTs each filtered read directly against a vertebrate mitochondrial reference database.
It then assigns each read to the lowest common ancestor (LCA) of its best hits.
There is no clustering and no consensus step.
Aquarium positive controls with a known species list set the assignment thresholds.

The same workflow also scores short MiFish 12S reads (about 170 bp), so you can compare both assays on one reference database.

## Requirements

- macOS or Linux, with bash.
- [conda](https://github.com/conda-forge/miniforge) (Miniforge recommended).
- R 4.x with dplyr, tidyr, readr, stringr, tibble, ggplot2, ggrepel, patchwork, sf and marmap (for the figures).
- About 2 GB of disk space for the reference database, plus space for your reads.
- Internet access to NCBI for the reference download.
- Optional: an NCBI API key, which makes the download faster.

`00_setup_env.sh` installs BLAST+, EDirect, seqkit, taxonkit, Python 3.11, pandas and numpy into a conda environment called `lrpcr`.
The published results used blastn 2.12.0+ (`blast_version.txt`).

## Inputs

- **Reads.** A MinKNOW `fastq_pass` folder with `barcodeNN/` subfolders, or one `.fastq` / `.fastq.gz` file per sample.
- **Reference lists.** GI lists of vertebrate 12S and COI records in `lists/`. Step 1 downloads these records from NCBI.
- **Sample tables** in `lists/`:
  - `sample_metadata.csv`: barcode, sample, station and source (field or aquarium).
  - `aquarium_species.tsv`: the aquarium species list and census.
  - `pcr_success_tableS1.csv`: gel results for all field samples.
  - `WOAC_cruise_plan.csv`: station positions for the map.
- **MiFish reads (optional).** One FASTA or FASTQ file per sample.

The raw reads are in the NCBI Sequence Read Archive, BioProject [PRJNA1542106](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1542106).

## Setup

1. Clone this repository.
2. Run `bash 00_setup_env.sh`.
3. Run `conda activate lrpcr`.
4. Open `config.sh`.
5. Set `FASTQ_DIR` to your reads folder.
6. Set `AQ_SAMPLES` to the names of your aquarium control samples.
7. Set `THREADS` to the number of CPU cores to use.
8. Optional: set `NCBI_API_KEY`.

`PROJECT_DIR` defaults to this folder, so outputs go here.

All other settings in `config.sh` match the published analysis.

## Run the LR-PCR workflow

Run each step from this folder, with the `lrpcr` environment active.

| Step | Command | What it does | Time |
|---|---|---|---|
| 1 | `bash 01_build_refdb.sh` | Downloads the listed records from NCBI and builds the BLAST database `refdb/vert_mito` with taxonomy. Re-run it to resume an interrupted download. | 1-3 h |
| 2 | `bash 02_filter_reads.sh` | Uses one copy of each read file and removes duplicate reads. Keeps reads of 7-10.5 kb with mean quality Q20 or higher. | minutes |
| 3 | `bash 03_blast_reads.sh` | BLASTs every filtered read. Skips samples that are already done. | about 6 h |
| 4 | `python3 lrpcr_assign.py` | Assigns each read to a taxon and counts reads per sample. | minutes |
| 5 | `python3 05_calibrate.py` | Tests a grid of thresholds against the aquarium species list. | minutes |
| 6 | `python3 06_reference_coverage.py` | Counts reference records for each aquarium species. | seconds |
| 7 | `Rscript 07_stats_figures.R` | Computes detection statistics and draws the heatmaps. | 1 min |
| 8 | `python3 08_read_accounting.py` | Counts reads kept and lost at each step, per sample. | seconds |

To test thresholds before the full BLAST run:

1. Run `bash 03_blast_reads.sh --aquarium --subsample 5000`.
2. Run `python3 05_calibrate.py --subsample 5000`.
3. Read `results/calibration/best_settings.txt`.
4. Pass the chosen settings to step 4, for example `python3 lrpcr_assign.py --min-q 20 --sp-id 98 --delta 0.5 --min-aln 2000`.

Other scripts:

- `count_raw_reads.sh <run folder>` counts raw reads in the MinKNOW pass and fail folders.
- `10_diagnose_detections.py` shows at which step reads from each aquarium species are lost.
- `11_bleed_sensitivity.py` re-applies the barcode-bleed filter at a range of cutoffs.
- `11_fig5_species_per_sample.R` draws the species-per-sample box plots.
- `12_fig1_sampling_map.R` draws the sampling map.
- `figS_occurrence_vs_reads.R` draws the supplementary occupancy figures.

## Assignment rules

`lrpcr_assign.py` applies these rules to each read:

1. Sum all BLAST alignments (HSPs) per read and reference.
2. Ignore references with fewer than `--min-aln` aligned bases (default 2,000).
3. Keep as candidates all references within `--delta` % identity of the best hit (default 0.5).
4. Assign the read to the deepest rank that all candidates share.
5. Cap the rank by best identity: species at 98% or higher, genus at 95%, family at 90%. Below 90%, leave the read unassigned.
6. Apply the local-species rules for *Hippoglossoides* and *Hippoglossus* described in the paper.
7. Remove a detection in a sample if it holds less than 0.5% of that species' reads in the whole dataset (barcode-bleed filter, `--bleed 0.005`).

Reads shorter than 9,200 bp count as the 8.0 kb (12S) fragment.
Longer reads count as the 9.5 kb (COI) fragment.

## Run the MiFish comparison (optional)

`config_mifish.sh` holds the MiFish settings and reads all other settings from `config.sh`.
Outputs go to `mifish/`, so they do not overwrite the LR-PCR results.

1. Set `MIFISH_DIR` and `AQ_SAMPLES` in `config_mifish.sh`.
2. Run `bash 02_prep_mifish.sh`.
3. Run `LRPCR_CONFIG=config_mifish.sh bash 03_blast_reads.sh`.
4. Optional: run `python3 05_calibrate.py --config config_mifish.sh`.
5. Run `python3 lrpcr_assign.py --config config_mifish.sh`.
6. Run `python3 09_compare_assays.py`.

The MiFish settings differ from the LR-PCR settings in four ways:

- Read length 140-220 bp, which removes bacterial 16S co-amplicons of about 250 bp.
- No quality filter for FASTA input, because FASTA has no quality scores.
- BLAST word size 28 instead of 64.
- Minimum alignment 120 bp instead of 2,000 bp.

## Run BLAST on another computer

Use `collab_blast.sh` to run step 3 on a server or cluster.

1. Run step 2 on your computer.
2. Copy `reads/*.fasta` and `refdb/` to the server.
3. On the server, run `DB=/path/to/db_prefix THREADS=32 bash collab_blast.sh fasta_folder/ blast_out/`.
4. For MiFish reads, add `WORD_SIZE=28` before the command.
5. Copy `blast_out/*.blast.tsv.gz` into an empty `blast/` folder on your computer.
6. If you used a database other than `refdb/vert_mito`, run `bash 04a_lineages_from_blast.sh`.
7. If you used a different database, re-run step 5 before step 4, because the best thresholds can change.

## Outputs

LR-PCR outputs go to `results/`. MiFish outputs go to `mifish/results/`.

| File | Contents |
|---|---|
| `read_counts.tsv` | Raw and filtered reads per sample |
| `assignment/taxon_counts.tsv` | Reads per sample, fragment and taxon |
| `assignment/species_by_sample.tsv` | Species-level reads per sample and fragment |
| `assignment/sample_summary.tsv` | Reads per sample and fragment |
| `calibration/calibration_grid.tsv` | Detections for each threshold setting |
| `calibration/identity_by_q.tsv` | Read identity to the true species, by read quality |
| `reference_coverage.tsv` | Reference records per aquarium species |
| `stats/` | Detection statistics and read accounting tables |
| `figures/` | Figures |

`logs/compute_summary.tsv` records run time and peak memory per sample.

## Notes

- Twelve of the 20 aquarium species are rockfish (*Sebastes*). Their mitogenomes are very similar, so many rockfish reads stop at genus.
- The thresholds were chosen with `refdb/vert_mito`. Re-run step 5 if you use another database.

## How to cite

Cite the paper above and the archived code:

> Matthews SA, Scott OM, Ip YCA, Allan EA, Kelly RP. LR-PCR from eDNA: code for long-range PCR nanopore eDNA analysis. Zenodo. https://doi.org/10.5281/zenodo.24734413

## Contact

Stephanie Matthews, School of Marine and Environmental Affairs, University of Washington (samatt@uw.edu).
