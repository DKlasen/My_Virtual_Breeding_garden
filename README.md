# My_virtual_Breeding_garden

Snakemake-Workflow für das Variant Calling von 4 Genotypen aus dem 1001 Genomes Project als Grundlage für **My_virtual_Breeding_garden**.

## Struktur

- `MultQC/` – MultiQC-Berichte zur Qualität (vor dem Trimmen, nach dem Trimmen, nach dem Alignment sowie nach dem Filtern von Duplikaten).
- `Plots_and_Tables/` – Erstellte Dataframes und Auswertungen aus `.vcf`-Dateien.
- `Scripts/` – Snakemake-Pipelines (aktuell `variant_call.smk`).
- `envs/` – Conda-/Mamba-Environments für die Regeln der Snakemake-Pipelines.
- `Bash_comments.txt` – Befehle zum Starten und Testen einzelner Pipeline-Abschnitte.
- `Sample_List.txt` – Zuordnung von Sample-Name und Genotyp.
- `ena-file-download-selected-files-20261120-0751.sh` – Bash-Skript zum Herunterladen der FASTQ-Dateien.
- `<setup_dirs_script>.sh` – Bash-Skript zum Anlegen der Projektverzeichnisse.

# My_virtual_Breeding_garden

Snakemake workflow for variant calling of four 1001 Genomes Project genotypes as the foundation for **My_virtual_Breeding_garden**.

## Structure

- `MultQC/` – MultiQC reports covering quality before trimming, after trimming, after alignment, and after duplicate filtering.
- `Plots_and_Tables/` – Generated dataframes and summaries from `.vcf` files.
- `Scripts/` – Snakemake pipelines (currently `variant_call.smk`).
- `envs/` – Conda/Mamba environments for Snakemake pipeline rules.
- `Bash_comments.txt` – Commands for running and testing parts of the pipeline.
- `Sample_List.txt` – Mapping of sample name and genotype.
- `ena-file-download-selected-files-20261120-0751.sh` – Bash script to download FASTQ files.
- `<setup_dirs_script>.sh` – Bash script to set up project directories.
