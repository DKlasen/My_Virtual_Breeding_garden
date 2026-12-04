# Date: 27.03.2026
# Author: Daniel Klasen
#SAMPLES = ["Blood_PCR1", "Blood_PCR2", "Cheek_PCR1", "Cheek_PCR2"]
SAMPLES, = glob_wildcards("raw_data/{sequence}_1.fastq")
print(f"Gefundene Samples: {SAMPLES}") # Auskommentieren beim erstellen des dag Graphen
REF_NAME ="GCA_000001735.1"
print(f"Reference Genom is {REF_NAME}")
trimm_param_window="4"
trimm_param_phred="20",
trimm_param_minlen="20"

rule all:
    input:
        # Der finale Variant Call
        "variant_call_freebayes/raw_variants.vcf",
        # SNP-Distanz- und Qualitätsanalyse
        "Plots_and_Tables/VCF_SNP_Distance_&_Quality_Analysis_analysis.csv",
        "Plots_and_Tables/VCF_SNP_Distance_&_Quality_Analysis_summary_plot.png",
        "Plots_and_Tables/VCF_SNP_Distance_&_Quality_Analysis_grid_plots.png",
        # Der Qualitätsbericht
        "MultiQC/multiqc_report_pp_qualimap.html",
        "MultiQC/multiqc_report.html",
        "MultiQC/multiqc_report_qualimap.html",
        "MultiQC/multiqc_trimmed_report.html",
        #"MultiQC/multiqc_report_qualimap.html",
        #"Ref_genom/{REF_NAME}.fasta.fai",
        # Die Indizes für die BAMs (wichtig für Viewer wie IGV)
        expand("Alignment/{sequence}_dup.bam.bai", sequence=SAMPLES)

# Generate FastQC-Reports for raw data
rule fastqc:
    input:
        r1="raw_data/{sample}_1.fastq",
        r2="raw_data/{sample}_2.fastq"
    output:
        zip1="FastQC/{sample}_1_fastqc.zip",
        html1="FastQC/{sample}_1_fastqc.html",
        zip2="FastQC/{sample}_2_fastqc.zip",
        html2="FastQC/{sample}_2_fastqc.html"
    params:
        qc="FastQC/"
    log:
        "logs/{sample}_fastqc_raw.log"
    conda:
        "envs/FastQC.yaml"
    shell:
        """
        fastqc {input.r1} {input.r2} --outdir {params.qc} > {log} 2>&1
        """

# Summarize FastQC Results
#rule multiqc_raw:
#    input:
#        expand("FastQC/{sequence}_fastqc.zip", sequence=SAMPLES)
#    output:
#        "MultiQC/multiqc_report.html"
#    wrapper:
#        "v3.13.0/bio/multiqc"
rule multiqc_raw:
    input:
        expand("FastQC/{sample}_{read}_fastqc.zip", sample=SAMPLES, read=["1", "2"])
    output:
        "MultiQC/multiqc_report.html"
    params:
        qc="MultiQC/",
        name="multiqc_report"
    log:
        "logs/multiqc_raw.log"
    conda:
        "envs/MultiQC.yaml"
    shell:
        """
        multiqc -f {input} -o {params.qc} -n {params.name} > {log} 2>&1
        """


# Trimm based on slidingwindow 4; qulity 20; amd minlength 20
rule trimmomatic:
    input:
        r1="raw_data/{sample}_1.fastq",
        r2="raw_data/{sample}_2.fastq"
    output:
        r1_paired="Trimmed_data/{sample}_1_paired.fastq",
        r1_unpaired="Trimmed_data/{sample}_1_unpaired.fastq",
        r2_paired="Trimmed_data/{sample}_2_paired.fastq",
        r2_unpaired="Trimmed_data/{sample}_2_unpaired.fastq"
    conda:
        "envs/trimmomatic.yaml"
    params:
        window=trimm_param_window,
        phred=trimm_param_phred,
        minlen=trimm_param_minlen
    log:
        "logs/{sample}_trimmomatic.log"
    shell:
        """
        trimmomatic PE {input.r1} {input.r2} \
            {output.r1_paired} {output.r1_unpaired} \
            {output.r2_paired} {output.r2_unpaired} \
            SLIDINGWINDOW:{params.window}:{params.phred} \
            MINLEN:{params.minlen} \
            > {log} 2>&1
        """

# FastQC reports of trimmed data
rule fastqc_trimmed:
    input:
        r1_paired="Trimmed_data/{sample}_1_paired.fastq",
        r2_paired="Trimmed_data/{sample}_2_paired.fastq"
    output:
        zip1="FastQC/{sample}_1_paired_fastqc.zip",
        html1="FastQC/{sample}_1_paired_fastqc.html",
        zip2="FastQC/{sample}_2_paired_fastqc.zip",
        html2="FastQC/{sample}_2_paired_fastqc.html"
    params:
        qc="FastQC/"
    log:
        "logs/{sample}_fastqc_trimmed.log"
    conda:
        "envs/FastQC.yaml"
    shell:
        """
        fastqc {input.r1_paired} {input.r2_paired} --outdir {params.qc} > {log} 2>&1
        """

# Summarize FastQC reports of trimmed data
rule multiqc_trimmed:
    input:
        expand("FastQC/{sample}_{read}_paired_fastqc.zip", sample=SAMPLES, read=["1", "2"])
    output:
        "MultiQC/multiqc_trimmed_report.html"
    params:
        qc="MultiQC/",
        name="multiqc_trimmed_report"
    log:
        "logs/multiqc_trimmed.log"
    conda:
        "envs/MultiQC.yaml"
    shell:
        """
        multiqc -f {input} -o {params.qc} -n {params.name} > {log} 2>&1
        """

# Create in to Reference genom
rule bwa_index:
    input:
        "Ref_genom/{REF_NAME}.fasta"
    output:
        multiext("Ref_genom/{REF_NAME}.fasta", ".amb", ".ann", ".bwt", ".pac", ".sa")
    log:
        "logs/{REF_NAME}_bwa_index.log"
    conda:
        "envs/bwa.yaml"
    shell:
        "bwa index {input} 2> {log}"

# Mapping mit BWA
rule bwa_map:
    input:
        ref=f"Ref_genom/{REF_NAME}.fasta",
        idx=multiext(f"Ref_genom/{REF_NAME}.fasta", ".amb", ".ann", ".bwt", ".pac", ".sa"),
        r1="Trimmed_data/{sample}_1_paired.fastq",
        r2="Trimmed_data/{sample}_2_paired.fastq"
    output:
        "Alignment/{sample}.bam"
    threads: 2
    log:
        "logs/{sample}_bwa_map.log"
    conda:
        "envs/bwa.yaml"
    shell:
        """
        bwa mem -t {threads} -K 2000000 {input.ref} {input.r1} {input.r2} > {output} 2> {log}
        """

# Erst sortieren
rule samtools_sort:
    input:
        bam="Alignment/{sample}.bam"
    output:
        bam="Alignment/{sample}.sorted.bam",
        bai="Alignment/{sample}.sorted.bam.bai"
    log:
        "logs/{sample}_samtools_sort.log"
    conda:
        "envs/samtools.yaml" # oder eine env mit samtools
    shell:
        """
        # Sortieren
        samtools sort {input.bam} -o {output.bam} > {log} 2>&1

        # Indexieren (Hängt die Fehlermeldungen an das bestehende Log an)
        samtools index {output.bam} >> {log} 2>&1
        """

# Dann Qualimap auf die SORTIERTE Datei anwenden
rule qualimap_raw:
    input:
        bam="Alignment/{sample}.sorted.bam",
        # Wichtig: Der Index muss hier als Input stehen, damit er da ist!
        bai="Alignment/{sample}.sorted.bam.bai"
    output:
        html="Qualimap/{sample}_stats/qualimapReport.html",
        dir=directory("Qualimap/{sample}_stats")
    log:
        "logs/{sample}_qualimap_raw.log"
    conda:
        "envs/qualimap_env.yaml"
    shell:
        """
        unset DISPLAY;
        # Lösche den Ordner, falls Snakemake ihn leer angelegt hat
        rm -rf {output.dir}

        qualimap bamqc \
            -bam {input.bam} \
            -outdir {output.dir} \
            --java-mem-size=4G \
            > {log} 2>&1
        """
rule multiqc_qualimap:
    input:
        expand("Qualimap/{sample}_stats/qualimapReport.html", sample=SAMPLES)
    output:
        "MultiQC/multiqc_report_qualimap.html"
    params:
        qc="MultiQC/",
        name="multiqc_report_qualimap"
    log:
        "logs/multiqc_qualimap_raw.log"
    conda:
        "envs/MultiQC.yaml"
    shell:
        """
        # Wir lassen MultiQC den gesamten Qualimap-Ordner scannen
        multiqc -f Qualimap/ -o {params.qc} -n {params.name} > {log} 2>&1
        """

rule samtools_filter:
    input:
        "Alignment/{sequence}.sorted.bam"
    output:
        "Alignment/{sequence}_filter.bam"
    log:
        "logs/{sequence}_samtools_filter.log"
    conda:
        "envs/samtools.yaml"
    shell:
        "samtools view -b {input} -F 4 > {output} 2> {log}"

rule picard_remove_dup:
    input:
        "Alignment/{sequence}_filter.bam"
    output:
        bam="Alignment/{sequence}_dup.bam",
        metric="Alignment/{sequence}_dup_metric.txt",
        #bai="Alignment/{sequence}_dup.bam.bai"
    log:
        "logs/{sequence}_picard_remove_dup.log"
    params:
        opt="REMOVE_DUPLICATES=true VALIDATION_STRINGENCY=SILENT CREATE_INDEX=true"
    conda:
        "envs/picard.yaml"
    shell:
        """
        picard MarkDuplicates \
            I={input} \
            O={output.bam} \
            M={output.metric} \
            {params.opt} \
            2> {log}
        """
# samtools index
rule samtools_index:
    input:
        "Alignment/{sequence}_dup.bam"
    output:
        "Alignment/{sequence}_dup.bam.bai"
    log:
        "logs/{sequence}_samtools_index.log"
    conda:
        "envs/samtools.yaml"
    shell:
        # Samtools schreibt den Index direkt in den Pfad von {output}
        "samtools index {input} {output} 2> {log}"


rule samtools_faidx:
    input:
        f"Ref_genom/{REF_NAME}.fasta"
    output:
        f"Ref_genom/{REF_NAME}.fasta.fai"
    log:
        f"logs/{REF_NAME}_samtools_faidx.log"
    conda:
        "envs/samtools.yaml"  # Nutze dein vorhandenes samtools env
    shell:
        "samtools faidx {input}  2> {log}"

# Dann Qualimap auf die SORTIERTE Datei anwenden
# 1. Qualimap Rule anpassen
rule qualimap_pp:
    input:
        bam="Alignment/{sequence}_dup.bam",
        bai="Alignment/{sequence}_dup.bam.bai"
    output:
        outdir=directory("Qualimap/{sequence}_pp_stats"),
        report="Qualimap/{sequence}_pp_stats/qualimapReport.html"
    log:
        "logs/{sequence}_qualimap_pp.log"
    conda:
        "envs/qualimap_env.yaml"
    shell:
        """
        export JAVA_OPTS="-Djava.awt.headless=true"

        # Wir entfernen -nw, da es in dieser Version 'number of windows' bedeutet
        qualimap bamqc \
            -bam {input.bam} \
            -outdir {output.outdir} \
            --java-mem-size=4G \
            > {log} 2>&1
        """

# 2. MultiQC Rule anpassen
rule multiqc_qualimap_pp:
    input:
        # Wir brauchen diese Liste als "Trigger", damit alle Qualimap-Jobs fertig sind
        reports = expand("Qualimap/{sequence}_pp_stats/qualimapReport.html", sequence=SAMPLES)
    output:
        "MultiQC/multiqc_report_pp_qualimap.html"
    params:
        outdir="MultiQC/",
        name="multiqc_report_pp_qualimap",
        # Wir geben den Pfad zum Qualimap-Ordner an
        searchpath="Qualimap/"
    log:
        "logs/multiqc_qualimap_pp.log"
    conda:
        "envs/MultiQC.yaml"
    shell:
        # MultiQC scannt jetzt den Ordner Qualimap/ nach den Rohdaten (.txt/raw_data)
        "multiqc {params.searchpath} -o {params.outdir} -n {params.name} -f  2> {log}"



rule add_read_groups:
    input:
        bam="Alignment/{sequence}_dup.bam"
    output:
        # temp() sorgt dafür, dass die Dateien nach dem FreeBayes-Lauf wieder gelöscht werden
        bam=temp("Alignment/{sequence}_rg.bam"),
        bai=temp("Alignment/{sequence}_rg.bam.bai")
    log:
        "logs/add_rg/{sequence}.log"
    conda:
        "envs/samtools.yaml"
    shell:
        """
        samtools addreplacerg -r "@RG\tID:{wildcards.sequence}\tSM:{wildcards.sequence}\tPL:ILLUMINA" -o {output.bam} {input.bam} 2> {log}
        samtools index {output.bam} 2>> {log}
        """

rule freebayes_call:
    input:
        ref=f"Ref_genom/{REF_NAME}.fasta",
        fai=f"Ref_genom/{REF_NAME}.fasta.fai",
        bam=expand("Alignment/{sequence}_rg.bam", sequence=SAMPLES),
        index=expand("Alignment/{sequence}_rg.bam.bai", sequence=SAMPLES)
    output:
        vcf="variant_call_freebayes/raw_variants.vcf"
    log:
        "logs/freebayes_call.log"
    conda:
        "envs/freebayes.yaml"
    shell:
        "freebayes -f {input.ref} {input.bam} > {output.vcf} 2> {log}"

rule variant_call_quality:
    input:
        vcf="variant_call_freebayes/raw_variants.vcf",
    output:
        csv="Plots_and_Tables/VCF_SNP_Distance_&_Quality_Analysis_analysis.csv",
        summary="Plots_and_Tables/VCF_SNP_Distance_&_Quality_Analysis_summary_plot.png",
        grid="Plots_and_Tables/VCF_SNP_Distance_&_Quality_Analysis_grid_plots.png",
        facets="Plots_and_Tables/VCF_SNP_Distance_&_Quality_Analysis_chrom_facets.png",
    params:
        min_qual="",
        min_dp="",
        extra="--stream",
    conda:
        "envs/vcf_snp_quality.yaml"
    log:
        "logs/variant_call_quality.log"
    shell:
        """
        python Scripts/variant_call_quality.py "{input.vcf}" \
            --csv-out "{output.csv}" \
            --summary-out "{output.summary}" \
            --grid-out "{output.grid}" \
            --facets-out "{output.facets}" \
            {params.min_qual} \
            {params.min_dp} \
            {params.extra} > "{log}" 2>&1
        """

