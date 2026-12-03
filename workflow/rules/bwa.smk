BWA_INDEX_SUFFIX = ["amb", "ann", "bwt", "pac", "sa"]


rule bwa_index:
    """Make bwa index"""
    input:
        fasta="<ref>/{prefix}.fasta",
    output:
        index=expand("<work>/bwa_index/{{prefix}}.fasta.{sfx}", sfx=BWA_INDEX_SUFFIX),
    log:
        "logs/<work>/bwa_index/{prefix}.fasta.log",
    benchmark:
        "benchmarks/<work>/bwa_index/{prefix}.fasta.benchmark.txt"
    conda:
        "../envs/bwa.yaml"
    threads: 1
    params:
        prefix=lambda wildcards, output: os.path.splitext(output.index[0])[0],
    shell:
        """
        bwa index -p {params.prefix} {input.fasta} >{log} 2>&1
        """


rule bam_bwa_srr:
    """Map SRR data on the fly and convert to bam, without marking duplicates.

    NB: This will use the SampleAlias column to identify the sample
    (not the SRS id)."""
    input:
        srr="<work>/sra/{srrun}/{srrun}.sra",
        reference=f"<ref>/{config['reference']}",
        index=expand(
            "<work>/{ref}.{sfx}",
            ref=f"bwa_index/{config['reference']}",
            sfx=BWA_INDEX_SUFFIX,
        ),
    output:
        cram=temp("<work>/bam_bwa_srr/{samplename}/{srrun}.sort.cram"),
        crai=temp("<work>/bam_bwa_srr/{samplename}/{srrun}.sort.cram.crai"),
    log:
        "logs/<work>/bam_bwa_srr/{samplename}/{srrun}.sort.cram.log",
    benchmark:
        "benchmarks/<work>/bam_bwa_srr/{samplename}/{srrun}.sort.cram.benchmark.txt"
    priority: 50
    conda:
        "../envs/bwa.yaml"
    threads: 12
    params:
        rg=get_read_group,
        options="-M",
        regions=config.get("regions", ""),
        index=lambda wildcards, input: os.path.splitext(input.index[0])[0],
    shell:
        """
        fasterq-dump -e {threads} --skip-technical -Z --split-spot {input.srr} \
            | bwa mem {params.rg} -p -t {threads} {params.options} {params.index} - 2>{log} \
            | samtools fixmate -m - /dev/stdout \
            | samtools sort - -T {resources.tmpdir} \
            | samtools view -T {input.reference} -h -C -o {output.cram} >>{log} 2>&1
        samtools index {output.cram} >>{log} 2>&1
        if [[ "{params.regions}" != "" ]]; then
            samtools view -T {input.reference} -h -C -o {output.cram}.tmp {output.cram} {params.regions} >>{log} 2>&1
            mv -f {output.cram}.tmp {output.cram}
            samtools index {output.cram} >>{log} 2>&1
        fi
        """


rule merge_cram:
    """Merge run mappings to sample level cram"""
    input:
        cram=lambda wildcards: expand(
            "<work>/bam_bwa_srr/{{samplename}}/{srrun}.sort.cram",
            srrun=get_sample_runs(wildcards),
        ),
    output:
        cram="<work>/merge_cram/{samplename}.cram",
        crai="<work>/merge_cram/{samplename}.cram.crai",
    log:
        "<logs>/merge_cram/<work>/merge_cram/{samplename}.cram.log",
    benchmark:
        "<benchmarks>/merge_cram/<work>/merge_cram/{samplename}.cram.benchmark.txt"
    priority: 200
    conda:
        "../envs/bwa.yaml"
    threads: 1
    shell:
        """
        samtools merge {input.cram} -o {output.cram} -O CRAM --write-index >{log} 2>&1
        """


rule cram_2_bam:
    """Convert CRAM to BAM format.

    Motivation: latest samtools outputs CRAM version 3.1 which is
    currently not supported by GATK.
    """
    input:
        cram="<work>/merge_cram/{samplename}.cram",
        crai="<work>/merge_cram/{samplename}.cram.crai",
    output:
        bam=temp("<work>/cram_2_bam/{samplename}.bam"),
        csi=temp("<work>/cram_2_bam/{samplename}.bam.csi"),
    log:
        "<logs>/<work>/cram_2_bam/{samplename}.log",
    benchmark:
        "<benchmarks>/<work>/cram_2_bam/{samplename}.benchmark.txt"
    conda:
        "../envs/bwa.yaml"
    threads: 1
    shell:
        """
        samtools view {input.cram} --write-index -O BAM -o {output.bam} >{log} 2>&1
        """
