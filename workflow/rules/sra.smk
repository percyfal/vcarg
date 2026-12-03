ALL_FASTQ = expand(
    "<work>/fastq_fasterq_dump/{srrun}/{srrun}.fastq.gz",
    srrun=sampleinfo["Run"].unique(),
)


rule all_fastq:
    input:
        ALL_FASTQ,


rule sra_prefetch:
    """Prefetch sra record. Note that output name is determined by
    prefetch."""
    output:
        srrun=temp("<work>/sra/{srrun}/{srrun}.sra"),
    log:
        "logs/<work>/sra_prefetch/sra/{srrun}.log",
    benchmark:
        "benchmarks/<work>/sra_prefetch/sra/{srrun}.benchmark.txt"
    priority: 0
    params:
        outdir=subpath(subpath(output.srrun, parent=True), parent=True),
    conda:
        "../envs/sratools.yaml"
    threads: 1
    shell:
        """
        prefetch {wildcards.srrun} --output-directory {params.outdir} -p >{log} 2>&1
        """


rule fastq_fasterq_dump:
    """Dump fastq from sra file using fasterq-dump."""
    input:
        sra="<work>/sra/{srrun}/{srrun}.sra",
    output:
        fastq="<work>/fastq_fasterq_dump/{srrun}/{srrun}.fastq.gz",
    log:
        "logs/<work>/fastq_fasterq_dump/{srrun}/{srrun}.fastq.gz.log",
    benchmark:
        "benchmarks/<work>/fastq_fasterq_dump/{srrun}/{srrun}.fastq.gz.benchmark.txt"
    conda:
        "../envs/sratools.yaml"
    threads: 12
    shell:
        """
        fasterq-dump -e {threads} --skip-technical -Z --split-spot {input} | gzip >{output} 2>{log}
        """


BWA_INDEX_SUFFIX = ["amb", "ann", "bwt", "pac", "sa"]


rule bam_bwa_sra:
    """Map SRR data on the fly and convert to bam.

    NB: This will use the SampleName column to identify the sample
    (not the SRS id)."""
    input:
        srr="<work>/sra/{srrun}/{srrun}.sra",
        reference=f"<work>/ref/{config['reference']}",
        index=expand(
            "<work>/{ref}.{sfx}",
            ref=f"ref/{config['reference']}",
            sfx=BWA_INDEX_SUFFIX,
        ),
    output:
        cram="<work>/bam_bwa_sra/{samplename}/{srrun}.sort.md.cram",
        crai="<work>/bam_bwa_sra/{samplename}/{srrun}.sort.md.cram.crai",
    log:
        "logs/<work>/bam_bwa_sra/{samplename}/{srrun}.sort.md.bam.log",
    benchmark:
        "benchmarks/<work>/bam_bwa_sra/{samplename}/{srrun}.sort.md.bam.benchmark.txt"
    priority: 50
    conda:
        "../envs/bwamem.yaml"
    threads: 12
    params:
        rg=get_read_group,
        options="-M",
        regions=config.get("regions", ""),
    shell:
        """
        fasterq-dump --skip-technical -Z --split-spot {input.srr} \
            | bwa mem {params.rg} -p -t {threads} {params.options} {input.reference} - 2>>{log} \
            | samtools fixmate -m - /dev/stdout \
            | samtools sort - | samtools markdup - /dev/stdout \
            | samtools view -h -C -o {output.cram} >{log} 2>&1
        samtools index {output.cram} >>{log} 2>&1
        """
