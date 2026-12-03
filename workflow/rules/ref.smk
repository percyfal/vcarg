rule picard_create_sequence_dictionary:
    """Create sequence dictionary"""
    input:
        "{prefix}.fasta",
    output:
        "{prefix}.dict",
    log:
        "logs/{prefix}.dict.log",
    benchmark:
        "benchmarks/{prefix}.dict.benchmark.txt"
    conda:
        "../envs/gatk.yaml"
    threads: 1
    shell:
        """
        picard CreateSequenceDictionary --REFERENCE {input} >{log} 2>&1
        """


rule samtools_faidx:
    """Index fasta file using samtools.faidx"""
    input:
        "{prefix}.fasta",
    output:
        "{prefix}.fasta.fai",
    log:
        "<logs>/samtools_faidx/{prefix}.fasta.fai.log",
    benchmark:
        "<benchmarks>/samtools_faidx/{prefix}.fasta.fai.benchmark.txt"
    conda:
        "../envs/bwa.yaml"
    threads: 1
    shell:
        """
        samtools faidx {input} >{log} 2>&1
        """


rule make_intervals:
    """Make intervals for variant calling"""
    output:
        bed="<ref>/intervals/{ivl}.bed",
    log:
        "<logs>/make_intervals/<ref>/intervals/{ivl}.bed.log",
    benchmark:
        "<benchmarks>/make_intervals/<ref>/intervals/{ivl}.bed.benchmark.txt"
    conda:
        "../envs/gatk.yaml"
    threads: 1
    params:
        ivl=lambda wildcards: "\n".join([repr(ivl) for ivl in intervals[wildcards.ivl]]),
    shell:
        """
        echo -e "{params.ivl}" >{output.bed}
        """


rule make_all_intervals:
    """Make all intervals file for variant calling"""
    output:
        "<ref>/intervals.bed",
    log:
        "<logs>/make_all_intervals/<ref>/intervals.bed.log",
    benchmark:
        "<benchmarks>/make_all_intervals/<ref>/intervals.bed.benchmark.txt"
    conda:
        "../envs/gatk.yaml"
    threads: 1
    params:
        ivl=lambda wildcards: "\n".join(
            [repr(x) for ivl in intervals.values() for x in ivl]
        ),
    shell:
        """
        echo -e "{params.ivl}" >{output}
        """
