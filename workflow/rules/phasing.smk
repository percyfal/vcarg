rule beagle_phase:
    """Phase and impute genotypes with beagle"""
    input:
        "<results>/biallelic-bqsr/{callset}.vcf.gz",
    output:
        vcf="<results>/phasing/{callset}.vcf.gz",
        csi="<results>/phasing/{callset}.vcf.gz.csi",
    log:
        "<logs>/beagle_phase/<results>/phasing/{callset}.vcf.gz.log",
    benchmark:
        "<benchmarks>/beagle_phase/<results>/phasing/{callset}.vcf.gz.benchmark.txt"
    conda:
        "../envs/phasing.yaml"
    threads: 15
    resources:
        mem_mb=60000,
    params:
        prefix=lambda wildcards, output: output[0].replace(".vcf.gz", ""),
    shell:
        """
        beagle -Xms{resources.mem_mb}m -Xmx{resources.mem_mb}m gt={input} out={params.prefix} nthreads={threads} >{log} 2>&1
        bcftools index {output.vcf}
        """


rule fastdfe_infer_aa:
    """Infer ancestral allele with FastDFE"""
    input:
        vcf="<results>/phasing/{callset}.vcf.gz",
        csi="<results>/phasing/{callset}.vcf.gz.csi",
    output:
        vcf="<results>/ancestral_allele/{callset}.vcf.gz",
        csi="<results>/ancestral_allele/{callset}.vcf.gz.csi",
    log:
        "<logs>/fastdfe_infer_aa/<results>/ancestral_allele/{callset}.vcf.gz.log",
    benchmark:
        "<benchmarks>/fastdfe_infer_aa/<results>/ancestral_allele/{callset}.vcf.gz.benchmark.txt"
    conda:
        "../envs/fastdfe.yaml"
    threads: 1
    params:
        outgroups=" ".join(
            [f"--outgroup-populations {pop}" for pop in config.get("outgroups", [])]
        ),
        random_seed=config.get("fastdfe_random_seed", 42),
        population_column=config.get("population_column", "Population"),
        sample_column=config.get("sample_column", "SampleName"),
        outgroup_populations=config.get("outgroup_populations", []),
        n_ingroups=config.get("n_ingroups", 10),
        sampleinfo=sampleinfo,
    script:
        "../scripts/fastdfe_aa.py"
