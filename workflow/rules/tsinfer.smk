rule make_sampleinfo_population:
    """Make sampleinfo and population files for tsinfer"""
    input:
        csv="sampleinfo.csv",
    output:
        sampleinfo="sampleinfo.tsinfer.csv",
        populations="populations.tsinfer.csv",
    log:
        "<logs>/make_sampleinfo_population/sampleinfo.tsinfer.csv.log",
    benchmark:
        "<benchmarks>/make_sampleinfo_population/sampleinfo.tsinfer.csv.benchmark.txt"
    conda:
        "../envs/textutils.yaml"
    threads: 1
    params:
        sampleinfo_columns=config.get("tsinfer", {}).get(
            "sampleinfo_columns", "Sample,Population"
        ),
        populations_columns=config.get("tsinfer", {}).get(
            "populations_columns", "Population"
        ),
        popindex=config.get("tsinfer", {})
        .get("populations_columns", "Population")
        .split(",")[0],
    shell:
        """
        csvtk cut -f {params.sampleinfo_columns} {input.csv} >{output.sampleinfo} 2>{log}
        csvtk cut -f {params.populations_columns} {input.csv} | csvtk sort -k {params.popindex} | csvtk uniq -f {params.popindex} >{output.populations} 2>>{log}
        """


rule vcf_by_chrom:
    """Subset VCF by chromosome/contig"""
    input:
        vcf="<results>/ancestral_allele/{callset}.vcf.gz",
        csi="<results>/ancestral_allele/{callset}.vcf.gz.csi",
    output:
        vcf=temp("<results>/ancestral_allele/{callset}.{chrom}.vcf.gz"),
        csi=temp("<results>/ancestral_allele/{callset}.{chrom}.vcf.gz.csi"),
    log:
        "<logs>/vcf_by_chrom/<results>/ancestral_allele/{callset}.{chrom}.vcf.gz.log",
    benchmark:
        "<benchmarks>/vcf_by_chrom/<results>/ancestral_allele/{callset}.{chrom}.vcf.gz.benchmark.txt"
    conda:
        "../envs/bcftools.yaml"
    threads: 1
    shell:
        """
        bcftools view -r {wildcards.chrom} {input.vcf} -Oz -o {output.vcf}
        bcftools index {output.vcf} -c -o {output.csi}
        """


rule vcf_to_vcz:
    """Convert VCF to VCZ format"""
    input:
        vcf="<results>/ancestral_allele/{callset}.{chrom}.vcf.gz",
        csi="<results>/ancestral_allele/{callset}.{chrom}.vcf.gz.csi",
    output:
        vcz=directory("results/vcz/{callset}.{chrom}.vcz"),
    log:
        "<logs>/vcf_to_csv/results/vcz/{callset}.{chrom}.vcz.log",
    benchmark:
        "<benchmarks>/vcf_to_csv/results/vcz/{callset}.{chrom}.vcz.benchmark.txt"
    conda:
        "../envs/bio2zarr.yaml"
    threads: 1
    shell:
        """
        python -m bio2zarr vcf2zarr convert -p {threads} --force {input.vcf} {output.vcz} >{log} 2>&1
        """


rule tsinfer_inference:
    """Run tsinfer to infer tree sequence from phased VCF"""
    input:
        vcz="<results>/vcz/{callset}.{chrom}.vcz",
        sampleinfo="sampleinfo.tsinfer.csv",
        populations="populations.tsinfer.csv",
    output:
        trees="<results>/tsinfer/{callset}.{chrom}.trees",
    log:
        "<logs>/tsinfer_inference/<results>/tsinfer/{callset}.{chrom}.trees.log",
    benchmark:
        "<benchmarks>/tsinfer_inference/<results>/tsinfer/{callset}.{chrom}.trees.benchmark.txt"
    conda:
        "../envs/tsinfer.yaml"
    threads: 15
    params:
        random_seed=42,
        mutation_rate=config.get("mutation_rate", 1.25e-8),
        recombination_rate=config.get("recombination_rate", 1e-8),
        recombination_rate_map=config.get("recombination_rate_map", None),
        mismatch_ratio=config.get("tsinfer", {}).get("mismatch_ratio", 0.001),
    script:
        "../scripts/tsinfer_infer.py"


rule tsdate:
    """Run tsdate to date tree sequence"""
    input:
        trees="<results>/tsinfer/{callset}.{chrom}.preprocessed.trees",
    output:
        trees="<results>/tsinfer/{callset}.{chrom}.dated.trees",
    log:
        "<logs>/tsdate/<results>/tsinfer/{callset}.{chrom}.dated.trees.log",
    benchmark:
        "<benchmarks>/tsdate/<results>/tsinfer/{callset}.{chrom}.dated.trees.benchmark.txt"
    conda:
        "../envs/tsinfer.yaml"
    threads: 1
    params:
        mutation_rate=config.get("mutation_rate", 1.25e-8),
        recombination_rate=config.get("recombination_rate", 1e-8),
        tsdate_options=config.get("tsdate_options", ""),
    shell:
        """
        tsdate date {params.tsdate_options} -m {params.mutation_rate} -p {input.trees} {output.trees} >{log} 2>&1
        """


rule tspreprocess:
    """Preprocess tree sequence for analysis with tskit"""
    input:
        trees="<results>/tsinfer/{callset}.{chrom}.trees",
    output:
        trees="<results>/tsinfer/{callset}.{chrom}.preprocessed.trees",
    log:
        "<logs>/tspreprocess/<results>/tsinfer/{callset}.{chrom}.preprocessed.trees.log",
    benchmark:
        "<benchmarks>/tspreprocess/<results>/tsinfer/{callset}.{chrom}.preprocessed.trees.benchmark.txt"
    conda:
        "../envs/tsinfer.yaml"
    threads: 1
    shell:
        """
        tsdate preprocess {input.trees} {output.trees} >{log} 2>&1
        """
