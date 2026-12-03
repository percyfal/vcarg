rule gatk_haplotypecaller_intervals:
    """Run GATK HaplotypeCaller on intervals"""
    input:
        bam=branch(
            lambda wildcards: wildcards.callmode == "raw",
            then="<work>/cram_2_bam/{samplename}.bam",
            otherwise="<work>/gatk-bqsr/{samplename}.bam",
        ),
        csi=branch(
            lambda wildcards: wildcards.callmode == "raw",
            then="<work>/cram_2_bam/{samplename}.bam.csi",
            otherwise="<work>/gatk-bqsr/{samplename}.bai",
        ),
        ref=f"<ref>/{config['reference']}",
        seqdict=f"<ref>/{reference_basename}.dict",
        fai=f"<ref>/{config['reference']}.fai",
        intervals="<ref>/intervals/{ivl}.bed",
    output:
        vcf=temp("<work>/gatk-hc-{callmode}/{samplename}/{ivl}{mode}.vcf.gz"),
        tbi=temp("<work>/gatk-hc-{callmode}/{samplename}/{ivl}{mode}.vcf.gz.tbi"),
    log:
        "<logs>/gatk_haplotypecaller/<work>/gatk-hc-{callmode}/{samplename}/{ivl}{mode}.vcf.gz.log",
    benchmark:
        "<benchmarks>/gatk_haplotypecaller/<work>/gatk-hc-{callmode}/{samplename}/{ivl}{mode}.vcf.gz.benchmark.txt"
    priority: 100
    conda:
        "../envs/gatk.yaml"
    threads: 4
    params:
        mode_options=lambda wildcards: "-ERC GVCF" if wildcards.mode == ".g" else "",
        options=" ".join(
            [
                "-A",
                "FisherStrand",
                "-A",
                "QualByDepth",
                "-A",
                "MappingQuality",
                "-G",
                "StandardAnnotation",
            ]
        ),
    shell:
        """
        gatk HaplotypeCaller -OVI true \
            -L {input.intervals} \
            {params.options} {params.mode_options} \
            --input {input.bam} --output {output.vcf} \
            --reference {input.ref} \
            --native-pair-hmm-threads {threads} >{log} 2>&1
        """


rule gatk_raw_or_bqsr_variant_filtration:
    """Filter raw or bqsr variants"""
    input:
        vcf="<work>/gatk-hc-{callmode}/{samplename}{mode}.vcf.gz",
        tbi="<work>/gatk-hc-{callmode}/{samplename}{mode}.vcf.gz.tbi",
    output:
        vcf=temp("<work>/gatk-hc-filter-{callmode}/{samplename}{mode}.vcf.gz"),
        tbi=temp("<work>/gatk-hc-filter-{callmode}/{samplename}{mode}.vcf.gz.tbi"),
    log:
        "<logs>/gatk_raw_or_bqsr_variant_filtration/<work>/gatk-hc-filter-{callmode}/{samplename}{mode}.vcf.gz.log",
    benchmark:
        "<benchmarks>/gatk_raw_or_bqsr_variant_filtration/<work>/gatk-hc-filter-{callmode}/{samplename}{mode}.vcf.gz.benchmark.txt"
    conda:
        "../envs/gatk.yaml"
    threads: 1
    params:
        options=gatk_raw_or_bqsr_variant_filtration_options,
    shell:
        """
        gatk VariantFiltration -OVI true --variant {input.vcf} --output {output.vcf} {params.options} >{log} 2>&1
        """


rule gatk_base_recalibrator:
    """Recalibrate bases using raw variant calls as known sites"""
    input:
        bam="<work>/cram_2_bam/{samplename}.bam",
        csi="<work>/cram_2_bam/{samplename}.bam.csi",
        known_sites="<results>/gatk-select-filtered-variants-raw/all.vcf.gz",
        known_sites_tbi="<results>/gatk-select-filtered-variants-raw/all.vcf.gz.tbi",
        ref=f"<ref>/{config['reference']}",
    output:
        table="<work>/gatk-bqsr/{samplename}.table",
    log:
        "<logs>/gatk_base_recalibrator/<work>/gatk-bqsr/{samplename}.table.log",
    benchmark:
        "<benchmarks>/gatk_base_recalibrator/<work>/gatk-bqsr/{samplename}.table.benchmark.txt"
    conda:
        "../envs/gatk.yaml"
    threads: 2
    shell:
        """
        gatk BaseRecalibrator -I {input.bam} -R {input.ref} --known-sites {input.known_sites} -O {output.table} >{log} 2>&1
        """


rule gatk_apply_bqsr:
    """Apply BQSR on input bam"""
    input:
        table="<work>/gatk-bqsr/{samplename}.table",
        bam="<work>/cram_2_bam/{samplename}.bam",
        csi="<work>/cram_2_bam/{samplename}.bam.csi",
    output:
        recal=temp("<work>/gatk-bqsr/{samplename}.bam"),
        bai=temp("<work>/gatk-bqsr/{samplename}.bai"),
    log:
        "<logs>/gatk_apply_bqsr/<work>/gatk-bqsr/{samplename}.log",
    benchmark:
        "<benchmarks>/gatk_apply_bqsr/<work>/gatk-bqsr/{samplename}.output.txt"
    conda:
        "../envs/gatk.yaml"
    threads: 2
    shell:
        """
        gatk ApplyBQSR -OBI -bqsr {input.table} -I {input.bam} -O {output.recal} >{log} 2>&1
        """


rule gatk_base_recalibrator_after:
    """Generate calibrated table for recalibrated BAM file"""
    input:
        bam="<work>/gatk-bqsr/{samplename}.bam",
        bai="<work>/gatk-bqsr/{samplename}.bai",
        known_sites="<results>/gatk-genotype-gvcf-filter-raw/all.vcf.gz",
        known_sites_tbi="<results>/gatk-genotype-gvcf-filter-raw/all.vcf.gz.tbi",
        # known_sites=expand(
        #     "<work>/gatk-hc-filter-raw/{samplename}.g.vcf.gz",
        #     samplename=sampleinfo.SampleName.values,
        # ),
        # known_sites_tbi=expand(
        #     "<work>/gatk-hc-filter-raw/{samplename}.g.vcf.gz.tbi",
        #     samplename=sampleinfo.SampleName.values,
        # ),
        ref=f"<ref>/{config['reference']}",
    output:
        table="<work>/gatk-bqsr/{samplename}.after.table",
    log:
        "<logs>/gatk_base_recalibrator_after/<work>/gatk-bqsr/{samplename}.after.table.log",
    benchmark:
        "<benchmarks>/gatk_base_recalibrator_after/<work>/gatk-bqsr/{samplename}.after.table.benchmark.txt"
    conda:
        "../envs/gatk.yaml"
    threads: 2
    params:
        known_sites=lambda wildcards, input: " ".join(
            [f"--known-sites {x}" for x in input.known_sites]
        ),
    shell:
        """
        gatk BaseRecalibrator -I {input.bam} -R {input.ref} {params.known_sites} -O {output.table} >{log} 2>&1
        """


rule gatk_analyze_covariates:
    """Analyze covariates from before and after bqsr"""
    input:
        before="<work>/gatk-bqsr/{samplename}.table",
        after="<work>/gatk-bqsr/{samplename}.after.table",
    output:
        csv="<work>/gatk-bqsr/{samplename}.after.csv",
        pdf="<work>/gatk-bqsr/{samplename}.after.pdf",
    log:
        "<logs>/gatk_analyze_covariates/<work>/gatk-bqsr/{samplename}.after.csv.log",
    benchmark:
        "<benchmarks>/gatk_analyze_covariates/<work>/gatk-bqsr/{samplename}.after.csv.benchmark.txt"
    conda:
        "../envs/gatk.yaml"
    threads: 4
    shell:
        """
        gatk AnalyzeCovariates --before-report-file {input.before} \
            --after-report-file {input.after} --plots-report-file {output.pdf} \
            --intermediate-csv-file {output.csv} >{log} 2>&1
        """


rule gatk_bqsr_bam_2_cram:
    """Convert BQSR BAM to CRAM format"""
    input:
        bam="<work>/gatk-bqsr/{samplename}.bam",
        bai="<work>/gatk-bqsr/{samplename}.bai",
        ref=f"<ref>/{config['reference']}",
    output:
        cram="<work>/gatk-bqsr-cram/{samplename}.cram",
        crai="<work>/gatk-bqsr-cram/{samplename}.cram.crai",
    log:
        "<logs>/gatk_bqsr_bam_2_cram/<work>/gatk-bqsr/{samplename}.cram.log",
    benchmark:
        "<benchmarks>/gatk_bqsr_bam_2_cram/<work>/gatk-bqsr/{samplename}.cram.benchmark.txt"
    conda:
        "../envs/bwa.yaml"
    threads: 1
    shell:
        """
        samtools view --write-index -C -T {input.ref} -o {output.cram} {input.bam} >{log} 2>&1
        """


rule gatk_sample_name_map:
    """Map sample names to file paths for GenomicsDB import."""
    input:
        bed="<ref>/intervals/{ivl}.bed",
        vcf=expand(
            "<work>/gatk-hc-{{callmode}}/{samplename}/{{ivl}}{{mode}}.vcf.gz",
            samplename=sampleinfo.SampleName.values,
        ),
    output:
        txt="<work>/gatk-sample-name-map/{ivl}{mode}-{callmode}.samples.txt",
    log:
        "<logs>/gatk_sample_name_map/<work>/gatk-sample-name-map/{ivl}{mode}-{callmode}.samples.txt.log",
    benchmark:
        "<benchmarks>/gatk_sample_name_map/<work>/gatk-sample-name-map/{ivl}{mode}-{callmode}.samples.txt.benchmark.txt"
    conda:
        "../envs/gatk.yaml"
    threads: 1
    shell:
        """
        for vcf in {input.vcf}; do
            sample=$(basename $(dirname $vcf))
            echo -e "${{sample}}\t${{vcf}}"
        done >{output.txt}
        """


rule gatk_genomics_db_import_intervals:
    """Import intervals into GenomicsDB for GATK joint genotyping."""
    input:
        intervals="<ref>/intervals/{ivl}.bed",
        sample_name_map="<work>/gatk-sample-name-map/{ivl}{mode}-{callmode}.samples.txt",
        vcf=expand(
            "<work>/gatk-hc-{{callmode}}/{samplename}/{{ivl}}{{mode}}.vcf.gz",
            samplename=sampleinfo.SampleName.values,
        ),
        tbi=expand(
            "<work>/gatk-hc-{{callmode}}/{samplename}/{{ivl}}{{mode}}.vcf.gz.tbi",
            samplename=sampleinfo.SampleName.values,
        ),
    output:
        directory("<work>/gatk-genomics-db-import-intervals-{callmode}/{ivl}{mode}"),
    log:
        "<logs>/gatk_genomics_db_import_intervals/<work>/gatk-genomics-db-import-intervals-{callmode}/{ivl}{mode}.log",
    benchmark:
        "<benchmarks>/gatk_genomics_db_import_intervals/<work>/gatk-genomics-db-import-intervals-{callmode}/{ivl}{mode}.benchmark.txt"
    priority: 200
    conda:
        "../envs/gatk.yaml"
    threads: 14
    shell:
        """
        gatk GenomicsDBImport -OVI true --genomicsdb-workspace-path {output} \
            -L {input.intervals} \
            --sample-name-map {input.sample_name_map} \
            --batch-size 50 \
            --reader-threads {threads} >{log} 2>&1
        """


rule gatk_combine_gvcfs:
    """Run GATK CombineGVCFs.

    NB: the callmode=raw is currently not used but could be setup as
    input to BQSR as known sites.
    """
    input:
        vcf=expand(
            "<work>/gatk-hc-{{callmode}}/{samplename}.g.vcf.gz",
            samplename=sampleinfo["SampleName"],
        ),
        tbi=expand(
            "<work>/gatk-hc-{{callmode}}/{samplename}.g.vcf.gz.tbi",
            samplename=sampleinfo["SampleName"],
        ),
        ref=f"<ref>/{config['reference']}",
    output:
        vcf=temp("<work>/gatk-combine-gvcf-{callmode}/{callset}.g.vcf.gz"),
        tbi=temp("<work>/gatk-combine-gvcf-{callmode}/{callset}.g.vcf.gz.tbi"),
    log:
        "<logs>/gatk_combine_gvcfs/<work>/gatk-combine-gvcf-{callmode}/{callset}.g.vcf.gz.log",
    benchmark:
        "<benchmarks>/gatk_combine_gvcfs/<work>/gatk-combine-gvcf-{callmode}/{callset}.g.vcf.gz.benchmark.txt"
    conda:
        "../envs/gatk.yaml"
    threads: 1
    params:
        vcf=lambda wildcards, input: " ".join([f"-V {x}" for x in input.vcf]),
        intervals=" ".join([f"-L {ivl}" for ivl in config.get("regions", [])]),
    shell:
        """
        gatk CombineGVCFs -OVI true {params.intervals} --output {output.vcf} --reference {input.ref} {params.vcf} >{log} 2>&1
        """


rule gatk_genotype_gvcfs_intervals:
    """GATK GenotypeGVCFs by intervals using GenomicsDB as input."""
    input:
        # FIXME: alternative input would be from combine-GVCFs:
        # vcf="<work>/gatk-combine-gvcf-{callmode}/{callset}.g.vcf.gz"
        db="<work>/gatk-genomics-db-import-intervals-{callmode}/{ivl}.g",
        ref=f"<ref>/{config['reference']}",
        intervals="<ref>/intervals/{ivl}.bed",
    output:
        vcf=temp(
            "<work>/gatk-genotype-gvcf-{callmode}/{callset}{allsites}.{ivl}.vcf.gz"
        ),
        tbi=temp(
            "<work>/gatk-genotype-gvcf-{callmode}/{callset}{allsites}.{ivl}.vcf.gz.tbi"
        ),
    log:
        "<logs>/gatk_genotype_gvcfs/<work>/gatk-genotype-gvcf-{callmode}/{callset}{allsites}{ivl}.log",
    benchmark:
        "<benchmarks>/gatk_genotype_gvcfs/<work>/gatk-genotype-gvcf-{callmode}/{callset}{allsites}{ivl}.vcf.gz.benchmark.txt"
    conda:
        "../envs/gatk.yaml"
    threads: 1
    params:
        allsites=lambda wildcards: (
            "--include-non-variant-sites" if wildcards.allsites == ".allsites" else ""
        ),
    shell:
        """
        gatk GenotypeGVCFs -OVI true -L {input.intervals} \
            -R {input.ref} -V gendb://{input.db} \
            -O {output.vcf} {params.allsites} \
            >{log} 2>&1
        """


rule gatk_gather_vcfs:
    """Gather GATK GenotypeGVCFs interval VCFs into single VCF per callset."""
    input:
        vcf=expand(
            "<work>/gatk-genotype-gvcf-{{callmode}}/{{callset}}{{allsites}}.{ivl}.vcf.gz",
            ivl=intervals.keys(),
        ),
        tbi=expand(
            "<work>/gatk-genotype-gvcf-{{callmode}}/{{callset}}{{allsites}}.{ivl}.vcf.gz.tbi",
            ivl=intervals.keys(),
        ),
    output:
        vcf="<results>/gatk-gather-vcfs-{callmode}/{callset}{allsites}.vcf.gz",
    log:
        "<logs>/gatk_gather_vcfs/<results>/gatk-gather-vcfs-{callmode}/{callset}{allsites}.vcf.gz.log",
    benchmark:
        "<benchmarks>/gatk_gather_vcfs/<results>/gatk-gather-vcfs-{callmode}/{callset}{allsites}.vcf.gz.benchmark.txt"
    conda:
        "../envs/gatk.yaml"
    threads: 1
    params:
        vcf=lambda wildcards, input: " ".join([f"--INPUT {x}" for x in input.vcf]),
    shell:
        """
        gatk GatherVcfs {params.vcf} --OUTPUT {output.vcf} >{log} 2>&1
        """


rule bcftools_create_index:
    """Create index with bcftools"""
    input:
        vcf="<results>/gatk-gather-vcfs-{callmode}/{callset}{allsites}.vcf.gz",
    output:
        tbi="<results>/gatk-gather-vcfs-{callmode}/{callset}{allsites}.vcf.gz.tbi",
    log:
        "<logs>/bcftools_create_index/<results>/gatk-gather-vcfs-{callmode}/{callset}{allsites}.vcf.gz.tbi.log",
    benchmark:
        "<benchmarks>/bcftools_create_index/<results>/gatk-gather-vcfs-{callmode}/{callset}{allsites}.vcf.gz.tbi.benchmark.txt"
    conda:
        "../envs/bcftools.yaml"
    threads: 1
    shell:
        """
        bcftools index -t {input.vcf}
        """


rule gatk_raw_or_bqsr_genotype_variant_filtration:
    """Annotate raw or bqsr variants from GATK genotyped GVCFs with filter information."""
    input:
        vcf="<results>/gatk-gather-vcfs-{callmode}/{callset}{allsites}.vcf.gz",
        tbi="<results>/gatk-gather-vcfs-{callmode}/{callset}{allsites}.vcf.gz.tbi",
    output:
        vcf="<results>/gatk-genotype-gvcf-filter-{callmode}/{callset}{allsites}.vcf.gz",
        tbi="<results>/gatk-genotype-gvcf-filter-{callmode}/{callset}{allsites}.vcf.gz.tbi",
    log:
        "<logs>/gatk_raw_or_bqsr_genotype_variant_filtration/<results>/gatk-genotype-gvcf-filter-{callmode}/{callset}{allsites}.vcf.gz.log",
    benchmark:
        "<benchmarks>/gatk_raw_or_bqsr_genotype_variant_filtration/<results>/gatk-genotype-gvcf-filter-{callmode}/{callset}{allsites}.vcf.gz.benchmark.txt"
    conda:
        "../envs/gatk.yaml"
    threads: 1
    params:
        options=gatk_raw_or_bqsr_variant_filtration_options,
    shell:
        """
        gatk VariantFiltration -OVI true --variant {input.vcf} --output {output.vcf} {params.options} >{log} 2>&1
        """


rule gatk_select_filtered_variants:
    """Select filtered variants from GATK genotyped and filtered VCFs"""
    input:
        vcf="<results>/gatk-genotype-gvcf-filter-{callmode}/{callset}{allsites}.vcf.gz",
        tbi="<results>/gatk-genotype-gvcf-filter-{callmode}/{callset}{allsites}.vcf.gz.tbi",
    output:
        vcf="<results>/gatk-select-filtered-variants-{callmode}/{callset}{allsites}.vcf.gz",
        tbi="<results>/gatk-select-filtered-variants-{callmode}/{callset}{allsites}.vcf.gz.tbi",
    log:
        "<logs>/gatk_select_filtered_variants/<results>/gatk-select-filtered-variants-{callmode}/{callset}{allsites}.vcf.gz.log",
    benchmark:
        "<benchmarks>/gatk_select_filtered_variants/<results>/gatk-select-filtered-variants-{callmode}/{callset}{allsites}.vcf.gz.benchmark.txt"
    conda:
        "../envs/gatk.yaml"
    threads: 1
    shell:
        """
        gatk SelectVariants -OVI true --variant {input.vcf} --output {output.vcf} --exclude-filtered >{log} 2>&1
        """
