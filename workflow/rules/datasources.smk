rule download_datasources:
    """Download datasources listed in config file"""
    input:
        lambda wildcards: storage(
            config.get("datasources", {}).get(wildcards.urltarget)
        ),
    output:
        urltarget="{urltarget}",
    log:
        "logs/{urltarget}.log",
    benchmark:
        "benchmarks/{urltarget}.benchmark.txt"
    wildcard_constraints:
        urltarget=f'({"|".join([str(x) for x in set(datasources.keys())])})',
    conda:
        "../envs/storage.yaml"
    threads: 1
    shell:
        """
        mv {input} {output.urltarget}
        """
