rule all_sampleinfo:
    input:
        "sampleinfo.csv",


rule download_sraruninfo:
    """Download sraruninfo for bioproject."""
    output:
        csv="<resources>/SraRunInfo.<bioproject>.csv",
    params:
        bioproj=lambda wildcards, output: Path(output.csv).stem.split(".")[1],
        pyfilter=config.get("sraruninfo", {}).get("filter", ""),
    conda:
        "../envs/sratools.yaml"
    benchmark:
        "<benchmarks>/download_sraruninfo/<resources>/SraRunInfo.<bioproject>.csv.benchmark.txt"
    log:
        "<logs>/download_sraruninfo/<resources>/SraRunInfo.<bioproject>.csv.log",
    priority: 500
    threads: 1
    shell:
        """
        esearch -db sra -query '{params.bioproj}' |
            efetch -format runinfo > {output.csv}.bak 2> {log}
        cat {output.csv}.bak | qsv py filter "{params.pyfilter}" > {output.csv} 2>> {log}
        rm {output.csv}.bak
        """


rule storage_download_samplesheet:
    """Download raw samplesheet"""
    input:
        storage.http(config.get("samplesheet", {}).get("url", [])),
    output:
        f"<resources>/storage/{config['samplesheet']['outfile']}",
    conda:
        "../envs/textutils.yaml"
    benchmark:
        "<benchmarks>/storage_download_samplesheet/<resources>/samplesheet.txt"
    log:
        "<logs>/storage_download_samplesheet/<resources>/samplesheet.log",
    threads: 1


rule curl_download_samplesheet:
    """Download raw samplesheet using CURL"""
    output:
        f"<resources>/curl/{config['samplesheet']['outfile']}",
    params:
        url=config.get("samplesheet", {}).get("url", []),
    conda:
        "../envs/curl.yaml"
    benchmark:
        "<benchmarks>/curl_download_samplesheet/<resources>/samplesheet.benchmark.txt"
    log:
        "<logs>/curl_download_samplesheet/<resources>/samplesheet.log",
    threads: 1
    shell:
        """
        curl -L {params.url} -o {output} > {log} 2>&1
        """


rule make_samples_table:
    """Download sample information and create samples table"""
    output:
        csv="<resources>/samples.csv",
    input:
        branch(
            lookup("samplesheet/curl", within=config),
            f"<resources>/curl/{config['samplesheet']['outfile']}",
            f"<resources>/storage/{config['samplesheet']['outfile']}",
        ),
    params:
        exe=config.get("samplesheet", {}).get("script", ""),
    conda:
        "../envs/textutils.yaml"
    benchmark:
        "<benchmarks>/make_samples_table/<resources>/samples.csv.benchmark.txt"
    log:
        "<logs>/make_samples_table/<resources>/samples.csv.log",
    threads: 1
    script:
        "{params.exe}"


rule join_sraruninfo_samples:
    """Join SraRunInfo.csv and samples.csv"""
    output:
        sampleinfo="sampleinfo.csv",
    input:
        runinfo="<resources>/SraRunInfo.<bioproject>.csv",
        samples="<resources>/samples.csv",
    params:
        exe=config.get("sampleinfo_script", ""),
    conda:
        "../envs/textutils.yaml"
    benchmark:
        "benchmarks/sampleinfo.csv.benchmark.txt"
    log:
        "logs/sampleinfo.csv.log",
    priority: 1000
    threads: 1
    script:
        "{params.exe}"


localrules:
    make_samples_table,
    join_sraruninfo_samples,
