rule all_sampleinfo:
    input:
        "sampleinfo.csv",


rule download_sraruninfo:
    """Download sraruninfo for bioproject."""
    output:
        csv="<resources>/SraRunInfo.<bioproject>.csv",
    log:
        "<logs>/download_sraruninfo/<resources>/SraRunInfo.<bioproject>.csv.log",
    benchmark:
        "<benchmarks>/download_sraruninfo/<resources>/SraRunInfo.<bioproject>.csv.benchmark.txt"
    priority: 500
    conda:
        "../envs/sratools.yaml"
    threads: 1
    params:
        bioproj=lambda wildcards, output: Path(output.csv).stem.split(".")[1],
        pyfilter=config.get("sraruninfo", {}).get("filter", ""),
    shell:
        """
        esearch -db sra -query '{params.bioproj}' \
            | efetch -format runinfo >{output.csv}.bak 2>{log}
        cat {output.csv}.bak | qsv py filter "{params.pyfilter}" >{output.csv} 2>>{log}
        rm {output.csv}.bak
        """


rule storage_download_samplesheet:
    """Download raw samplesheet"""
    input:
        storage.http(config.get("samplesheet", {}).get("url", [])),
    output:
        f"<resources>/storage/{config['samplesheet']['outfile']}",
    log:
        "<logs>/storage_download_samplesheet/<resources>/samplesheet.log",
    benchmark:
        "<benchmarks>/storage_download_samplesheet/<resources>/samplesheet.txt"
    conda:
        "../envs/textutils.yaml"
    threads: 1


rule curl_download_samplesheet:
    """Download raw samplesheet using CURL"""
    output:
        f"<resources>/curl/{config['samplesheet']['outfile']}",
    log:
        "<logs>/curl_download_samplesheet/<resources>/samplesheet.log",
    benchmark:
        "<benchmarks>/curl_download_samplesheet/<resources>/samplesheet.benchmark.txt"
    conda:
        "../envs/curl.yaml"
    threads: 1
    params:
        url=config.get("samplesheet", {}).get("url", []),
    shell:
        """
        curl -L {params.url} -o {output} >{log} 2>&1
        """


rule make_samples_table:
    """Download sample information and create samples table"""
    input:
        branch(
            lookup("samplesheet/curl", within=config),
            f"<resources>/curl/{config['samplesheet']['outfile']}",
            f"<resources>/storage/{config['samplesheet']['outfile']}",
        ),
    output:
        csv="<resources>/samples.csv",
    log:
        "<logs>/make_samples_table/<resources>/samples.csv.log",
    benchmark:
        "<benchmarks>/make_samples_table/<resources>/samples.csv.benchmark.txt"
    conda:
        "../envs/textutils.yaml"
    threads: 1
    params:
        exe=config.get("samplesheet", {}).get("script", ""),
    script:
        "{params.exe}"


rule join_sraruninfo_samples:
    """Join SraRunInfo.csv and samples.csv"""
    input:
        runinfo="<resources>/SraRunInfo.<bioproject>.csv",
        samples="<resources>/samples.csv",
    output:
        sampleinfo="sampleinfo.csv",
    log:
        "logs/sampleinfo.csv.log",
    benchmark:
        "benchmarks/sampleinfo.csv.benchmark.txt"
    priority: 1000
    conda:
        "../envs/textutils.yaml"
    threads: 1
    params:
        exe=config.get("sampleinfo_script", ""),
    script:
        "{params.exe}"


localrules:
    make_samples_table,
    join_sraruninfo_samples,
