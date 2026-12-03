nextflow.enable.types = true

params {
    // path/to/your/deseq2.dds.RData (DESEQ2 output)
    deseq2_dds: Path
    WT_group: String
    MUT_group: String
}

process DE_ANALYSIS {
    input:
    deseq2_dds: Path
    WT_group: String
    MUT_group: String

    output:
    record(
        results: file("deg-results.csv"),
        logs: file("deg-results.logs.txt"),
        tables: file("*.csv"),
        plots: files("*.png"),
    )

    script:
    """
    DE_ANALYSIS.r "${deseq2_dds}" "${WT_group}" "${MUT_group}"
    """
}

workflow {
    main:
        def ch_out = DE_ANALYSIS(
            params.deseq2_dds,
            params.WT_group,
            params.MUT_group,
        )
        
    publish:
        results = ch_out.map{ it ->it.results }
        tables = ch_out.map{ it ->it.tables }
        plots = ch_out.map{ it ->it.plots }
        logs = ch_out.map{ it ->it.logs }
}

output {
    
    results {
        path '.'
        mode 'copy'
    }

    tables {
        path './tables'
        mode 'copy'
    }

    plots {
        path './plots'
        mode 'copy'
    }

    logs {
        path '.'
        mode 'copy'
    }
}