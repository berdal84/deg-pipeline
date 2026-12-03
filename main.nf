nextflow.enable.types = true

params {
    // path/to/your/deseq2.dds.RData (DESEQ2 output)
    deseq2_dds: Path
    // Well Type prefix (ex: WT)
    WT_group: String
    // Mutant prefix (ex: MUT)
    MUT_group: String
    // path/to/your/annotation.gtf (the one you use to run your rnaseq)
    annotation_GTF: Path
    // default is 1.0
    log2FC: Float
    // defults is 0.05
    padj: Float
}

process DEG_ANALYSIS {
    input:
    script: Path
    deseq2_dds: Path
    annotation_GTF: Path

    output:
    record(
        results: file("deg-results.csv"),
        logs: file("logs.txt"),
        tables: files("*.csv"),
        plots: files("*.png"),
    )

    script:
    """
    Rscript "${script}" \
        --deseq2_dds "${deseq2_dds}" \
        --WT_group "${params.WT_group}" \
        --MUT_group "${params.MUT_group}" \
        --annotation_GTF "${annotation_GTF}" \
        --padj ${params.padj} \
        --log2FC ${params.log2FC}
    """
}

workflow {
    main:
        def ch_out = DEG_ANALYSIS(
            file("scripts/DESEQ2_ANALYSIS.r"),
            params.deseq2_dds,
            params.annotation_GTF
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