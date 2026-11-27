#!/usr/bin/env nextflow
nextflow.enable.dsl=2

params.raw_dir = "RawData"
params.genome = "/data2/ref/ONTPB/Viola_philippica.ONTPB.fna"
params.annotation = "/data2/ref/ONTPB/Viola_philippica.ONTPB.UTR.gff"
params.outdir = "results"

process PRINSEQ {
    input:
    tuple val(sample_id), path(reads)

    output:
    tuple val(sample_id), path("${sample_id}_good_out_R1.fastq"), path("${sample_id}_good_out_R2.fastq")

    script:
    """
    prinseq++ -threads ${task.cpus} -fastq ${reads[0]} -fastq2 ${reads[1]} -out_name ${sample_id}
    """
}

process HISAT2_ALIGN {
    publishDir "${params.outdir}/bam", mode: 'copy'

    input:
    tuple val(sample_id), path(r1), path(r2)

    output:
    tuple val(sample_id), path("${sample_id}.bam")

    script:
    """
    hisat2 -p ${task.cpus} -x ${params.genome} -1 ${r1} -2 ${r2} | samtools sort -@ ${task.cpus} -O BAM -o ${sample_id}.bam
    """
}

process STRINGTIE {
    input:
    tuple val(sample_id), path(bam)

    output:
    path "${sample_id}.tsv", emit: tsv
    path "${sample_id}.gtf", emit: gtf

    script:
    """
    stringtie -p ${task.cpus} -e -G ${params.annotation} -A ${sample_id}.tsv -o ${sample_id}.gtf ${bam}
    """
}

process MERGE_TPM {
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path tsv_files

    output:
    path "SLACS.TPM.tsv"

    script:
    """
    #!/usr/bin/env python3
    import sys
    import pandas as pd
    from functools import reduce
    import glob

    tsv_list = glob.glob("*.tsv")
    all_dfs = []

    for tsv_path in tsv_list:
        sample_name = tsv_path.replace(".tsv", "")
        df = pd.read_csv(tsv_path, sep="\\t")
        if "Gene ID" in df.columns and "TPM" in df.columns:
            df_renamed = df[["Gene ID", "TPM"]].rename(columns={"Gene ID": "Gene_ID", "TPM": sample_name})
            all_dfs.append(df_renamed)

    if all_dfs:
        merged_df = reduce(lambda left, right: pd.merge(left, right, on="Gene_ID", how="outer"), all_dfs)
        merged_df = merged_df.fillna(0)
        merged_df.to_csv("SLACS.TPM.tsv", sep="\\t", index=False)
    """
}

workflow {
    reads_ch = Channel.fromFilePairs("${params.raw_dir}/*_R{1,2}.fastq.gz")
    
    qc_ch = PRINSEQ(reads_ch)
    bam_ch = HISAT2_ALIGN(qc_ch)
    quant_ch = STRINGTIE(bam_ch)
    MERGE_TPM(quant_ch.tsv.collect())
}
