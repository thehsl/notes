#!/usr/bin/env nextflow
nextflow.enable.dsl=2

process FEATURECOUNTS {
    tag "${sample_id}"
    
    input:
    tuple val(first_id), val(sample_id), val(group)

    output:
    path "${sample_id}.counts"

    script:
    """
    featureCounts -p -T ${task.cpus} -g Parent -a ${params.gtf} -o ${sample_id}.txt ${params.bams}/${first_id}.bam
    tail -n +3 ${sample_id}.txt | cut -f1,6,7 > ${sample_id}.counts
    """
}

process MERGE_COUNTS {
    publishDir "${params.outdir}/matrix", mode: 'copy'

    input:
    path count_files

    output:
    path "counts_matrix.txt", emit: counts
    path "tpm_matrix.txt", emit: tpm

    script:
    """
    #!/usr/bin/env python3
    import pandas as pd
    import glob

    files = glob.glob("*.counts")
    df_list = []
    for f in files:
        sample = f.replace(".counts", "")
        df = pd.read_csv(f, sep="\\t", names=["Geneid", "Length", sample])
        df_list.append(df)

    merged = df_list[0]
    for df in df_list[1:]:
        merged = pd.merge(merged, df, on=["Geneid", "Length"])

    merged.loc[merged["Length"] == 0, "Length"] = 1

    counts_only = merged.drop(columns=["Length"])
    counts_only.to_csv("counts_matrix.txt", sep="\\t", index=False)

    tpm = merged[["Geneid"]].copy()
    count_cols = [c for c in merged.columns if c not in ["Geneid", "Length"]]
    
    for c in count_cols:
        rpk = merged[c] / (merged["Length"] / 1000.0)
        sf = rpk.sum() / 1000000.0
        tpm[c] = rpk / sf
        
    tpm.to_csv("tpm_matrix.txt", sep="\\t", index=False)
    """
}

process DEG_CALLING {
    tag "${gA}_vs_${gB}"
    publishDir "${params.outdir}/pairwise", mode: 'copy'

    input:
    path counts_matrix
    path tpm_matrix
    path samplesheet
    tuple val(gA), val(gB)

    output:
    tuple val(gA), val(gB), path("${gA}_vs_${gB}.edgeR.txt")

    script:
    """
    #!/usr/bin/env Rscript
    library(edgeR)

    counts <- read.table("${counts_matrix}", header=TRUE, row.names=1, sep="\\t", check.names=FALSE)
    tpm <- read.table("${tpm_matrix}", header=TRUE, row.names=1, sep="\\t", check.names=FALSE)
    samples <- read.csv("${samplesheet}", header=TRUE, check.names=FALSE)
    
    type <- ifelse(grepl("CH", samples\$Sample_ID, ignore.case=TRUE), "CH", "CL")
    
    organ <- rep("Unknown", nrow(samples))
    organ[grepl("Petal", samples\$Sample_ID, ignore.case=TRUE)] <- "Petal"
    organ[grepl("Carpel", samples\$Sample_ID, ignore.case=TRUE)] <- "Carpel"
    organ[grepl("v.*Stamen|v.*stamen", samples\$Sample_ID, ignore.case=TRUE)] <- "vStamen"
    organ[grepl("dl.*Stamen|dl.*stamen", samples\$Sample_ID, ignore.case=TRUE)] <- "dlStamen"
    
    samples\$group <- paste0(type, "_", organ)

    group_order <- c("CH_Petal", "CL_Petal", "CH_dlStamen", "CL_dlStamen", "CH_vStamen", "CL_vStamen", "CH_Carpel", "CL_Carpel")

    mean_tpm_df <- data.frame(row.names=rownames(tpm))
    for (grp in group_order) {
        grp_samples <- samples\$Sample_ID[samples\$group == grp]
        if (length(grp_samples) > 0) {
            mean_tpm_df[[paste0("TPM_", grp)]] <- rowMeans(tpm[, grp_samples, drop=FALSE], na.rm=TRUE)
        }
    }

    target_samples <- samples[samples\$group %in% c("${gA}", "${gB}"), ]
    
    table_groups <- table(target_samples\$group)
    if(length(table_groups) < 2 || any(table_groups < 2)) {
        write.table(data.frame(), "${gA}_vs_${gB}.edgeR.txt", sep="\\t", quote=FALSE, row.names=FALSE)
        q()
    }

    count_data <- counts[, target_samples\$Sample_ID, drop=FALSE]
    group <- factor(target_samples\$group, levels=c("${gA}", "${gB}"))
    
    y <- DGEList(counts=count_data, group=group)
    y <- calcNormFactors(y)
    y <- estimateDisp(y)
    et <- exactTest(y, pair=c("${gA}", "${gB}"))

    res <- topTags(et, n=nrow(y))\$table
    res\$gene <- rownames(res)
    
    res <- merge(res, mean_tpm_df, by.x="gene", by.y="row.names", all.x=TRUE)
    
    mean_cols <- paste0("TPM_", group_order)
    mean_cols <- mean_cols[mean_cols %in% colnames(res)]
    final_cols <- c("gene", mean_cols, "logFC", "logCPM", "PValue", "FDR")
    
    res <- res[, final_cols]
    res <- res[order(res\$PValue, res\$FDR), ]

    write.table(res, "${gA}_vs_${gB}.edgeR.txt", sep="\\t", quote=FALSE, row.names=FALSE)
    """
}

process VOLCANO_PLOT {
    tag "${gA}_vs_${gB}"
    publishDir "${params.outdir}/volcano", mode: 'copy'

    input:
    tuple val(gA), val(gB), path(deg_file)

    output:
    path "${gA}_vs_${gB}_volcano.pdf"

    script:
    """
    #!/usr/bin/env Rscript
    library(ggplot2)

    if (file.info("${deg_file}")\$size <= 50) {
        pdf("${gA}_vs_${gB}_volcano.pdf")
        plot.new()
        text(0.5, 0.5, "Insufficient data for Volcano Plot")
        dev.off()
        q()
    }

    res <- read.table("${deg_file}", header=TRUE, sep="\\t", check.names=FALSE)
    if (nrow(res) == 0) {
        pdf("${gA}_vs_${gB}_volcano.pdf")
        plot.new()
        text(0.5, 0.5, "No data available")
        dev.off()
        q()
    }

    res\$Significance <- "NS"
    res\$Significance[res\$logFC > 1 & res\$FDR < 0.05] <- "UP"
    res\$Significance[res\$logFC < -1 & res\$FDR < 0.05] <- "DOWN"
    res\$Significance <- factor(res\$Significance, levels=c("NS", "UP", "DOWN"))

    res\$logFDR <- -log10(res\$FDR)

    up_count <- sum(res\$Significance == "UP")
    down_count <- sum(res\$Significance == "DOWN")

    p <- ggplot(res, aes(x=logFC, y=logFDR, color=Significance)) +
        geom_point(alpha=0.6, size=1.5) +
        scale_color_manual(values=c("NS"="gray70", "UP"="#E41A1C", "DOWN"="#377EB8")) +
        theme_minimal() +
        geom_vline(xintercept=c(-1, 1), linetype="dashed", color="black", alpha=0.5) +
        geom_hline(yintercept=-log10(0.05), linetype="dashed", color="black", alpha=0.5) +
        labs(x="log2 Fold Change", y="-log10(FDR)", 
             title=paste("Volcano Plot:", "${gA}", "vs", "${gB}"),
             subtitle=paste0("UP: ", up_count, " | DOWN: ", down_count)) +
        theme(
            plot.title = element_text(size=14, face="bold", hjust=0.5),
            plot.subtitle = element_text(size=11, hjust=0.5),
            legend.position="right"
        )

    ggsave("${gA}_vs_${gB}_volcano.pdf", plot=p, width=8, height=7)
    """
}

process CLUSTER_HEATMAP {
    publishDir "${params.outdir}/Heatmap", mode: 'copy'

    input:
    path tpm_matrix
    path samplesheet
    path deg_files

    output:
    path "DEG_Heatmap.pdf"
    path "DEG_Clusters_Lineplot.pdf"
    path "Hierarchical_Clusters.txt"

    script:
    """
    #!/usr/bin/env Rscript
    library(pheatmap)
    library(ggplot2)
    library(viridis)    
    library(RColorBrewer)

    tpm <- read.table("${tpm_matrix}", header=TRUE, row.names=1, sep="\\t", check.names=FALSE)
    samples <- read.csv("${samplesheet}", header=TRUE, check.names=FALSE)
    
    #group_order <- c("CH_Petal", "CL_Petal", "CH_dlStamen", "CL_dlStamen", "CH_vStamen", "CL_vStamen", "CH_Carpel", "CL_Carpel")
    group_order <- c("CH_Carpel", "CL_Carpel", "CH_vStamen", "CL_vStamen", "CH_Petal", "CL_Petal", "CH_dlStamen", "CL_dlStamen")
    
    type <- ifelse(grepl("CH", samples\$Sample_ID, ignore.case=TRUE), "CH", "CL")
    
    organ <- rep("Unknown", nrow(samples))
    organ[grepl("Petal", samples\$Sample_ID, ignore.case=TRUE)] <- "Petal"
    organ[grepl("Carpel", samples\$Sample_ID, ignore.case=TRUE)] <- "Carpel"
    organ[grepl("v.*Stamen|v.*stamen", samples\$Sample_ID, ignore.case=TRUE)] <- "vStamen"
    organ[grepl("dl.*Stamen|dl.*stamen", samples\$Sample_ID, ignore.case=TRUE)] <- "dlStamen"
    
    samples\$group <- factor(paste0(type, "_", organ), levels=group_order)
    samples <- samples[order(samples\$group), ]

    samples\$replicate <- ave(seq_len(nrow(samples)), samples\$group, FUN = seq_along)
    type_organ <- gsub("_", "-", as.character(samples\$group))
    samples\$new_label <- paste(type_organ, samples\$replicate, sep="-")

    log_tpm <- log2(tpm + 1)

    deg_list <- list.files(pattern=".*\\\\.edgeR\\\\.txt\$")
    all_degs <- c()
    for(f in deg_list) {
        if(file.info(f)\$size > 50) {
            res <- read.table(f, header=TRUE, sep="\\t", check.names=FALSE)
            if (nrow(res) > 0 && "FDR" %in% colnames(res)) {
                sig <- res[res\$FDR < 0.05 & abs(res\$logFC) > 1, ]
                all_degs <- c(all_degs, sig\$gene)
            }
        }
    }
    unique_degs <- unique(all_degs)
    unique_degs <- unique_degs[!is.na(unique_degs)]

    if(length(unique_degs) == 0) {
        pdf("DEG_Heatmap.pdf")
        plot.new()
        text(0.5, 0.5, "No DEGs found (FDR < 0.05, |logFC| > 1)")
        dev.off()
        pdf("DEG_Clusters_Lineplot.pdf")
        plot.new()
        text(0.5, 0.5, "No DEGs found")
        dev.off()
        write.table(data.frame(Gene=character(), Cluster=character()), "Hierarchical_Clusters.txt", sep="\\t", row.names=FALSE)
        q()
    }

    deg_mat <- log_tpm[unique_degs, samples\$Sample_ID, drop=FALSE]
    colnames(deg_mat) <- samples\$new_label

    k_tree <- min(9, nrow(deg_mat))
    hc <- hclust(dist(deg_mat, method="euclidean"), method="ward.D2")
    clusters <- cutree(hc, k=k_tree)
    
    cluster_df <- data.frame(Gene=rownames(deg_mat), Cluster=paste0("Cluster_", clusters), stringsAsFactors=FALSE)
    write.table(cluster_df, "Hierarchical_Clusters.txt", sep="\\t", quote=FALSE, row.names=FALSE)

    group_mat <- t(apply(deg_mat, 1, function(x) {
        tapply(x, samples\$group, median, na.rm=TRUE)
    }))
    group_mat <- group_mat[, group_order, drop=FALSE]

    df_long <- data.frame(
        Gene = rep(rownames(group_mat), each=length(group_order)),
        Group = rep(group_order, times=nrow(group_mat)),
        Expression = as.vector(t(group_mat)),
        stringsAsFactors = FALSE
    )
    
    df_long <- na.omit(df_long)
    df_long\$Cluster <- cluster_df\$Cluster[match(df_long\$Gene, cluster_df\$Gene)]
    df_long\$Group <- factor(df_long\$Group, levels=group_order)

    df_median <- aggregate(Expression ~ Cluster + Group, data=df_long, FUN=median, na.rm=TRUE)
    df_median\$Group <- factor(df_median\$Group, levels=group_order)

    cluster_colors <- c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00", "#E6AB02", "#A65628", "#F781BF", "#999999")[1:k_tree]
    names(cluster_colors) <- paste0("Cluster_", 1:k_tree)

    lp <- ggplot() +
        geom_line(data=df_long, aes(x=Group, y=Expression, group=Gene), color="gray85", alpha=0.6) +
        geom_line(data=df_median, aes(x=Group, y=Expression, group=Cluster, color=Cluster), linewidth=1.2) +
        scale_color_manual(values=cluster_colors) +
        facet_wrap(~Cluster, scales="free_y") +
        theme_minimal() +
        theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position="none") +
        labs(x="Type-Organ Group", y="Median log2(TPM + 1)", title="Expression Patterns per Cluster")
    ggsave("DEG_Clusters_Lineplot.pdf", plot=lp, width=12, height=9)

    annotation_col <- data.frame(Group = samples\$group, row.names = samples\$new_label)
    annotation_row <- data.frame(Cluster = cluster_df\$Cluster, row.names = cluster_df\$Gene)
    
    row_order <- order(annotation_row\$Cluster)
    deg_mat_ordered <- deg_mat[row_order, , drop=FALSE]
    annotation_row_ordered <- annotation_row[row_order, , drop=FALSE]
    
    ann_colors <- list(Cluster = cluster_colors)

    pdf("DEG_Heatmap.pdf", width=12, height=14)
    pheatmap(deg_mat_ordered, 
             annotation_col=annotation_col, 
             annotation_row=annotation_row_ordered,
             annotation_colors=ann_colors,
             show_rownames=FALSE, 
             cluster_cols=FALSE,
             clustering_method="ward.D2",
             scale="none", 
             # color=viridis(100),
             color=colorRampPalette(brewer.pal(9, "BuPu"))(100),
             border_color = NA,
             main="DEG Heatmap (log2(TPM + 1))")
    dev.off()
    """
}

process PCA_PLOT {
    publishDir "${params.outdir}/PCA", mode: 'copy'

    input:
    path tpm_matrix
    path samplesheet
    path deg_files

    output:
    path "DEG_PCA_Plots.pdf"
    path "max_deg_log2_tpm_p1.txt"

    script:
    """
    #!/usr/bin/env Rscript
    library(ggplot2)

    tpm <- read.table("${tpm_matrix}", header=TRUE, row.names=1, sep="\\t", check.names=FALSE)
    samples <- read.csv("${samplesheet}", header=TRUE, check.names=FALSE)

    samples\$Type <- factor(ifelse(grepl("CH", samples\$Sample_ID, ignore.case=TRUE), "CH", "CL"), levels=c("CH", "CL"))
    
    organ_vec <- rep("Unknown", nrow(samples))
    organ_vec[grepl("Petal", samples\$Sample_ID, ignore.case=TRUE)] <- "Petal"
    organ_vec[grepl("Carpel", samples\$Sample_ID, ignore.case=TRUE)] <- "Carpel"
    organ_vec[grepl("v.*Stamen|v.*stamen", samples\$Sample_ID, ignore.case=TRUE)] <- "vStamen"
    organ_vec[grepl("dl.*Stamen|dl.*stamen", samples\$Sample_ID, ignore.case=TRUE)] <- "dlStamen"
    samples\$Organ <- factor(organ_vec, levels=c("Petal", "dlStamen", "vStamen", "Carpel"))
    
    samples\$group <- factor(paste0(samples\$Type, "_", samples\$Organ))

    log_tpm <- log2(tpm + 1)

    deg_list <- list.files(pattern=".*\\\\.edgeR\\\\.txt\$")
    all_degs <- c()
    for(f in deg_list) {
        if(file.info(f)\$size > 50) {
            res <- read.table(f, header=TRUE, sep="\\t", check.names=FALSE)
            if (nrow(res) > 0 && "FDR" %in% colnames(res)) {
                sig <- res[res\$FDR < 0.05 & abs(res\$logFC) > 1, ]
                all_degs <- c(all_degs, sig\$gene)
            }
        }
    }
    unique_degs <- unique(all_degs)
    unique_degs <- unique_degs[!is.na(unique_degs)]

    if(length(unique_degs) < 3) {
        pdf("DEG_PCA_Plots.pdf")
        plot.new()
        text(0.5, 0.5, "Not enough DEGs found for PCA (Requires at least 3)")
        dev.off()
        q()
    }

    deg_mat <- log_tpm[unique_degs, samples\$Sample_ID, drop=FALSE]
    deg_mat <- deg_mat[apply(deg_mat, 1, var) > 0, ]
    write.table(max(deg_mat), "max_deg_log2_tpm_p1.txt", row.names = FALSE, quote = FALSE)
    
    pca <- prcomp(t(deg_mat), scale. = TRUE)
    pca_data <- as.data.frame(pca\$x)
    pca_data\$Sample <- rownames(pca_data)
    
    pca_data\$Type <- samples\$Type[match(pca_data\$Sample, samples\$Sample_ID)]
    pca_data\$Organ <- samples\$Organ[match(pca_data\$Sample, samples\$Sample_ID)]

    variance <- summary(pca)\$importance[2, ] * 100

    type_colors <- c("CH" = "purple", "CL" = "green")

    pca_data\$Organ_Label <- c(
      "Petal" = "bold(Pe)", 
      "dlStamen" = "bold(St^d)", 
      "vStamen" = "bold(St^v)", 
      "Carpel" = "bold(Ca)"
    )[pca_data\$Organ]

    p12 <- ggplot(pca_data, aes(x=PC1, y=PC2, color=Type, label=Organ_Label)) +
        geom_text(size=4, alpha=0.8, parse=TRUE) +
        scale_color_manual(values=type_colors) +
        theme_bw() +
        labs(x=paste0("PC1 (", round(variance[1], 1), "%)"),
             y=paste0("PC2 (", round(variance[2], 1), "%)"),
             title="PCA based on DEGs (PC1 vs PC2)") +
        theme(
            panel.grid.major = element_blank(),
            panel.grid.minor = element_blank(),
            panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
            plot.title = element_text(face="bold", hjust=0.5)
        )

    p23 <- ggplot(pca_data, aes(x=PC2, y=PC3, color=Type, label=Organ_Label)) +
        geom_text(size=4, alpha=0.8, parse=TRUE) +
        scale_color_manual(values=type_colors) +
        theme_bw() +
        labs(x=paste0("PC2 (", round(variance[2], 1), "%)"),
             y=paste0("PC3 (", round(variance[3], 1), "%)"),
             title="PCA based on DEGs (PC2 vs PC3)") +
        theme(
            panel.grid.major = element_blank(),
            panel.grid.minor = element_blank(),
            panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
            plot.title = element_text(face="bold", hjust=0.5)
        )

    pdf("DEG_PCA_Plots.pdf", width=8, height=6)
    print(p12)
    print(p23)
    dev.off()
    """
}

workflow {
    def organs = ['dlStamen', 'vStamen', 'Petal', 'Carpel']
    def types = ['CH', 'CL']
    def groups = []
    types.each { t -> organs.each { o -> groups << "${t}_${o}" } }

    def combinations = []
    groups.eachWithIndex { gA, i ->
        groups.eachWithIndex { gB, j ->
            if (i < j) {
                combinations << tuple(gA, gB)
            }
        }
    }

    sample_ch = Channel
        .fromPath(params.samplesheet)
        .splitCsv(header: true)
        .map { row -> 
            def id = row.Sample_ID
            def type = id.contains("CH") ? "CH" : "CL"
            def organ = ""
            if (id.toLowerCase().contains("petal")) organ = "Petal"
            else if (id.toLowerCase().contains("carpel")) organ = "Carpel"
            else if (id.toLowerCase().contains("vstamen") || id.toLowerCase().contains("v-stamen") || id.toLowerCase().contains("v_stamen")) organ = "vStamen"
            else if (id.toLowerCase().contains("dlstamen") || id.toLowerCase().contains("dl-stamen") || id.toLowerCase().contains("dl_stamen")) organ = "dlStamen"
            
            def group = "${type}_${organ}"
            tuple(row.First_ID, row.Sample_ID, group) 
        }

    pairs_ch = Channel.fromList(combinations)
    samplesheet_ch = Channel.fromPath(params.samplesheet)

    counts_ch = FEATURECOUNTS(sample_ch)
    matrix_ch = MERGE_COUNTS(counts_ch.collect())
    
    deg_results = DEG_CALLING(matrix_ch.counts, matrix_ch.tpm, samplesheet_ch.first(), pairs_ch)
    
    VOLCANO_PLOT(deg_results)
    
    CLUSTER_HEATMAP(matrix_ch.tpm, samplesheet_ch.first(), deg_results.map { it[2] }.collect())

    PCA_PLOT(matrix_ch.tpm, samplesheet_ch.first(), deg_results.map { it[2] }.collect())
}
