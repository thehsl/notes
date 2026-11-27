```R
#!/usr/bin/env Rscript

# Weighted Gene Co-Expression Network Analysis
# Pick Soft Threshold

###=====Libraries=====###

library(tidyverse)
library(viridis)
library(WGCNA)
allowWGCNAThreads()

###=====Load table=====###

rnaseqMatrix <- read.table("SLACS.TPM.tsv", sep="\t", row.names=1, com='', check.names=F)
colnames(rnaseqMatrix) <- c("cle12-2_CL-Stage1", "cle12-2_CL-Stage2", "cle12-2_CL-Stage2_5-1", "cle12-2_CL-Stage2_5-11", "cle12-2_CL-Stage2_5-13", "cle12-2_CL-Stage2_5-14", "cle12-2_CL-Stage2_5-15", "cle12-2_CL-Stage2_5-2", "cle12-2_CL-Stage2_5-3", "cle12-2_CL-Stage2_5-4", "cle12-2_CL-Stage2_5-5", "cle12-2_CL-Stage2_5-6", "cle12-2_CL-Stage2_5-8", "cle12-2_CL-Stage2_5-9", "cle12-2_CL-Stage3", "cle12-2_CL-Stage4", "cle14-1_Stage2-1", "cle14-1_Stage2-10", "cle14-1_Stage2-11", "cle14-1_Stage2-2", "cle14-1_Stage2-3", "cle14-1_Stage2-4", "cle14-1_Stage2-6", "cle14-1_Stage2-7", "cle14-1_Stage2-8", "cle14-1_Stage2-9", "cle14-1_Stage3-1", "cle14-1_Stage3-10", "cle14-1_Stage3-11", "cle14-1_Stage3-12", "cle14-1_Stage3-13", "cle14-1_Stage3-14", "cle14-1_Stage3-15", "cle14-1_Stage3-16", "cle14-1_Stage3-2", "cle14-1_Stage3-3", "cle14-1_Stage3-4", "cle14-1_Stage3-5", "cle14-1_Stage3-6", "cle14-1_Stage3-7", "cle14-1_Stage3-8", "cle14-1_Stage3-9", "Ha10-2_CH-stage1-1", "Ha10-2_CH-stage1-2", "Ha10-2_CH-stage1-3", "Ha10-2_CH-stage3_5-1", "Ha10-2_CH-stage3_5-10", "Ha10-2_CH-stage3_5-11", "Ha10-2_CH-stage3_5-12", "Ha10-2_CH-stage3_5-13", "Ha10-2_CH-stage3_5-14", "Ha10-2_CH-stage3_5-15", "Ha10-2_CH-stage3_5-16", "Ha10-2_CH-stage3_5-17", "Ha10-2_CH-stage3_5-18", "Ha10-2_CH-stage3_5-19", "Ha10-2_CH-stage3_5-2", "Ha10-2_CH-stage3_5-20", "Ha10-2_CH-stage3_5-21", "Ha10-2_CH-stage3_5-22", "Ha10-2_CH-stage3_5-3", "Ha10-2_CH-stage3_5-4", "Ha10-2_CH-stage3_5-5", "Ha10-2_CH-stage3_5-6", "Ha10-2_CH-stage3_5-7", "Ha10-2_CH-stage3_5-8", "Ha10-2_CH-stage3_5-9", "Ha12-1_CH-stage2-1", "Ha12-1_CH-stage2-10", "Ha12-1_CH-stage2-2", "Ha12-1_CH-stage2-3", "Ha12-1_CH-stage2-4", "Ha12-1_CH-stage2-5", "Ha12-1_CH-stage2-6", "Ha12-1_CH-stage2-7", "Ha12-1_CH-stage2-8", "Ha12-1_CH-stage2-9", "Ha12-1_Stage5-10", "Ha12-1_Stage5-11", "Ha12-1_Stage5-12", "Ha12-1_Stage5-13", "Ha12-1_Stage5-14", "Ha12-1_Stage5-15", "Ha12-1_Stage5-16", "Ha12-1_Stage5-17", "Ha12-1_Stage5-18", "Ha12-1_Stage5-2", "Ha12-1_Stage5-21", "Ha12-1_Stage5-22", "Ha12-1_Stage5-23", "Ha12-1_Stage5-24", "Ha12-1_Stage5-25", "Ha12-1_Stage5-26", "Ha12-1_Stage5-28", "Ha12-1_Stage5-29", "Ha12-1_Stage5-3", "Ha12-1_Stage5-31", "Ha12-1_Stage5-32", "Ha12-1_Stage5-4", "Ha12-1_Stage5-5", "Ha12-1_Stage5-6", "Ha12-1_Stage5-7", "Ha12-1_Stage5-8", "Ha12-1_Stage5-9", "W-Ha-7_CH-Stage4-1", "W-Ha-7_CH-Stage4-10", "W-Ha-7_CH-Stage4-12", "W-Ha-7_CH-Stage4-13", "W-Ha-7_CH-Stage4-14", "W-Ha-7_CH-Stage4-15", "W-Ha-7_CH-Stage4-16", "W-Ha-7_CH-Stage4-17", "W-Ha-7_CH-Stage4-18", "W-Ha-7_CH-Stage4-2", "W-Ha-7_CH-Stage4-20", "W-Ha-7_CH-Stage4-21", "W-Ha-7_CH-Stage4-22", "W-Ha-7_CH-Stage4-23", "W-Ha-7_CH-Stage4-24", "W-Ha-7_CH-Stage4-25", "W-Ha-7_CH-Stage4-26", "W-Ha-7_CH-Stage4-27", "W-Ha-7_CH-Stage4-29", "W-Ha-7_CH-Stage4-3", "W-Ha-7_CH-Stage4-30", "W-Ha-7_CH-Stage4-31", "W-Ha-7_CH-Stage4-32", "W-Ha-7_CH-Stage4-33", "W-Ha-7_CH-Stage4-34", "W-Ha-7_CH-Stage4-35", "W-Ha-7_CH-Stage4-36", "W-Ha-7_CH-Stage4-37", "W-Ha-7_CH-Stage4-4", "W-Ha-7_CH-Stage4-5", "W-Ha-7_CH-Stage4-6", "W-Ha-7_CH-Stage4-7", "W-Ha-7_CH-Stage4-8", "W-Ha-7_CH-Stage4-9", "Y-Cle-2_CL-Stage2-1", "Y-Cle-2_CL-Stage2-10", "Y-Cle-2_CL-Stage2-11", "Y-Cle-2_CL-Stage2-3", "Y-Cle-2_CL-Stage2-5", "Y-Cle-2_CL-Stage2-6", "Y-Cle-2_CL-Stage2-7", "Y-Cle-2_CL-Stage2-8", "Y-Cle-2_CL-Stage2-9", "Y-Cle-2_CL-Stage4-11", "Y-Cle-2_CL-Stage4-12", "Y-Cle-2_CL-Stage4-13", "Y-Cle-2_CL-Stage4-14", "Y-Cle-2_CL-Stage4-15", "Y-Cle-2_CL-Stage4-16", "Y-Cle-2_CL-Stage4-17", "Y-Cle-2_CL-Stage4-19", "Y-Cle-2_CL-Stage4-20", "Y-Cle-2_CL-Stage4-21", "Y-Cle-2_CL-Stage4_2-2", "Y-Cle-2_CL-Stage4_2-3", "Y-Cle-2_CL-Stage4-2_B", "Y-Cle-2_CL-Stage4-2_R", "Y-Cle-2_CL-Stage4-3", "Y-Cle-2_CL-Stage4-4", "Y-Cle-2_CL-Stage4-5", "Y-Cle-2_CL-Stage4-6", "Y-Cle-2_CL-Stage4-7", "Y-Cle-2_CL-Stage4-8", "Y-Cle-2_CL-Stage4-9", "Y-Cle-2_CL-Stage5-1", "Y-Cle-2_CL-Stage5-10", "Y-Cle-2_CL-Stage5-11", "Y-Cle-2_CL-Stage5-12", "Y-Cle-2_CL-Stage5-15", "Y-Cle-2_CL-Stage5-2", "Y-Cle-2_CL-Stage5_2-1", "Y-Cle-2_CL-Stage5_2-2", "Y-Cle-2_CL-Stage5_2-3", "Y-Cle-2_CL-Stage5_2-4", "Y-Cle-2_CL-Stage5_2-5", "Y-Cle-2_CL-Stage5_2-6", "Y-Cle-2_CL-Stage5_2-7", "Y-Cle-2_CL-Stage5_2-8", "Y-Cle-2_CL-Stage5_2-9", "Y-Cle-2_CL-Stage5-3", "Y-Cle-2_CL-Stage5-4", "Y-Cle-2_CL-Stage5-5", "Y-Cle-2_CL-Stage5-6", "Y-Cle-2_CL-Stage5-8", "Y-Cle-2_CL-Stage5-9", "Y-Ha-1_Stage_2-1", "Y-Ha-1_Stage_2-10", "Y-Ha-1_Stage_2-11", "Y-Ha-1_Stage_2-12", "Y-Ha-1_Stage_2-2", "Y-Ha-1_Stage_2-3", "Y-Ha-1_Stage_2-4", "Y-Ha-1_Stage_2-5", "Y-Ha-1_Stage_2-6", "Y-Ha-1_Stage_2-7", "Y-Ha-1_Stage_2-8", "Y-Ha-1_Stage_2-9")

rnaseqMatrix <- t(as.matrix(rnaseqMatrix))

###=====Choose soft threshold power=====###

powers <- c(1:30)
sft <- pickSoftThreshold(rnaseqMatrix, powerVector=powers, verbose=5)
pdf("SoftThreshold.pdf")
par(mfrow = c(1, 2))

plot(sft$fitIndices[,1],
	-sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2],
	xlab = "Soft Threshold (power)",
	ylab = "Scale Free Model Fit, signed R^2",
	main = paste("Scale independence")
)
text(sft$fitIndices[, 1],
	-sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2],
	labels = powers, cex = 0.9, col = "red"
)
abline(h = 0.90, col="red")
plot(sft$fitIndices[, 1],
	sft$fitIndices[, 5],
	xlab = "Soft Threshold (power)",
	ylab = "Mean Connectivity",
	type = "n",
	main = paste("Mean connectivity")
)
text(sft$fitIndices[, 1],
	sft$fitIndices[, 5],
	labels = powers,
	cex = 0.9,
	col = "red"
)
dev.off()
save.image("WGCNA.RData")
```


```R
#!/usr/bin/env Rscript

# Weighted Gene Co-Expression Network Analysis
# Main Analysis 1

###=====Libraries=====###

library(tidyverse)
library(viridis)
library(WGCNA)
allowWGCNAThreads()

###=====Load previous data=====###
load("WGCNA.RData")

###=====Module Identification=====###
# If the picked threshold was power=6
picked_power = 6
temp_cor <- cor
cor <- WGCNA::cor
netwk <- blockwiseModules(rnaseqMatrix,
		#===Adjacency Funtion===#
		power = picked_power,
		networkType = "signed",
		
		#===Tree and Block Options===#
		deepSplit = 2,
		pamRespectsDendro = F,
		minModuleSize = 30,
		maxBlockSize = 4000,
		
		#===Module Adjustments===#
		reassignThreshold = 0,
		mergeCutHeight = 0.25,
		
		#===TOM: Archive the run results in TOM file===#
		saveTOMs = T,
		saveTOMFileBase = "ER",
		
		#===Output Options===#
		numericLables = T,
		verbose=3
)

###=====Convert labels to colors for plotting=====###
mergedColors <- labels2colors(netwk$colors)

###=====Plot the dendrogram=====###
pdf("Dendrogram.pdf")
plotDendroAndColors(
	netwk$dendrograms[[1]],
	mergedColors[netwk$blockGenes[[1]]],
	"Module Colors",
	dendroLabels = F,
	hang = 0.03,
	addGuide = T,
	guideHang = 0.05
)
dev.off()

save.image("WGCNA.RData")
```


```R
#!/usr/bin/env Rscript

# Weighted Gene Co-Expression Network Analysis
# Main Analysis 2

###=====Libraries=====###

library(tidyverse)
library(viridis)
library(WGCNA)
allowWGCNAThreads()

###=====Load previous data=====###
load("WGCNA.RData")

###=====Write Module data=====###
module_df <- data.frame(
	gene_id = names(netwk$colors),
	colors = mergedColors
)
write_delim(module_df,
    file = "gene_modules.txt",
    delim="\t"
)

###=====Get Module Eigengenes per cluster=====###
MEs0 <- moduleEigengenes(rnaseqMatrix, mergedColors)$eigengenes
MEs0 <- orderMEs(MEs0)
module_order <- names(MEs0) %>% gsub("ME","",.)
MEs0$treatment <- row.names(MEs0)
mME <- MEs0 %>%
	pivot_longer(-treatment) %>%
	mutate(
	name = gsub("ME","",name),
	name = factor(name, levels = module_order)
)

p <- mME %>% ggplot(., aes(x=treatment, y=name, fill=value)) +
    geom_tile() +
    theme_bw() +
    scale_fill_viridis() +
    theme(axis.text.x=element_text(angle=90)) +
    labs(title = "Module-treatment Relationships", y = "Modules", fill="Eigengene Value")

ggsave("Module-treatment_Relationships.pdf", plot = p, width=10, height=12)

save.image("WGCNA.RData")

```

```R
#!/usr/bin/env Rscript

# Weighted Gene Co-Expression Network Analysis
# Pick submodule and save to cytoscape

###=====Libraries=====###

library(tidyverse)
library(viridis)
library(WGCNA)
allowWGCNAThreads()

###=====Load previous data=====###
load("WGCNA.RData")

###=====Pick modules of interest=====###
modules_of_interest = c("darkturquoise") # c("grey", "darkturquoise")
submod <- module_df %>% subset(colors %in% modules_of_interest)
row.names(module_df) <- module_df$gene_id

subexpr <- log10(t(rnaseqMatrix)+1)[submod$gene_id,]

submod_df <- data.frame(subexpr) %>%
	mutate(
		gene_id = row.names(.)
	) %>% 
	pivot_longer(-gene_id) %>%
	mutate(
	module = module_df[gene_id,]$colors
	)

p <- submod_df %>% ggplot(., aes(x=name, y=value, group=gene_id)) + geom_line(aes(color=module), alpha=0.7) + theme_bw() + theme(axis.text.x=element_text(angle=90)) + facet_grid(rows=vars(module)) + labs(x="treatment", y="normalized expression")

ggsave("Submodules.pdf", plot = p, width = 10, height = 8)

genes_of_interest <- module_df %>% subset(colors %in% modules_of_interest)
expr_of_interest <- log10(t(rnaseqMatrix)+1)[genes_of_interest$gene_id,]

###=====Recalculate TOM for modules of interest=====###
TOM <- TOMsimilarityFromExpr(t(expr_of_interest), power = picked_power)
row.names(TOM) <- row.names(expr_of_interest)
colnames(TOM) <- row.names(expr_of_interest)

# FIX correlation value for tunning
edge_list <- data.frame(TOM) %>% mutate (gene1 = row.names(.)) %>%
	pivot_longer(-gene1) %>%
	dplyr::rename(gene2 = name, correlation = value) %>%
	unique() %>%
	subset(!(gene1==gene2) & correlation > 0.3) %>%
	mutate(module1 = module_df[gene1,]$colors, module2 = module_df[gene2,]$colors)

head(edge_list)
write_delim(edge_list, file = "edgelist.tsv", delim="\t")

```
