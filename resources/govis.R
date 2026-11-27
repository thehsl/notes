library(readr)
library(stringr)
library(dplyr)
library(tidyr)
library(clusterProfiler)
library(AnnotationDbi)
library(enrichplot)
library(GO.db)
library(ggplot2)
library(viridis)
library(httr)
library(jsonlite)

fetch_go_info <- function(go_id) {
  base_url <- "https://www.ebi.ac.uk/QuickGO/services/ontology/go/terms/"
  req <- GET(paste0(base_url, go_id))
  
  if (status_code(req) == 200) {
    response <- content(req, "text", encoding = "UTF-8")
    js <- fromJSON(response)
    return(list(name = js$result$name, text = js$result$definition$text))
  }
  return(list(name = NA, text = NA))
}

emapper_file <- "Vp_GOs.txt"
eggnog_df <- read_tsv(emapper_file, col_names = c("Gene", "GO_terms"))

organism_go_data <- eggnog_df %>% 
  mutate(GO_terms = as.character(GO_terms)) %>%
  separate_rows(GO_terms, sep = ",") %>%
  filter(GO_terms != "-" & GO_terms != "") %>%
  dplyr::select(Gene, GO_terms)

go2ont <- AnnotationDbi::select(
  GO.db,
  keys   = unique(organism_go_data$GO_terms),
  keytype= "GOID",
  columns= "ONTOLOGY"
)

organism_go_data <- left_join(organism_go_data,
                              go2ont,
                              by = c("GO_terms" = "GOID"))

go_BP <- organism_go_data %>%
  filter(ONTOLOGY == "BP") %>%
  dplyr::select(GO_terms, Gene)

goi_file <- "100.txt"
if (!file.exists(goi_file)) {
  stop(paste("Gene list file not found:", goi_file))
}
genes_of_interest <- readLines(goi_file)

background_genes <- unique(organism_go_data$Gene)


unique_go <- unique(go_BP$GO_terms)

n_go <- length(unique_go)
progress <- txtProgressBar(min = 0, max = n_go, style = 3)

info_list <- vector("list", n_go)
for (i in seq_along(unique_go)) {
  info_list[[i]] <- fetch_go_info(unique_go[i])
  setTxtProgressBar(progress, i)
}

close(progress)

term2name_df <- data.frame(
  TERM = unique_go,
  NAME = sapply(info_list, `[[`, "name"),
  stringsAsFactors = FALSE
)

pego <- enricher(
  gene          = genes_of_interest,
  universe      = background_genes,
  TERM2GENE     = go_BP,         # (GO, Gene)
  TERM2NAME     = term2name_df,  # (GO, QuickGO_name)
  pAdjustMethod = "BH",
  qvalueCutoff  = 0.05
)

if (is.null(pego) || nrow(pego) == 0) {
  stop("No significant GO terms found.")
}

pego_df <- as.data.frame(pego)

go_to_text <- data.frame(
  TERM = unique_go,
  QuickGO_def = sapply(info_list, `[[`, "text"),
  stringsAsFactors = FALSE
)

pego_df <- left_join(pego_df,
                     go_to_text,
                     by = c("ID" = "TERM"))

write.csv(pego_df, "go_enrichment_results_with_quickgo.csv", row.names = FALSE)

pdf("go_enrichment_dotplot.pdf", width = 6.5, height = 12)
print(
  dotplot(pego, showCategory = 30) +
    scale_fill_viridis(direction = -1)
)
dev.off()

png("go_enrichment_dotplot.png", width = 4000, height = 6000, unit = "px", res = 600)
print(
  dotplot(pego, showCategory = 30) +
    scale_fill_viridis(direction = -1)
)
dev.off()

cat("Analysis complete with QuickGO descriptions and definitions.\n")
cat("CSV: go_enrichment_results_with_quickgo.csv\n")
cat("PDF: go_enrichment_dotplot.pdf\n")
cat("PNG: go_enrichment_dotplot.png\n")
