library('BiocManager')
library('DESeq2')
library('RColorBrewer')
library('pheatmap')
library('EnhancedVolcano')
library('ggplot2')
setwd("~/Desktop/PhD/adrian_prophage")

rawCountTable <- read.table('count_matrices_htseq/etp507/etp507_with_cds.tsv', sep='\t', 
                            header = TRUE, check.names = FALSE)

# Select only the libraries of this species
countTable <- rawCountTable[, c('AZM-1', 'AZM-2', 'AZM-3',
                             'CPX-1', 'CPX-2', 'CPX-3',
                             'MPM-1', 'MPM-2', 'MPM-3',
                             'AzCiMp-Ctrl-1', 'AzCiMp-Ctrl-2', 'AzCiMp-Ctrl-3',
                             'H2O2-1', 'H2O2-2', 'H2O2-3',
                             'pH2_5-1', 'pH2_5-2', 'pH2_5-3',
                             'EC_G4-1', 'EC_G4-2', 'EC_G4-3',
                             'H2O2-pH-G4-Ctrl-1', 'H2O2-pH-G4-Ctrl-2', 'H2O2-pH-G4-Ctrl-3',
                             'EC_GOb1-1', 'EC_GOb1-2', 'EC_GOb1-3',
                             'GOb1-Ctrl-1', 'GOb1-Ctrl-2', 'GOb1-Ctrl-3')]

libs <- c('AZM-1', 'AZM-2', 'AZM-3',
          'CPX-1', 'CPX-2', 'CPX-3',
          'MPM-1', 'MPM-2', 'MPM-3',
          'AzCiMp-Ctrl-1', 'AzCiMp-Ctrl-2', 'AzCiMp-Ctrl-3',
          'H2O2-1', 'H2O2-2', 'H2O2-3',
          'pH2_5-1', 'pH2_5-2', 'pH2_5-3',
          'EC_G4-1', 'EC_G4-2', 'EC_G4-3',
          'H2O2-pH-G4-Ctrl-1', 'H2O2-pH-G4-Ctrl-2', 'H2O2-pH-G4-Ctrl-3',
          'EC_GOb1-1', 'EC_GOb1-2', 'EC_GOb1-3',
          'GOb1-Ctrl-1', 'GOb1-Ctrl-2', 'GOb1-Ctrl-3')

conds <- c('AZM', 'AZM', 'AZM',
           'CPX', 'CPX', 'CPX',
           'MPM', 'MPM', 'MPM',
           'AzCiMp-Ctrl', 'AzCiMp-Ctrl', 'AzCiMp-Ctrl',
           'H2O2', 'H2O2', 'H2O2',
           'pH2_5', 'pH2_5', 'pH2_5',
           'EC_G4', 'EC_G4', 'EC_G4',
           'H2O2-pH-G4-Ctrl', 'H2O2-pH-G4-Ctrl', 'H2O2-pH-G4-Ctrl',
           'EC_GOb1', 'EC_GOb1', 'EC_GOb1',
           'GOb1-Ctrl', 'GOb1-Ctrl', 'GOb1-Ctrl')
reps <- c('1', '2', '3', '1', '2', '3', '1', '2', '3', '1', '2', '3', '1', '2', '3', 
          '1', '2', '3', '1', '2', '3', '1', '2', '3', '1', '2', '3', '1', '2', '3')
samples <- data.frame(row.names=libs, condition=conds, lib=libs, replicate=reps)
dds_data <- DESeqDataSetFromMatrix(countData=countTable, colData=samples, design=~condition)
dds <- DESeq(dds_data, betaPrior=TRUE)

# VST
vsd <- varianceStabilizingTransformation(dds)

setwd("~/Desktop/PhD/adrian_prophage/deseq/etp507")

# PCA plot
# standard
svg(filename = 'pca.svg', width = 8, height = 8)
#pdf(file = 'pca.pdf', width = 8, height = 8)
plotPCA(vsd)
graphics.off()

# heatmap
distsRL <- dist(t(assay(vsd)))
mat <- as.matrix(distsRL)
rownames(mat) <- with(colData(dds), paste(lib, sep=' : '))
hmcol <- colorRampPalette(brewer.pal(9, 'GnBu'))(100)
svg(filename = 'heatmap.svg', width = 8, height = 8)
pheatmap(mat,
         clustering_distance_rows=distsRL,
         clustering_distance_cols=distsRL,
         col=hmcol)
graphics.off()

# volcano plots
# Extract unique conditions from the metadata
conditions <- levels(dds$condition)
# Create all combinations of conditions (2 at a time)
condition_pairs <- combn(conditions, 2, simplify = FALSE)

# Loop through each condition pair
for (pair in condition_pairs) {
  # skip comparison for equal conditions
  if (pair[1] == pair[2]) {
    next
  }
  # Get results for the current comparison
  res <- results(dds, contrast = c("condition", pair[1], pair[2]))
  # Check if results are available
  if (is.null(res) || nrow(res) == 0) {
    message(paste("No results for comparison:", pair[1], "vs", pair[2]))
    next  # Skip to the next iteration
  }
  # Convert results to a data frame
  results_df <- as.data.frame(res)
  rownames(results_df) <- rawCountTable[['gff_id']]
  results_df$gen_id <- rawCountTable[['gen_id']]
  results_df$protein_function <- rawCountTable[['function']]
  head(results_df)
  # Check if the necessary columns exist
  if (!all(c("log2FoldChange", "pvalue") %in% colnames(results_df))) {
    message(paste("Missing columns in results for comparison:", pair[1], "vs", pair[2]))
    next  # Skip to the next iteration
  }
  # Open an SVG graphics device
  volcano_filename = paste0("volcano_plot_", pair[1], "_vs_", pair[2], ".pdf")
  csv_filename = paste0("deseq_comp_", pair[1], "_vs_", pair[2], ".csv")
  # Create the volcano plot using EnhancedVolcano
  volcano_plot <- EnhancedVolcano(results_df,
                  x = 'log2FoldChange',
                  y = 'pvalue',
                  lab = rawCountTable[['gen_id']],
                  title = paste(pair[1], 'vs.', pair[2]),
                  subtitle = 'Differential Expression Analysis',
                  pCutoff = 0.05,
                  pointSize = 3.0,
                  labSize = 3.0,
                  colAlpha = 0.8,
                  drawConnectors = TRUE)
  # Close the SVG graphics device
  ggplot2::ggsave(filename = volcano_filename, plot = volcano_plot, 
                  width = 6, height = 8)
  write.csv(results_df, file = csv_filename, sep = ',')
  Sys.sleep(1)
  graphics.off()
}
# lab = rawCountTable[['gen_id']],