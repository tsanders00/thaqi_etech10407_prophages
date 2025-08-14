library(BiocManager)
library(ggplot2)
library(EnhancedVolcano)

setwd("~/Desktop/PhD/adrian_prophage")
results = read.csv("deseq/prophages_combined/AZM_vs_Ctrl_all.csv")
plot = EnhancedVolcano(results, 
                       lab = results$gen_id, 
                       x = "log2FoldChange",
                       y = "padj",
                       title = expression('AZM vs Control'),
                       subtitle = "ETEC H10407 Prophages",
                       legendLabels=c('Not sig.','Log (base 2) FC','Padj-value',
                                      'Padj-value & Log (base 2) FC'),
                       xlab = expression('Log' [2]* 'fold change'),
                       ylab = expression('-Log' [10]* 'Padj'),
                       pCutoff = 0.05,
                       FCcutoff = 2,
                       drawConnectors = TRUE,
                       max.overlaps = 6)

ggsave(filename = "deseq/prophages_combined/AZM_vs_Ctrl_all.png", 
       plot = plot,
       width = 10,
       height = 10,
       dpi = 600)
