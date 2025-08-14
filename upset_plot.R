library(UpSetR)
library(readr)
library(ggplot2)

setwd("~/Desktop/PhD/adrian_prophage")
csv_file_path = "~/Desktop/PhD/adrian_prophage/upset_data/all.csv"

binary_df <- read.csv2(csv_file_path, sep = ';')
binary_df <- subset(binary_df, select = -c(Mpm, EC_G4))
binary_df_for_upsetr <- as.data.frame(binary_df)
rownames(binary_df_for_upsetr) <- binary_df_for_upsetr$gen_id # Set gene_id as row names
binary_df_for_upsetr$gen_id <- NULL # Remove the gen_id column
binary_df_for_upsetr[] = lapply(binary_df_for_upsetr, function(x) as.numeric(x))


# Basic UpSet Plot
png("upset_data/upset_plot_all_grouped_by_condition.png", width = 2500, height = 800, res = 120)
upset(data = binary_df_for_upsetr,
      sets = c('Azithromycin', 'Ciprofloxacin', 'EC_GOb1', 'H2O2', 'pH2.5'),
      nsets = length(colnames(binary_df_for_upsetr)),
      nintersects = NA,
      order.by = "freq",
      decreasing = T,
      group.by = "sets",
      cutoff = 7,
      mb.ratio = c(0.6, 0.4),
      text.scale = 1.5,
      point.size = 2.5,
      line.size = 1,
      mainbar.y.label = "Number of DE Genes in Intersection",
      sets.x.label = "Total DE Genes per Condition",
)

dev.off()
