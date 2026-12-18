# Redraw the volcano plot from the saved DE table (no need to rerun DESeq2).
# Labels the 10 most significant genes in each direction (ties broken by fold change).
suppressPackageStartupMessages({
  library(tidyverse)
  library(ggrepel)
})

de <- read_tsv("results/tables/de_tumor_vs_normal.tsv", show_col_types = FALSE) %>%
  filter(!is.na(padj)) %>%
  mutate(neglog10 = -log10(pmax(padj, 1e-300)),
         class = case_when(padj < .05 & log2FC >  1 ~ "Up in tumor",
                           padj < .05 & log2FC < -1 ~ "Down in tumor",
                           TRUE ~ "Not significant"))

lab <- de %>%
  filter(class != "Not significant") %>%
  group_by(class) %>%
  arrange(padj, desc(abs(log2FC)), .by_group = TRUE) %>%
  slice_head(n = 10) %>%
  ungroup()

n_up   <- sum(de$class == "Up in tumor")
n_down <- sum(de$class == "Down in tumor")

p <- ggplot(de, aes(log2FC, neglog10, color = class)) +
  geom_point(size = .6, alpha = .6) +
  geom_text_repel(data = lab, aes(label = gene_name), color = "black",
                  size = 3, max.overlaps = 40, min.segment.length = 0) +
  scale_color_manual(values = c("Up in tumor" = "#c0392b",
                                "Down in tumor" = "#2c6fbb",
                                "Not significant" = "grey70")) +
  geom_vline(xintercept = c(-1, 1), linetype = 2) +
  geom_hline(yintercept = -log10(.05), linetype = 2) +
  labs(title = "Paired DESeq2: LUAD tumor vs matched normal (58 pairs)",
       subtitle = sprintf("%d up, %d down (FDR < 0.05, |log2FC| > 1); labels = 10 most significant each way",
                          n_up, n_down),
       x = "log2 fold change (tumor / normal)", y = "-log10(FDR)", color = NULL) +
  theme_bw()
ggsave("results/figures/volcano.png", p, width = 8, height = 6, dpi = 300)
message("Saved results/figures/volcano.png")
