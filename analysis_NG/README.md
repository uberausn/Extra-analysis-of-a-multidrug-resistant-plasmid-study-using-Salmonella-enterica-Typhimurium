
---
title: "final-project-plots"
output: html_document
date: "2026-12-09"
---

```{r setup, include=FALSE}
knitr::opts_chunk$set(echo = TRUE)
```


```{r}
library(readxl)
library(dplyr)
library(tidyr)
```

```{r}
setwd("/projectnb/bf527/students/ngalarza/final_project")
xlsx_file <- "msystems.01197-24-s0002.xlsx"
```

# Read the excel file, remove titles

```{r}
# rows 1-2 are titles, row 3 says "gene", data starts at row 4.
read_mutation_sheet <- function(sheet_name) {
  group_names <- as.character(
    read_excel(xlsx_file, sheet = sheet_name, range = cell_rows(2), col_names = FALSE)
  )
  df <- read_excel(xlsx_file, sheet = sheet_name, skip = 3, col_names = FALSE)
  names(df) <- c("gene", group_names[-1])

  df %>%
    filter(!is.na(gene), !is.na(.data[[names(df)[2]]])) %>%  # drop the footnote row
    distinct()                                                  # drop identical rows (yrbC)
}

s8 <- read_mutation_sheet("supplement data8")  # mono-drug groups
s9 <- read_mutation_sheet("supplement data9")  # combination and no-drug groups

dim(s8); dim(s9)
head(s8)
head(s9)
```
## Combine into one long table

```{r long-table}

to_long <- function(df, dataset_label) {
  df %>%
    pivot_longer(-gene, names_to = "group", values_to = "n_clones") %>%
    filter(n_clones > 0) %>%                 # keep only genes actually mutated in that group
    mutate(dataset = dataset_label)
}

mutations <- bind_rows(
  to_long(s8, "mono-drug (S8)"),
  to_long(s9, "combination/no-drug (S9)")
)

# Sanity checks
dim(mutations)
table(mutations$group)                        # number of mutated genes per group
n_distinct(mutations$gene)                    # unique genes across all groups
sum(startsWith(unique(mutations$gene), "STM14_"))   # genes given as locus tags

# arcA and manA should appear in several groups
mutations %>% filter(gene %in% c("arcA", "manA")) %>% arrange(gene, group)
```

# Which genes are mutated in more than one group?

```{r overlap}
gene_summary <- mutations %>%
  group_by(gene) %>%
  summarise(
    n_groups     = n_distinct(group),   # in how many treatment groups the gene is mutated
    total_clones = sum(n_clones),       # total number of mutated clones across groups
    groups       = paste(sort(unique(group)), collapse = ", ")
  ) %>%
  arrange(desc(n_groups), desc(total_clones))

# How many genes are mutated in 1, 2, 3 ... groups?
table(gene_summary$n_groups)

barplot(table(gene_summary$n_groups),
        xlab = "Number of treatment groups where the gene is mutated",
        ylab = "Number of genes",
        main = "Most mutated genes are specific to one treatment")

# The recurrent genes (in 3 or more groups)
gene_summary %>% filter(n_groups >= 3) %>% select(gene, n_groups, total_clones, groups)

# Genes present in both datasets (S8 and S9)
shared_s8_s9 <- intersect(s8$gene, s9$gene)
length(shared_s8_s9)
shared_s8_s9
```

## Export gene lists for STRING
Save a text file containing the genes for each group, and another one containing all of them.

```{r export-lists}
dir.create("gene_lists", showWarnings = FALSE)

# One list per treatment group
for (g in unique(mutations$group)) {
  genes <- mutations %>% filter(group == g) %>% pull(gene)
  writeLines(genes, file.path("gene_lists", paste0(g, ".txt")))
}

# All genes pooled (385 unique genes)
writeLines(unique(mutations$gene), file.path("gene_lists", "all_genes.txt"))

# Check
list.files("gene_lists")
length(readLines("gene_lists/No-drug group.txt"))   # expected: 43
```

```{r}
cat(unique(mutations$gene), sep = "\n")
```
# Separate colistin-related groups from the rest

```{r split-cs}
# Groups that include colistin: CS0.125, CS8, CTX-CS, CIP-CS, CTX-CIP-CS
cs_groups <- unique(mutations$group[grepl("CS", mutations$group)])
cs_groups

genes_cs    <- mutations %>% filter(group %in% cs_groups)  %>% pull(gene) %>% unique()
genes_no_cs <- mutations %>% filter(!group %in% cs_groups) %>% pull(gene) %>% unique()

length(genes_cs)       # expected: 178
length(genes_no_cs)    # expected: 225
length(intersect(genes_cs, genes_no_cs))   # expected: 18

writeLines(genes_cs,    "gene_lists/colistin_groups.txt")
writeLines(genes_no_cs, "gene_lists/no_colistin_groups.txt")

cat(genes_no_cs, sep = "\n")
```

```{r}
cat(readLines("gene_lists/No-drug group.txt"), sep = "\n")
```

# Summary figure of key genes

```{r key-genes-figure}
library(ggplot2)

key_genes <- c("arcA", "arcB", "manA", "yciM", "flhC", "wcaE", "cysN", "gyrA", "basS", "pagP")
group_order <- c("No-drug group", "CIP0.001", "CIP0.06", "CS0.125", "CS8",
                 "CTX0.125", "CTX8", "CTX-CIP", "CTX-CS", "CIP-CS", "CTX-CIP-CS")

plot_df <- expand_grid(gene = key_genes, group = group_order) %>%
  left_join(mutations %>% select(gene, group, n_clones), by = c("gene", "group")) %>%
  mutate(n_clones = replace_na(n_clones, 0),
         gene  = factor(gene,  levels = rev(key_genes)),
         group = factor(group, levels = group_order))

ggplot(plot_df, aes(x = group, y = gene, fill = n_clones)) +
  geom_tile(color = "white") +
  geom_text(aes(label = ifelse(n_clones > 0, n_clones, "")), size = 3) +
  scale_fill_gradient(low = "grey95", high = "firebrick", name = "Mutated\nclones") +
  labs(x = "Treatment group", y = NULL,
     title = "arcA is mutated in nearly all treatments; manA mostly without drug or in combinations",
     subtitle = "Other recurrent genes follow the drug (colistin: yciM, basS, pagP; ciprofloxacin: gyrA)") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
```
```


```




```

