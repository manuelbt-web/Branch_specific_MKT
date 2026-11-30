suppressPackageStartupMessages(library(tidyverse)); R <- jsonlite::fromJSON("functional/interpro/raw/records.json")
d <- map_dfr(list.files("expression/results/de", full.names=TRUE), function(f) readRDS(f) %>% mutate(ex=basename(f)))
k <- setNames(paste(R$sp,R$gene), str_remove(R$wheat,"[.][0-9]+$"))
d %>% filter(id %in% names(k), !is.na(padj), padj<.05, abs(log2FoldChange)>.5, ex %in% c("fusarium.rds","powdery_mildew.rds","PAMP.rds","septoria.rds")) %>% transmute(gene=k[id],condition,lfc=round(log2FoldChange,1),padj=signif(padj,2)) %>% arrange(gene) %>% as.data.frame() %>% print()
