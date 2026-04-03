

library(clusterProfiler)
library(org.Hs.eg.db)
library(ReactomePA)


background = read.csv("background.csv")
background_df = bitr(background, fromType="SYMBOL", toType="ENTREZID", OrgDb = "org.Hs.eg.db")


gene = read.csv("increase.csv", stringsAsFactors = F)

enrich_list = list()

for (i in c(1:3)) {
  
  enrich_subtype = list()
  
  print(i)
  
  gene_df = bitr(gene[gene[, 1] == i, 2], 
                 fromType="SYMBOL", toType="ENTREZID", OrgDb = "org.Hs.eg.db")
  
  ###### GO ######
  enrich_go = enrichGO(gene = gene_df$ENTREZID,
                       universe = background_df$ENTREZID,
                       OrgDb = 'org.Hs.eg.db',
                       ont = 'ALL',
                       pAdjustMethod = 'BH',
                       pvalueCutoff = 1,
                       qvalueCutoff = 1,
                       readable = T)
  enrich_go_df = data.frame(enrich_go)
  enrich_go_simplified = simplify(enrich_go, cutoff = 0.7, by = "p.adjust", select_fun = min)
  enrich_go_simplified_df = data.frame(enrich_go_simplified)
  enrich_subtype[[1]] = enrich_go_df
  enrich_subtype[[2]] = enrich_go_simplified_df
 
  
  ###### KEGG ######
  enrich_kegg = enrichKEGG(gene = gene_df$ENTREZID,
                           universe = background_df$ENTREZID,
                           organism = 'hsa',
                           keyType = 'kegg',
                           pAdjustMethod = 'BH',
                           pvalueCutoff = 1,
                           qvalueCutoff = 1)
  enrich_kegg = setReadable(enrich_kegg,
                            OrgDb = "org.Hs.eg.db",
                            keyType = "ENTREZID")
  enrich_kegg_df = data.frame(enrich_kegg)
  enrich_subtype[[3]] = enrich_kegg_df
  
  
  ###### ReactomePA ######
  enrich_RPA = enrichPathway(gene = gene_df$ENTREZID,
                             universe = background_df$ENTREZID,
                             organism = "human",
                             pAdjustMethod = 'BH',
                             pvalueCutoff = 1,
                             qvalueCutoff = 1,
                             readable = T)
  
  enrich_RPA_df = data.frame(enrich_RPA)
  enrich_subtype[[4]] = enrich_RPA_df
  
  enrich_list[[i]] = enrich_subtype
  
}



gene = read.csv("decrease.csv", stringsAsFactors = F)

enrich_list = list()

for (i in c(1:3)) {
  
  enrich_subtype = list()
  
  print(i)
  
  gene_df = bitr(gene[gene[, 1] == i, 2], 
                 fromType="SYMBOL", toType="ENTREZID", OrgDb = "org.Hs.eg.db")
  
  ###### GO ######
  enrich_go = enrichGO(gene = gene_df$ENTREZID,
                       universe = background_df$ENTREZID,
                       OrgDb = 'org.Hs.eg.db',
                       ont = 'ALL',
                       pAdjustMethod = 'BH',
                       pvalueCutoff = 1,
                       qvalueCutoff = 1,
                       readable = T)
  enrich_go_df = data.frame(enrich_go)
  enrich_go_simplified = simplify(enrich_go, cutoff = 0.7, by = "p.adjust", select_fun = min)
  enrich_go_simplified_df = data.frame(enrich_go_simplified)
  enrich_subtype[[1]] = enrich_go_df
  enrich_subtype[[2]] = enrich_go_simplified_df
  
  
  ###### KEGG ######
  enrich_kegg = enrichKEGG(gene = gene_df$ENTREZID,
                           universe = background_df$ENTREZID,
                           organism = 'hsa',
                           keyType = 'kegg',
                           pAdjustMethod = 'BH',
                           pvalueCutoff = 1,
                           qvalueCutoff = 1)
  enrich_kegg = setReadable(enrich_kegg,
                            OrgDb = "org.Hs.eg.db",
                            keyType = "ENTREZID")
  enrich_kegg_df = data.frame(enrich_kegg)
  enrich_subtype[[3]] = enrich_kegg_df
  
  
  ###### ReactomePA ######
  enrich_RPA = enrichPathway(gene = gene_df$ENTREZID,
                             universe = background_df$ENTREZID,
                             organism = "human",
                             pAdjustMethod = 'BH',
                             pvalueCutoff = 1,
                             qvalueCutoff = 1,
                             readable = T)
  
  enrich_RPA_df = data.frame(enrich_RPA)
  enrich_subtype[[4]] = enrich_RPA_df
  
  enrich_list[[i]] = enrich_subtype
  
}
