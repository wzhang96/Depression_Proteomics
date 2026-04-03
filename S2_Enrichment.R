

library(clusterProfiler)
library(org.Hs.eg.db)
library(ReactomePA)


background = read.csv("background.csv")
background_df = bitr(background, fromType="SYMBOL", toType="ENTREZID", OrgDb = "org.Hs.eg.db")


gene = read.csv("increase.csv", stringsAsFactors = F)

gene_df = bitr(gene[, 2], 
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


###### ReactomePA ######
enrich_RPA = enrichPathway(gene = gene_df$ENTREZID,
                           universe = background_df$ENTREZID,
                           organism = "human",
                           pAdjustMethod = 'BH',
                           pvalueCutoff = 1,
                           qvalueCutoff = 1,
                           readable = T)

enrich_RPA_df = data.frame(enrich_RPA)



gene = read.csv("decrease.csv", stringsAsFactors = F)

gene_df = bitr(gene[, 2], 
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


###### ReactomePA ######
enrich_RPA = enrichPathway(gene = gene_df$ENTREZID,
                           universe = background_df$ENTREZID,
                           organism = "human",
                           pAdjustMethod = 'BH',
                           pvalueCutoff = 1,
                           qvalueCutoff = 1,
                           readable = T)

enrich_RPA_df = data.frame(enrich_RPA)

