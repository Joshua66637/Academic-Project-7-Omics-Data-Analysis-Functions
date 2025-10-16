#The files containing the functions and the datasets should be in the current working directory

source("Omic_Functions.R") #Sourcing Functions

required_Libs() #Loading Libraries
library(org.Hs.eg.db)

#Loading Datasets
anno = read.table("Human_Background_GRCh38.p13.csv", header=TRUE, row.names=1, sep= "\t")
ss = read.table("sample_sheet.csv", header=TRUE, row.names=1, sep= "\t")
em = read.table("em.csv", header=TRUE, row.names=1, sep= "\t")
De_Sen_Prolif = read.table("DE_Senes_vs_Prolif.csv", header=TRUE, row.names=1, sep= "\t")
De_SenMtd_Sen = read.table("DE_Senes_MtD_vs_Senes.csv", header=TRUE, row.names=1, sep= "\t")

#Slight Adjustments to table as required by functions
anno = anno[, c("CHROMOSOME", "START", "STOP", "SYMBOL", "BIOTYPE")]

### Single DE Table Analysis ###

#Building master tables and reordering and scaling em
Master_Sen_Prolif = master_from_1de(De_Sen_Prolif, em, anno, padj_threshold = 0.001, log2fold_threshold = 2)
em_Sen_Prolif = Master_Sen_Prolif[,c(colnames(em))]
em_Sen_Prolif_scaled = na.omit(data.frame(t(scale(t(em_Sen_Prolif)))))

Master_SenMtd_Sen = master_from_1de(De_SenMtd_Sen, em, anno, padj_threshold = 0.001, log2fold_threshold = 2)
em_SenMtd_Sen = Master_SenMtd_Sen[,c(colnames(em))]
em_SenMtd_Sen_scaled = na.omit(data.frame(t(scale(t(em_SenMtd_Sen)))))

#Sample Quality Checking Via Density Plot
Density = plot_Density(em_Sen_Prolif, ss)
Density
emf("Density.emf", height = 6.5, width = 13) #Saving as EMF
print(Density)
dev.off()


#Checking for differences among the groups and their replicates using PCA
pca = plot_PCA(em_Sen_Prolif_scaled, ss)
pca
emf("pca.emf", height = 6.64, width = 7.58)
print(pca)
dev.off()

### Analysis of Senescent vs Proliferating Cells ###

#Finding Significantly Different Genes between Senescent vs Proliferating Cells using Volcano Plot
Volcano_Sen_Prolif = plot_Volcano(Master_Sen_Prolif, padj_threshold = 0.001, log2fold_threshold = 2, sig_label = 10, comparison = "Senescent vs Proliferating Cells")
Volcano_Sen_Prolif
emf("Volcano_Sen_Prolif.emf", height = 9.5, width = 9.5)
print(Volcano_Sen_Prolif)
dev.off()

#Checking if the experimental power is enough to show believable differences using MA plot
MAPlot_Sen_Prolif = plot_MA(Master_Sen_Prolif, padj_threshold = 0.001, log2fold_threshold = 2, comparison = "Senescent vs Proliferating Cells")
MAPlot_Sen_Prolif
emf("MAPlot_Sen_Prolif.emf", height = 6.5, width = 13)
print(MAPlot_Sen_Prolif)
dev.off()

#Heatmap of all Significant Genes
Heat_Sen_Prolif = plot_Heatmap(em_Sen_Prolif_scaled[Master_Sen_Prolif$reg != "Insignificant",], ss, comparison = "Senescent vs Proliferating Cells")
Heat_Sen_Prolif
emf("Heat_Sen_Prolif.emf", height = 6.5, width = 13)#Saving Heatmap and Rug
print(Heat_Sen_Prolif[2])
dev.off()

emf("Rug_Sen_Prolif.emf", height = 6.5, width = 13)
print(Heat_Sen_Prolif[1])
dev.off()

#Faceted Box Plot of Top 10 most significant genes to observe their change
genelist_Sen_Prolif = Master_Sen_Prolif$gene[1:10]
facetbox_Sen_Prolif =  plot_FacetBox(em_Sen_Prolif_scaled, ss, genelist_Sen_Prolif, comparison = "Senescent vs Proliferating Cells")
facetbox_Sen_Prolif
emf("facetbox_Sen_Prolif.emf", height = 5.5, width = 17)
print(facetbox_Sen_Prolif)
dev.off()

#Analysis of Significant Genes

#Over Representation Analysis
sig_Sen_Prolif_entrez = bitr(row.names(Master_Sen_Prolif)[Master_Sen_Prolif$reg != "Insignificant"], fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
ora_Sen_Prolif = OraWay(sig_Sen_Prolif_entrez$ENTREZID, "H", em_Sen_Prolif_scaled, ss)
ora_Sen_Prolif #Returns a variety of plots heatmap, barplot etc
emf("Heatora_Sen_Prolif.emf", height = 6.5, width = 13)
print(ora_Sen_Prolif[3][2])
dev.off()

emf("Rugora_Sen_Prolif.emf", height = 6.5, width = 13)
print(ora_Sen_Prolif[3][1])
dev.off()

emf("barplotora_Sen_Prolif.emf", height = 6.5, width = 13)
print(ora_Sen_Prolif[5])
dev.off()

emf("goplotora_Sen_Prolif.emf", height = 6.5, width = 13)
print(ora_Sen_Prolif[7])
dev.off()

#Geneset Enrichment Analysis
gsea_Sen_Prolif = gsea_Analysis(Master_Sen_Prolif[Master_Sen_Prolif$reg != "Insignificant",], "H", comparison = "Senescent vs Proliferating Cells")
gsea_Sen_Prolif
emf("gsea_Sen_Prolif.emf", height = 5.6, width = 8.8) #Saving Ridgeplot
print(gsea_Sen_Prolif)
dev.off()

### Analysis of Mitochondria Depleted Senescent Cells vs Normal Senescent Cells containing Mitochondria ###

#Finding Significantly Different Genes between Senescent Mito Depleted vs Normal Senescent Cells by Volcano Plot
Volcano_SenMtd_Sen = plot_Volcano(Master_SenMtd_Sen, padj_threshold = 0.001, log2fold_threshold = 2, sig_label = 13, comparison = "Senescent Mito Depleted vs Normal Senescent Cells")
Volcano_SenMtd_Sen
emf("Volcano_SenMtd_Sen.emf", height = 9.72, width = 9.58)
print(Volcano_SenMtd_Sen)
dev.off()

#Checking if the experimental power is enough to show believable differences byt MA Plot
MAPlot_SenMtd_Sen = plot_MA(Master_SenMtd_Sen, padj_threshold = 0.001, log2fold_threshold = 2, comparison = "Senescent Mito Depleted vs Normal Senescent Cells")
MAPlot_SenMtd_Sen
emf("MAPlot_SenMtd_Sen.emf", height=6.5, width = 13)
print(MAPlot_SenMtd_Sen)
dev.off()

#Heatmap of Significant Genes
Heat_SenMtd_Sen = plot_Heatmap(em_SenMtd_Sen_scaled[Master_SenMtd_Sen$reg != "Insignificant",], ss, comparison = "Senescent Mito Depleted vs Normal Senescent Cells")
Heat_SenMtd_Sen
emf("Heat_SenMtd_Sen.emf", height = 6.5, width = 13)
print(Heat_SenMtd_Sen[2])
dev.off()

emf("Rug_SenMtd_Sen.emf", height = 6.5, width = 13)
print(Heat_SenMtd_Sen[1])
dev.off()

#Facted Box Plot of Top 10 most significant genes to observe their change
genelist_SenMtd_Sen = Master_SenMtd_Sen$gene[1:10]
facetbox_SenMtd_Sen =  plot_FacetBox(em_SenMtd_Sen_scaled, ss, genelist_SenMtd_Sen, comparison = "Senescent Mito Depleted vs Normal Senescent Cells")
facetbox_SenMtd_Sen
emf("facetbox_SenMtd_Sen.emf", height = 5.5, width = 17)
print(facetbox_SenMtd_Sen)
dev.off()

#Analysis of Significant Genes

#Over Representation Analysis
sig_SenMtd_Sen_entrez = bitr(row.names(Master_SenMtd_Sen)[Master_SenMtd_Sen$reg != "Insignificant"], fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
ora_SenMtd_Sen = OraWay(sig_SenMtd_Sen_entrez$ENTREZID, "H", em_SenMtd_Sen_scaled, ss)
ora_SenMtd_Sen
emf("Heatora_SenMtd_Sen.emf", height = 6.5, width = 13)
print(ora_SenMtd_Sen[3][2])
dev.off()

emf("Rugora_SenMtd_Sen.emf", height = 6.5, width = 13)
print(ora_SenMtd_Sen[3][1])
dev.off()

emf("barplotora_SenMtd_Sen.emf", height = 6.5, width = 13)
print(ora_SenMtd_Sen[5])
dev.off()

emf("goplotora_SenMtd_Sen.emf", height = 6.5, width = 13)
print(ora_SenMtd_Sen[7])
dev.off()

#Geneset Enrichment Analysis
gsea_SenMtd_Sen = gsea_Analysis(Master_SenMtd_Sen[Master_SenMtd_Sen$reg != "Insignificant",], "H", comparison = "Senescent Mito Depleted vs Normal Senescent Cells")
gsea_SenMtd_Sen
emf("gsea_SenMtd_Sen.emf", height = 8, width = 13)
print(gsea_SenMtd_Sen)
dev.off()

#### Analysis using two DE gene tables ####

#Building master table and reordering and scaling the em table
master_Sen_Prolif_Mtd = master_from_2de(De_Sen_Prolif, De_SenMtd_Sen, em, anno, de1suffix = "Sen_vs_Pro", de2suffix = "Sen_vs_SenMtd", padj_threshold = 0.001, log2fold_threshold = 2)
sig = row.names(subset(master_Sen_Prolif_Mtd, master_Sen_Prolif_Mtd$reg.Sen_vs_Pro != "Insignificant"
                       | master_Sen_Prolif_Mtd$reg.Sen_vs_SenMtd != "Insignificant"))
em = master_Sen_Prolif_Mtd[,c(colnames(em))]
em_scaled = na.omit(data.frame(t(scale(t(em)))))

#Venn Diagram

SenPro_up = row.names(subset(master_Sen_Prolif_Mtd, master_Sen_Prolif_Mtd$reg.Sen_vs_Pro == "Upregulated"))
SenMtd_up = row.names(subset(master_Sen_Prolif_Mtd, master_Sen_Prolif_Mtd$reg.Sen_vs_SenMtd == "Upregulated"))
SenPro_down = row.names(subset(master_Sen_Prolif_Mtd, master_Sen_Prolif_Mtd$reg.Sen_vs_Pro == "Downregulated"))
SenMtd_down = row.names(subset(master_Sen_Prolif_Mtd, master_Sen_Prolif_Mtd$reg.Sen_vs_SenMtd == "Downregulated"))

#Venn is not in a function since it is difficult to adjust labels via parameters
venn_data = list(SenPro_Up = SenPro_up, SenMtd_Up = SenMtd_up, SenPro_Down = SenPro_down, SenMtd_Down = SenMtd_down)
venn_Sen_Prolif_Mtd = plot(euler (venn_data, shape = "ellipse"), quantities = TRUE)
venn_Sen_Prolif_Mtd
emf("venn_Sen_Prolif_Mtd.emf", height = 6.5, width = 13)
print(venn_Sen_Prolif_Mtd)
dev.off()

#Other Comparative Measure such as Fold vs Fold and Correlation
Comparative = comparative_Plots(TwoDEmaster =  master_Sen_Prolif_Mtd, colsuffix1 = "Sen_vs_Pro", colsuffix2 = "Sen_vs_SenMtd")
Comparative
emf("fvf_Sen_Prolif_Mtd.emf", height = 6.5, width = 13)
print(Comparative[1])
dev.off()

#Heatmap of All Significant Genes in Either Comparison
Heat_Sen_Prolif_Mtd = plot_Heatmap(em_scaled[sig,], ss, comparison = "Prolif vs Senescent vs Mt depleted Senescent")
Heat_Sen_Prolif_Mtd
emf("Heat_Sen_Prolif_Mtd.emf", height = 6.5, width = 13)
print(Heat_Sen_Prolif_Mtd[2])
dev.off()

emf("Rugora_Sen_Prolif_Mtd.emf", height = 6.5, width = 13)
print(Heat_Sen_Prolif_Mtd[1])
dev.off()

#Metagene Plot for significant genes
Metagene_Sen_Prolif_Mtd = plot_MetaBox(em_scaled, ss, sig, comparison = "Prolif vs Senescent vs Mt depleted Senescent")
Metagene_Sen_Prolif_Mtd
emf("Metagene_Sen_Prolif_Mtd.emf", height = 6.5, width = 13)
print(Metagene_Sen_Prolif_Mtd)
dev.off()

#Analysis of Significant Genes

#Over Representation Analysis
sig_Sen_Prolif_Mtd_entrez = bitr(sig, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
ora_Sen_Prolif_Mtd = OraWay(sig_Sen_Prolif_Mtd_entrez$ENTREZID, "H", em_scaled, ss)
ora_Sen_Prolif_Mtd
emf("Heatora_Sen_Prolif_Mtd.emf", height = 6.5, width = 13)
print(ora_Sen_Prolif_Mtd[3][2])
dev.off()

emf("Rugora_Sen_Prolif_Mtd.emf", height = 6.5, width = 13)
print(ora_Sen_Prolif_Mtd[3][1])
dev.off()

emf("barplotora_Sen_Prolif_Mtd.emf", height = 11.7, width = 9)
print(ora_Sen_Prolif_Mtd[5])
dev.off()

emf("goplotora_Sen_Prolif_Mtd.emf", height = 6.5, width = 13)
print(ora_Sen_Prolif_Mtd[7])
dev.off()

#### Signature Analysis via Heatmap Metagene and ORA####

#Sig1
signat_up_up = row.names(subset(master_Sen_Prolif_Mtd, master_Sen_Prolif_Mtd$reg.Sen_vs_Pro == "Upregulated"
                                & master_Sen_Prolif_Mtd$reg.Sen_vs_SenMtd == "Upregulated"))

heat_up_up = plot_Heatmap(em_scaled[signat_up_up,], ss, comparison = "Genes upregulated by both Senscence and Mito Depletion")
emf("heat_up_up.emf", height = 6.5, width = 13)
print(heat_up_up[2])
dev.off()

emf("Rug_up_up.emf", height = 6.5, width = 13)
print(heat_up_up[1])
dev.off()

metagene_up_up = plot_MetaBox(em_scaled, ss, signat_up_up, comparison = "Genes upregulated by both Senscence and Mito Depletion")
emf("Metagene_up_up.emf", height = 6.5, width = 13)
print(metagene_up_up)
dev.off()

signat_up_up_entrez = bitr(signat_up_up, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
ora_up_up = OraWay(signat_up_up_entrez$ENTREZID, "H", em_scaled, ss) #Too few genes

#Sig2
signat_up_down = row.names(subset(master_Sen_Prolif_Mtd, master_Sen_Prolif_Mtd$reg.Sen_vs_Pro == "Upregulated"
                                & master_Sen_Prolif_Mtd$reg.Sen_vs_SenMtd == "Downregulated"))

heat_up_down = plot_Heatmap(em_scaled[signat_up_down,], ss, comparison = "Genes upregulated by Senescence and downregulated by Mito Depletion")
emf("heat_up_down.emf", height = 6.5, width = 13)
print(heat_up_down[2])
dev.off()

emf("Rug_up_down.emf", height = 6.5, width = 13)
print(heat_up_down[1])
dev.off()

metagene_up_down = plot_MetaBox(em_scaled, ss, signat_up_down, comparison = "Genes upregulated by Senescence and downregulated by Mito Depletion")
emf("Metagene_up_down.emf", height = 6.5, width = 13)
print(metagene_up_down)
dev.off()

signat_up_down_entrez = bitr(signat_up_down, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
ora_up_down = OraWay(signat_up_down_entrez$ENTREZID, "H", em_scaled, ss)
emf("Heatora_up_down.emf", height = 6.5, width = 13)
print(ora_up_down[3][2])
dev.off()

emf("Rugora_up_down.emf", height = 6.5, width = 13)
print(ora_up_down[3][1])
dev.off()

emf("barplotora_up_down.emf", height = 6.5, width = 13)
print(ora_up_down[5])
dev.off()

emf("goplotora_up_down.emf", height = 6.5, width = 13)
print(ora_up_down[7])
dev.off()

#Sig3
signat_down_up = row.names(subset(master_Sen_Prolif_Mtd, master_Sen_Prolif_Mtd$reg.Sen_vs_Pro == "Downregulated"
                                & master_Sen_Prolif_Mtd$reg.Sen_vs_SenMtd == "Upregulated"))

heat_down_up = plot_Heatmap(em_scaled[signat_down_up,], ss, comparison = "Genes downregulated by Senescence and upregulated by Mito Depletion")
emf("heat_down_up.emf", height = 6.5, width = 13)
print(heat_down_up[2])
dev.off()

emf("Rug_down_up.emf", height = 6.5, width = 13)
print(heat_down_up[1])
dev.off()

metagene_down_up = plot_MetaBox(em_scaled, ss, signat_down_up, comparison = "Genes downregulated by Senescence and upregulated by Mito Depletion")
emf("Metagene_down_up.emf", height = 6.5, width = 13)
print(metagene_down_up)
dev.off()

signat_down_up_entrez = bitr(signat_down_up, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
ora_down_up = OraWay(signat_down_up_entrez$ENTREZID, "H", em_scaled, ss) #Too few genes

#Sig4
signat_down_down = row.names(subset(master_Sen_Prolif_Mtd, master_Sen_Prolif_Mtd$reg.Sen_vs_Pro == "Downregulated"
                                & master_Sen_Prolif_Mtd$reg.Sen_vs_SenMtd == "Downregulated"))

heat_down_down = plot_Heatmap(em_scaled[signat_down_down,], ss, comparison = "Genes upregulated by both Senscence and Mito Depletion")
emf("heat_down_down.emf", height = 6.5, width = 13)
print(heat_down_down[2])
dev.off()

emf("Rug_down_up.emf", height = 6.5, width = 13)
print(heat_down_down[1])
dev.off()

metagene_down_down = plot_MetaBox(em_scaled, ss, signat_down_down, comparison = "Genes upregulated by both Senscence and Mito Depletion")
emf("Metagene_down_down.emf", height = 6.5, width = 13)
print(metagene_down_down)
dev.off()

signat_down_down_entrez = bitr(signat_down_down, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
ora_down_down = OraWay(signat_down_down_entrez$ENTREZID, "H", em_scaled, ss) #Too few genes
