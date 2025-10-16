
required_Libs = function()
{
  #' Function to load the libraries required by the other functions

  library(ggplot2)
  library(gridExtra)
  library(ggthemes)
  library(ggfortify)
  library(ggrepel)
  library(reshape2)
  library(viridis)
  library(viridisLite)
  library(eulerr)
  library(amap)
  library(scales)
  library(clusterProfiler)
  library(STRINGdb)
  library(ggridges)
  library(devEMF)
}

master_from_1de = function(de, em, anno, padj_threshold = 0.05, log2fold_threshold = 1,
                           colname_of_rownames = "Ensemble ID")
{
  #' Function to make a master table from 1 differential gene table

  #Standardise Columns and rows
  colnames(de) = c("log2fold", "p", "p.adj")
  colnames(anno) = c("chromosome","start","stop","gene","type")

  #Merge the datasets
  master = merge(anno, em, by.x=0, by.y=0)
  master = merge(master, de, by.x = "Row.names", by.y = 0)
  rownames(master) = master$gene
  colnames(master)[1] = colname_of_rownames #"Ensemble ID"

  master = na.omit(master) #Delete NA

  #Sorting by pvalue
  sorted_order = order(master[,"p"], decreasing=FALSE)
  master = master[sorted_order,]

  #Adding Mean Expression Column
  master$mean_exp = rowMeans(master[,c(colnames(em))])
  master$mlog10p.adj = -log10(master$p.adj)

  #Add Directionality Column
  master$reg = factor(ifelse(master$p.adj < padj_threshold & abs(master$log2fold) > log2fold_threshold,
                                   ifelse(master$log2fold > log2fold_threshold, "Upregulated", "Downregulated"),"Insignificant"))

  return(master)
}

master_from_2de = function(de1, de2, em, anno, de1suffix = "1", de2suffix = "2",
                           padj_threshold = 0.05, log2fold_threshold = 1, colname_of_rownames = "Ensemble ID")
{
  #' Function to make a master table from 2 differential gene tables

  #Add Directionality Columns
  de1$reg = factor(ifelse(de1$p.adj < padj_threshold & abs(de1$log2fold) > log2fold_threshold,
                            ifelse(de1$log2fold > log2fold_threshold, "Upregulated", "Downregulated"),"Insignificant"))

  de2$reg = factor(ifelse(de2$p.adj < padj_threshold & abs(de2$log2fold) > log2fold_threshold,
                            ifelse(de2$log2fold > log2fold_threshold, "Upregulated", "Downregulated"),"Insignificant"))

  #Merge the datasets
  merge_de = merge(de1, de2, by.x=0, by.y=0, suffixes=c(paste0(".", de1suffix) ,paste0(".", de2suffix)))
  colnames(anno) = c("chromosome","start","stop","gene","type")

  master = merge(anno, em, by.x=0, by.y=0)
  master = merge(master, merge_de, by.x = "Row.names", by.y = "Row.names")
  rownames(master) = master$gene
  colnames(master)[1] = colname_of_rownames #"Ensemble ID"
  master = na.omit(master)

  #Add column to compare gene variation
  master$compare = factor(ifelse(master[[paste0("reg.", de1suffix)]] == master[[paste0("reg.", de2suffix)]], "Vary Similarly", "Vary Differently"))
  return(master)
}

plot_Density = function(em_symbols, ss)
{
  #' Function to make a density plot

  em.m = melt(em_symbols)
  em.m$group = ss$SAMPLE_GROUP[em.m$variable]

  densityPlot = ggplot(em.m, aes(x = log10(em.m$value + 0.00001)))+

    geom_density(aes(fill = em.m$group), alpha= 0.8)+
    scale_fill_manual(values =  viridis_pal(option = "H")(length(unique(ss$SAMPLE_GROUP))), labels = c(sort(unique(ss$SAMPLE_GROUP))), name = "")+

    xlab(paste0("Gene Expression"))+
    ylab(paste0("Density"))+
    ggtitle("Density Plot")+
    facet_wrap(~variable, ncol = 3)+

    theme_few()+
    theme(legend.position = "bottom",
    axis.text = element_text(colour = "black", face = "bold", size = 14),
    axis.title = element_text(colour = "black", face="bold", size = 14),
    strip.text = element_text(face = "bold"),
    panel.border = element_rect(colour = "black", fill=NA, linewidth = 0.75),
    plot.title = element_text(face = "bold"))

  return(densityPlot)
}

plot_PCA = function(em_scaled, ss)
{
  #' Function to conduct principal component analysis

  pca = prcomp(t(as.matrix(sapply(em_scaled, as.numeric))))
  pcaCoord = as.data.frame(pca$x)
  PercVar = as.data.frame(summary(pca)$importance)

  pcaPlot = ggplot(pcaCoord, aes(y= pcaCoord$PC2, x= pcaCoord$PC1))+

    geom_point(aes(colour= ss$SAMPLE_GROUP), alpha= 1.0, size = 3)+
    scale_color_manual(values = viridis_pal(option = "H")(length(unique(ss$SAMPLE_GROUP))), labels = c(sort(unique(ss$SAMPLE_GROUP))), name = "")+

    xlab(paste0("PC1(", as.numeric(PercVar$PC1[2])*100, "%)"))+
    ylab(paste0("PC2(", as.numeric(PercVar$PC2[2])*100, "%)"))+
    ggtitle("PCA Plot")+

    theme_few()+
    theme(legend.position = "bottom",
          axis.text = element_text(colour = "black", face = "bold", size = 14),
          axis.title = element_text(colour = "black", face="bold", size = 14),
          strip.text = element_text(face = "bold"),
          panel.border = element_rect(colour = "black", fill=NA, linewidth = 0.75),
          plot.title = element_text(face = "bold"))

  return(pcaPlot)
}

plot_Volcano = function(master_table, padj_threshold = 0.05, log2fold_threshold = 1, sig_label = 10, comparison = NULL)
{
  #' Function to make a volcano plot

  master_table_sig = master_table[1:sig_label,]
  volcanoplot = ggplot(master_table, aes(y= master_table$mlog10p.adj, x= master_table$log2fold))+

  geom_point(aes(colour= master_table$reg), alpha= 0.8 )+
  scale_color_manual(values = c(  "blue","black","red"), labels = c("Downregulated", "Insignificant","Upregulated"), name = "")+

  geom_label_repel(data = master_table_sig,  aes(y = master_table_sig$mlog10p.adj, x= master_table_sig$log2fold,
                  label = master_table_sig$gene, colour = master_table_sig$reg), size = 3,
                  show.legend = FALSE, max.overlaps = 20 )+

  geom_vline(xintercept= -log2fold_threshold, linetype="dashed", colour = "green", linewidth=0.5)+
  geom_vline(xintercept= log2fold_threshold, linetype="dashed", colour = "green", linewidth=0.5)+
  geom_hline(yintercept=-log10(padj_threshold), linetype="dashed", colour = "green", linewidth =0.5)+

  xlab("log2fold")+
  ylab("-log10(p adj)")+
  ggtitle("Volcano Plot")+
  labs(caption = comparison)+

  theme_few()+
    theme(legend.position = "bottom",
          axis.text = element_text(colour = "black", face = "bold", size = 14),
          axis.title = element_text(colour = "black", face="bold", size = 14),
          strip.text = element_text(face = "bold"),
          panel.border = element_rect(colour = "black", fill=NA, linewidth = 0.75),
          plot.title = element_text(face = "bold"))

  return(volcanoplot)
}

plot_MA = function(master_table, padj_threshold = 0.05, log2fold_threshold = 1, comparison = NULL)
{
  #' Function to make an MA plots

  MAplot = ggplot(master_table, aes(y= master_table$log2fold, x= log10(master_table$mean_exp)))+
  geom_point(aes(colour= master_table$reg), alpha= 0.4 )+
  scale_color_manual(values = c(  "blue","black","red"), labels = c("Downregulated", "Insignificant","Upregulated"), name = "")+

  geom_hline(yintercept= -log2fold_threshold, linetype="dashed", colour = "green", linewidth=0.5)+
  geom_hline(yintercept= log2fold_threshold, linetype="dashed", colour = "green", linewidth=0.5)+

  xlab("log10(Mean Expression)")+
  ylab("log2fold")+
  ggtitle("MA Plot")+
  labs(caption = comparison)+

  theme_few()+
    theme(legend.position = "bottom",
          axis.text = element_text(colour = "black", face = "bold", size = 14),
          axis.title = element_text(colour = "black", face="bold", size = 14),
          strip.text = element_text(face = "bold"),
          panel.border = element_rect(colour = "black", fill=NA, linewidth = 0.75),
          plot.title = element_text(face = "bold"))

  return(MAplot)
}

plot_Box = function(em_scaled, ss, gene)
{
  #' Function to make a box plot of a single genes

  boxfeed = merge(ss, t(em_scaled[gene,]), by.x = 0, by.y = 0)
  colnames(boxfeed) = c("Samples","Groups","Gene")

  boxplot = ggplot(boxfeed, aes(y = boxfeed$Gene, x = boxfeed$Groups))+

  geom_boxplot(aes(colour = boxfeed$Groups, fill = boxfeed$Groups), alpha = 0.6)+
  scale_fill_manual(values =  viridis_pal(option = "H")(length(unique(boxfeed$Groups))), labels = c(sort(unique(boxfeed$Groups))), name = "Samples")+
  scale_colour_manual(values =  viridis_pal(option = "H")(length(unique(boxfeed$Groups))), labels = c(sort(unique(boxfeed$Groups))), name = "Samples")+

  geom_jitter(colour = "black", alpha = 0.2)+

  xlab("Sample Groups")+
  ylab("Gene Expression")+
  ggtitle(paste0("Box Plot of ", gene, " Expression vs Sample Groups"))+
  labs(caption = gene, fill = "Sample Groups", colour = "Sample Groups")+

  theme_few()+
  theme(legend.position = "bottom")

  return(boxplot)
}

plot_MetaBox = function(em_scaled, ss, genelist, comparison = "")
{
  #' Function to make a metagene plot from a list of genes

  metagene = data.frame(colMeans(em_scaled[genelist,]))
  boxfeed = merge(ss, metagene, by.x = 0, by.y = 0)
  colnames(boxfeed) = c("Samples","Groups","Gene")

  boxplot = ggplot(boxfeed, aes(y = boxfeed$Gene, x = boxfeed$Groups))+

    geom_boxplot(aes(colour= boxfeed$Groups), fill = "black", alpha= 0.2)+
    scale_colour_manual(values =  viridis_pal(option = "H")(length(unique(boxfeed$Groups))), labels = c(sort(unique(boxfeed$Groups))), name = "")+

    xlab("Sample Groups")+
    ylab("Metagene Score")+
    ggtitle("Box Plot of Metagene Score vs Sample Groups")+
    labs(fill = "", colour = "")+
    labs(caption = comparison)+

    theme_few()+
    theme(legend.position = "bottom",
          axis.text.y = element_text(colour = "black", face = "bold", size = 14),
          axis.text.x = element_text(colour = "black", face = "bold", size = 10),
          axis.title = element_text(colour = "black", face="bold", size = 14),
          strip.text = element_text(face = "bold"),
          panel.border = element_rect(colour = "black", fill=NA, linewidth = 0.75),
          plot.title = element_text(face = "bold"))

  return(boxplot)
}

plot_FacetBox = function(em_scaled, ss, genelist, comparison = "")
{
  #' Function to make a faceted boxplot from a list of geness

  boxlist = merge(ss, t(em_scaled[genelist,]), by.x = 0, by.y = 0)
  colnames(boxlist)[1:2] = c("Samples","Groups")

  boxlist = melt(boxlist)

  boxplot = ggplot(boxlist, aes(y = boxlist$value, x = boxlist$Groups))+

    geom_boxplot(aes(colour= boxlist$Groups), fill = "black", alpha = 0.2)+
    scale_colour_manual(values =  viridis_pal(option = "H")(length(unique(boxlist$Groups))), labels = c(sort(unique(boxlist$Groups))), name = "Samples")+
    facet_wrap(~variable, nrow= 1)+

    xlab("Sample Groups")+
    ylab("Gene Expression")+
    ggtitle("Box Plot of Gene Expression vs Sample Groups")+
    labs(fill = "Sample Groups", colour = "Sample Groups")+
    labs(caption = comparison)+

    theme_few()+
    theme(legend.position = "bottom",
          axis.text.y = element_text(colour = "black", face = "bold", size = 14),
          axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1, colour = "black", face = "bold", size = 10),
          axis.title = element_text(colour = "black", face="bold", size = 14),
          strip.text = element_text(face = "bold"),
          panel.border = element_rect(colour = "black", fill=NA, linewidth = 0.75),
          plot.title = element_text(face = "bold"))

  return(boxplot)
}

comparative_Plots = function(TwoDEmaster, colsuffix1, colsuffix2)
{
  #' Function to do comparative analysis using a master table made from two differential gene tables

  #Fold vs Fold plot

  fvf = ggplot(TwoDEmaster, aes(x= TwoDEmaster[[paste0("log2fold.", colsuffix1)]], y= TwoDEmaster[[paste0("log2fold.", colsuffix2)]])) +
    geom_point(aes(colour = TwoDEmaster$compare))+
    scale_color_manual(values = c( "red", "black"), name = "")+

    xlab(paste0("log2fold values of ", colsuffix1))+
    ylab(paste0("log2fold values of ", colsuffix2))+
    ggtitle(paste0("Fold vs Fold Plot of ", colsuffix1, " vs ",  colsuffix2))+

    theme_few()+
    theme(legend.position = "bottom",
          axis.text = element_text(colour = "black", face = "bold", size = 14),
          axis.title = element_text(colour = "black", face="bold", size = 14),
          strip.text = element_text(face = "bold"),
          panel.border = element_rect(colour = "black", fill=NA, linewidth = 0.75),
          plot.title = element_text(face = "bold"))

  #Correlation

  corr = cor.test(TwoDEmaster[[paste0("log2fold.", colsuffix1)]], TwoDEmaster[[paste0("log2fold.", colsuffix2)]])

  #Hypergeometric test

  sig_1 = row.names(subset(TwoDEmaster,TwoDEmaster[[paste0("reg.", colsuffix1)]] != "Insignificant"))
  sig_2 = row.names(subset(TwoDEmaster,TwoDEmaster[[paste0("reg.", colsuffix2)]] != "Insignificant"))
  sig_both = row.names(subset(TwoDEmaster, TwoDEmaster[[paste0("reg.", colsuffix1)]] != "Insignificant" & TwoDEmaster[[paste0("reg.", colsuffix2)]] != "Insignificant"))

  group1 = length(sig_1)
  group2 = length(sig_2)
  total = nrow(TwoDEmaster)
  overlap = length(sig_both)
  hyper = phyper(overlap-1, group2, total- group2, group1,lower.tail= FALSE)

  results = list(fvf, corr, hyper)
  return(results)
}

plot_Heatmap = function(em_scaled_sig, sample_sheet, Xcluster = FALSE, comparison = "")
{
  #' Function to make a heatmap

  #Melting and parsing data into required form
  hm = as.matrix(em_scaled_sig)
  if(Xcluster)
  {
    hm = t(hm)
  }

  #Clustering and reordering data
  dist = Dist(hm, method="spearman")
  cluster = hclust (dist, method="average")

  dd = as.dendrogram(cluster)
  dd.reorder = reorder(dd,0,FUN="average")
  order = order.dendrogram(dd.reorder)

  hm_clustered = hm[order,]
  hm = melt(hm_clustered)

  hm$group = sample_sheet$SAMPLE_GROUP[hm$Var2]

  heatmap = ggplot(hm, aes(x= hm$Var1, y= hm$Var2))+

    geom_tile(aes(fill = hm$value))+
    scale_fill_gradientn(colours = rev(viridis_pal(option = "G")(8)), name = "Gene Expression") +

    xlab("Genes")+
    ylab("Sample Groups")+
    ggtitle("Heatmap")+
    labs(caption = comparison)+

    theme_few()+
    theme(axis.text.y = element_text(hjust = 0.5, vjust=1, color="cadetblue", face = "bold", size = 14),
          axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1, color="cadetblue", face = "bold", size = 14),
          axis.title.x = element_blank(),
          axis.title.y = element_blank(),
          axis.ticks=element_blank(),
          legend.position = "right",
          plot.title = element_text(face = "bold"))+
    if(nrow(em_scaled_sig) >= 20) #If there are more than 20 genes then do not display their names on the axis
    {
      theme(axis.text.x = element_blank())
    }

  #Rug to go along with the heatmap
  rug = ggplot(hm, aes(y= hm$Var1, x= hm$Var2))+
    geom_tile(aes(y= hm$Var1, x= hm$group, fill = hm$group), linetype="blank") +
    scale_fill_manual(values = (viridis_pal(option = "H")(length(unique(sample_sheet$SAMPLE_GROUP)))))+
    labs(x = "", y = "")+
    theme_few()+
    theme(plot.margin=unit(c(0,1,1,1), "cm"), axis.line=element_blank(), axis.text.x =element_blank() ,axis.title.x=element_blank(),
          axis.text.y=element_blank(),axis.ticks=element_blank(),axis.title.y=element_blank(),
          legend.position="none",panel.background=element_blank(),panel.border=element_blank(),
          panel.grid.major=element_blank(),panel.grid.minor=element_blank(),plot.background=element_blank())

  return(list(rug, heatmap))
}

OraWay = function(genelist, organism, em_scaled, ss, p_threshold = 0.05)
{
  #' Function to carry out over representation analysis

  if(organism == "M") #Database for mice
  {
    library(org.Mm.eg.db)
    species = 10090
    ora_results = enrichGO(gene = genelist, OrgDb = org.Mm.eg.db, readable = T, ont = "BP", pvalueCutoff = p_threshold, qvalueCutoff = 0.10)
  }
  if(organism == "H") #Database for humans
  {
    library(org.Hs.eg.db)
    species = 9606
    ora_results = enrichGO(gene = genelist, OrgDb = org.Hs.eg.db, readable = T, ont = "BP", pvalueCutoff = p_threshold, qvalueCutoff = 0.10)
  }
  ora_results_table = ora_results@result[, c("geneID", "p.adjust", "Description")]

  ora_geneset = as.character(ora_results_table [1,"geneID"])
  ora_genes = unlist(strsplit(ora_geneset, "/"))

  fb = plot_FacetBox(em_scaled, ss, ora_genes, comparison = as.character(ora_results_table [1,"Description"]))
  heat = plot_Heatmap(em_scaled[ora_genes,], ss, comparison = as.character(ora_results_table [1,"Description"]))

  stringin = as.data.frame(ora_genes) #String plot
  colnames(stringin) = c("gene")

  string_db = STRINGdb$new( version="11.5", species= species, score_threshold=200, network_type="full", input_directory="")
  string_mapped = string_db$map(stringin, "gene", removeUnmappedRows = TRUE )

  net = string_db$plot_network(string_mapped)#plot

  bar = barplot(ora_results, showCategory=10)

  dot = dotplot(ora_results, showCategory=10)

  go = goplot(ora_results, showCategory = 10)

  cnet = cnetplot(ora_results, categorySize=pvalue)
  return(list(ora_results@result, fb, heat, net, bar, dot, go, cnet))
}

gsea_Analysis = function(master_sig, organism, comparison = "")
{
  #' Function to carry out geneset enrichment analysis

  gsea_input = master_sig$log2fold

  names(gsea_input) = row.names(master_sig)

  gsea_input = na.omit(gsea_input) #omit NA values

  gsea_input = sort(gsea_input, decreasing = TRUE) #Sort in descending order for clusterprofiler
  if(organism == "M") #Use Mice database
  {
    library(org.Mm.eg.db)
    gse_results = gseGO(geneList=gsea_input,
                      ont ="BP",
                      keyType = "SYMBOL",
                      nPerm = 10000,
                      minGSSize = 3,
                      maxGSSize = 800,
                      pvalueCutoff = 0.05,
                      verbose = TRUE,
                      OrgDb = org.Mm.eg.db,
                      pAdjustMethod = "none")
  }
  if(organism == "H") #Use Human Database
  {
    library(org.Hs.eg.db)
    gse_results = gseGO(geneList=gsea_input,
                        ont ="BP",
                        keyType = "SYMBOL",
                        nPerm = 10000,
                        minGSSize = 3,
                        maxGSSize = 800,
                        pvalueCutoff = 0.05,
                        verbose = TRUE,
                        OrgDb = org.Hs.eg.db,
                        pAdjustMethod = "none")
 }

  #Ridgeplot
  ridge = ridgeplot(gse_results, showCategory = 11)+
    xlab("Log2Fold Change")+
    ggtitle("RidgePlot of Top 11 Enriched Genesets")+
    labs(caption = comparison)+
    theme_few()+
    theme(legend.position = "right",
          axis.text = element_text(colour = "black", face = "bold", size = 14),
          axis.title = element_text(colour = "black", face="bold", size = 14),
          strip.text = element_text(face = "bold"),
          panel.border = element_rect(colour = "black", fill=NA, linewidth = 0.75),
          plot.title = element_text(face = "bold"))

  return(ridge)
}
