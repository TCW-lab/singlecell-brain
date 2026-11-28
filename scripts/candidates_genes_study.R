source('../../utils/r_utils.R')
out<-'outputs/candidates_genes_study'
dir.create(out)
library(Seurat)
#NEw Target
#RNA-binding protein (RBP)

#CELF1

brain<-readRDS('outputs/01-SEAAD_data/SEAAD_DLPFC_43k.rds')
VlnPlot(brain,'CELF1',group.by = 'cell_type',pt.size = 0,y.max = 30)

VlnPlot(brain,'SPI1',group.by = 'cell_type',pt.size = 0,y.max = 30)


VlnPlot(subset(brain),'CELF1',group.by = 'cell_type',pt.size = 0,y.max = 30,split.by='Cognitive.Status')
head(brain[[]])

mtd<-fread('outputs/01-SEAAD_data/DLPFC/pseudobulk_main_cell_type/Inh_metadata.csv.gz')
mtd<-mtd[,.SD,.SDcols=!duplicated(colnames(mtd))]
expr<-fread('outputs/01-SEAAD_data/DLPFC/pseudobulk_main_cell_type/Inh.csv.gz')
exprdt=melt(expr,id.vars = 'gene_id',variable.name = 'Donor.ID',value.name = 'count')
exprdt[,n.rna:=sum(count),by=.(Donor.ID)]
exprdt[,normc:=log1p(count/n.rna*1e6)]
exprdt<-merge(exprdt,
              mtd,by='Donor.ID')

ggplot(exprdt[gene_id=='CELF1'])+geom_boxplot(aes(x=Cognitive.Status,y=normc,fill=Cognitive.Status))


mtd<-fread('outputs/01-SEAAD_data/MTG/pseudobulk_main_cell_type/Inh_metadata.csv.gz')
mtd<-mtd[,.SD,.SDcols=!duplicated(colnames(mtd))]
expr<-fread('outputs/01-SEAAD_data/MTG/pseudobulk_main_cell_type/Inh.csv.gz')
exprdt=melt(expr,id.vars = 'gene_id',variable.name = 'Donor.ID',value.name = 'count')
exprdt[,n.rna:=sum(count),by=.(Donor.ID)]
exprdt[,normc:=log1p(count/n.rna*1e6)]
exprdt<-merge(exprdt,
              mtd,by='Donor.ID')

ggplot(exprdt[gene_id=='CELF1'])+geom_boxplot(aes(x=Cognitive.Status,y=normc,fill=Cognitive.Status))


mtd<-fread('outputs/01-SEAAD_data/DLPFC/all_final_RNAseq_nuclei_cell_type_level_metadata.csv.gz')
expr<-fread('outputs/01-SEAAD_data/DLPFC/Pvalb_pseudobulk.csv.gz')


#KAT8


#HST

VlnPlot(brain,'HS3ST5',group.by = 'cell_type',pt.size = 0)
