#create the QCed good quqlity ~10Kcell reduced object 

source('../../utils/r_utils.R')
library(Seurat)
out<-'outputs/01-SEAAD_data/'

# library(SeuratWrappers)
# library(flexmix)


for(region in c('DLPFC','MTG')){
  message('Within ', region,' data...')
  out1<-fp(out,region)
  out2<-fp(out1,'QC_small')
  dir.create(out2)
  rds_files<-list.files(out1,pattern = '.rds$',full.names = TRUE)
  
  for(file in rds_files){
    ct<-str_remove(basename(file),pattern = '.rds$')
    message('cells QC of', ct)
    celltype<-readRDS(file)
    
    celltype$outlier<-celltype$donor.outlier|celltype$cell.outlier
    saveRDS(celltype,file)
    #create the QCed good quqlity ~10Kcell reduced object 
    celltype_qc<-celltype[,!celltype$outlier]
    celltype_qc 
    
    #get the top10% donors
    good_qual_donors<-unique(celltype_qc$Donor.ID[!celltype_qc$outlier&celltype_qc$avg.pct.mt<=quantile(celltype_qc$avg.pct.mt,0.10)&celltype_qc$cell_prop_dev_pc1<=quantile(celltype_qc$cell_prop_dev_pc1,0.90)])
    length(good_qual_donors)#12
    celltype_qc_small<-subset(celltype_qc,Donor.ID%in%good_qual_donors)
    saveRDS(celltype_qc_small,fp(out2,ps(ct,'_qc_small.rds')))
  }
  
}

#random 12 samples
#MTG

mts<-fread('outputs/01-SEAAD_data/MTG/all_final_RNAseq_nuclei_sample_level_metadata.csv.gz')
ndonors=12
random_donors<-sample(mts[!(outlier)]$Donor.ID,ndonors)
pct_keep=0.2 #pct cells per donor to keep
cell_group='Subclass'
min_cells<-50 #min cells per donor and group celltype
min_by_group=min_cells*ndonors #min cell per cell type
max_by_group=min_cells*ndonors*2 #max cell per cell type

mtd<-fread('outputs/01-SEAAD_data/MTG/all_final_RNAseq_nuclei_metadata.csv.gz')
mtd$exp_component_name
table(mtd$Subclass)
mtdf<-mtd[Donor.ID%in%random_donors]
mtdf[,to_keep:=ifelse(.N<min_by_group,TRUE,exp_component_name%in%head(sample(exp_component_name,ifelse(.N*pct_keep>min_by_group,round(.N*pct_keep),min_by_group),replace=F),max_by_group)),
     by=c(cell_group,'Donor.ID')]
table(mtdf[(to_keep)]$Subclass)

message(nrow(mtdf[(to_keep)]),' n cells will be kept')

rds_files<-list.files('outputs/01-SEAAD_data/MTG/',pattern = '.rds$',full.names = TRUE)
rds_files<-rds_files[basename(rds_files)!='all_celltype_qc_small.rds']

brain_downsampled<-Reduce(function(x,y)merge(x,y),lapply(rds_files,function(file){
  obj <- readRDS(file)
  obj<-obj[,!obj$outlier]

  mtdff<-mtdf[colnames(obj),on='exp_component_name']

  objf<-obj[,mtdff[(to_keep)]$exp_component_name]



  return(objf)

}))
saveRDS(brain_downsampled,'outputs/01-SEAAD_data/MTG/QC_small/SEAAD_MTG_12donors_30k.rds')
