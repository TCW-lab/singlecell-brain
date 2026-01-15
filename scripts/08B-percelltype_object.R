#!/usr/bin/env Rscript
# create seurat object per cell type


library(BPCells)
library(Seurat)

# needs to be set for large dataset analysis
options(future.globals.maxSize = 1e9)
source('../../utils/r_utils.R')
out<-'../singlecell-brain/outputs/08-ROSMAP_Columbia_snRNA/'

out1<-fp(out,'BPCells')
dir.create(out1)

args = commandArgs(trailingOnly=TRUE)
ct<-args[1]

message(ct)
out2<-fp(out1,make.names(ct))
dir.create(out2)


mtd<-fread('../singlecell-brain/outputs/08-ROSMAP_Columbia_snRNA/cell_metadata_reqc.csv.gz')
genes<-fread('/projectnb/tcwlab/RefData/10XGenomics/features_gene_id_gene_name.tsv')

mtd[,n.cells.ct:=.N,by=.(individualID,predicted.id)]
inds_pass_qc<-mtd[predicted.id==ct&n.cells.ct>=20]$individualID|>unique()

libs<-unique(mtd[individualID%in%inds_pass_qc][libraryBatch!='']$libraryBatch)
tot=length(libs)

seurat_out<-'../singlecell-brain/outputs/08-ROSMAP_Columbia_snRNA/seurat_objects/'





for(lib in libs){
  message(lib)
  #extract and create bpcells
  f=fp(seurat_out,paste0(lib,'.rds'))
  
    obj=readRDS(f)
    obj=subset(obj,predicted.id==ct&individualID%in%inds_pass_qc)
    
      tokeep<-names(which(table(obj$individualID)>=20))
      if(length(tokeep)>0){
        obj=subset(obj,individualID%in%tokeep)
        objlist<-SplitObject(obj,split.by = c('individualID'))
        names(objlist)<-paste(names(objlist),lib,sep = '_')
        
        for(ind in names(objlist)){
          if(!file.exists(fp(out2,ind))){
            objf<-objlist[[ind]]
            counts<-convert_matrix_type(LayerData(objf,layer = 'count'),type='uint32_t')
            write_matrix_dir(
              mat = counts,
              dir = fp(out2,ind))
          }
          
          
        }
      }
      
  
  
}

#create the seurat object
"../singlecell-brain/outputs/08-ROSMAP_Columbia_snRNA//BPCells/Oli/"
bpdirs<-list.dirs(path = out2,recursive = F)
count.list<-lapply(bpdirs,
                       function(bpdir){
                         mat <- open_matrix_dir(dir =bpdir)
                         return(mat)
                         
                       })
names(count.list)<-basename(bpdirs)
ctobj<-CreateSeuratObject(CreateAssay5Object(counts = count.list),project = ct)
ctobj<-AddMetaData(ctobj,metadata =data.frame(mtd[cell_id%in%colnames(ctobj)],row.names = 'cell_id') )

saveRDS(ctobj,fp(out,ps(make.names(ct),'.rds')))





