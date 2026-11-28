
library(Seurat)
library(dplyr)
library(stringr)
library(data.table)
source('../../utils/r_utils.R')
source('../../utils/seurat_utils.R')

out<-'../singlecell-brain/outputs/06-ROSMAP_MIT_snRNA/pseudobulk_seaadcelltype/'
dir.create(out)

#Load additional metadata
cellDF=read.csv('/projectnb/tcwlab/LabMember/acandib/APOE_Ab/Pseudobulk_QC/Cell_Metadata_ByCell.csv')
rownames(cellDF)=cellDF$cellID
sampleDF=fread('../singlecell-brain/outputs/06-ROSMAP_MIT_snRNA/integrated_clinical_metadata.csv')
sampleDF[spanish==1]#4
sampleDF[race!=1]#2

cellRemoveBool=read.csv('/projectnb/tcwlab/LabMember/acandib/APOE_Ab/Pseudobulk_QC/Outlier_Matrix.csv',row.names=1)
dim(cellRemoveBool)
cellRemoveBool[,'sampleOutliers.celltype_proportion_PC1']|>sum()
cellRemoveBool[,'Inhibitory_neurons_X.typeCells.percent.mt...5.']|>sum()

#Get outliers
finalRemove=apply(cellRemoveBool,1,any)

seurat_files=list.files('/projectnb/tcwlab/ShareSpace/MIT_ROSMAP_Multiomics',full.names = T,pattern = '.rds')

for(file in seurat_files){
  if(substr(basename(file),
            start=nchar(basename(file))-3,stop=nchar(basename(file)))=='.rds'){
    print(basename(file))
    obj=readRDS(file)
    obj=Seurat::UpdateSeuratObject(obj)
    rawMDNames=colnames(obj)
    
    keepCells=!finalRemove[rawMDNames]
    objf=obj[,keepCells]
    #Append additional metadata to scRNASeq object
    objf@meta.data[['individualID']]=cellDF[rownames(objf@meta.data),]$individualID
    Idents(objf)='predicted.id'
    mainct<-unique(str_extract(unique(objf$cell_type_high_resolution),'Exc|Ast|Inh|Mic|Fib|^T|CAMs|SMC|OPC|Oli|Per|End'))
    
    celltypes=levels(objf)
    celltypes=celltypes[str_detect(celltypes,paste(mainct,collapse = '|'))]
    #For each  cell type
    for(ct in celltypes){
      message(ct)
     ncells=sum(objf$predicted.id==ct)
     
      if(ncells>100){
        
        objff=subset(objf,idents = ct)
        objff=CreateSeuratObject(LayerData(objff,'counts'),meta.data =objff@meta.data )
        
        ct=make.names(ct)
        pseudofile=fp(out,ps(ct,'_pseudobulk.csv.gz'))
        metafile=fp(out,ps(ct,'_meta.csv'))
        
        
        if(file.exists(pseudofile)){
          #sum the count and mtd
          message('Adding new count for ',ct)
          
          counts<-fread(pseudofile)|>melt.data.table(id.vars = 'gene',variable.name = 'individualID')
          mtd<-fread(metafile)
          
          res<-GetPseudo(objff,group.by = 'individualID')
          counts<-rbind(counts,melt.data.table(data.table(data.frame(res$mat),keep.rownames = 'gene'),id.vars = 'gene',variable.name = 'individualID'))
          counts<-counts[,.(count=sum(value)),by=.(gene,individualID)]
          res_mat<-dcast(counts,gene~individualID,value.var = 'count')
          
          mtd<-rbind(mtd,res$mtd)
          mtd<-mtd[,.(avg.mt=sum(avg.mt*n.cells)/sum(n.cells),
                      med_umis=sum(med_umis*n.cells)/sum(n.cells),
                      med_genes=sum(med_genes*n.cells)/sum(n.cells),
                      n.cells=sum(n.cells)
                      ),by=c('individualID')]
          
          fwrite(res_mat,pseudofile)
          fwrite(mtd,metafile)
          
        }else{
          message('generating pseudobulk for ',ct)
          #Pull out cells with high-res cell type
          res<-GetPseudo(objff,group.by = 'individualID')
          
          fwrite(data.table(data.frame(res$mat),keep.rownames = 'gene'),pseudofile)
          fwrite(res$mtd,metafile)
          
        }
        
        
        remove(objff)
      }else{
        message('not enough or not the good cells, skipping ', ct)
      }
      
    
      }
    
    #Memory management: Delete Seurat objects and free unused memory
    remove(obj)
    remove(objf)
    gc()
  }
  

}


