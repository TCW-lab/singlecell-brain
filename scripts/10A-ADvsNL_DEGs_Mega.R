
#AD vs NL mega

out<-'outputs/05-donors_cluster_caract/MEGA'
dir.create(out)

source('../../utils/r_utils.R')
source('../../utils/deseq2_utils.R')
library(Seurat)
library(DESeq2)


pseudodir='../singlecell-brain/outputs/10-ROSMAP_Mega/pseudobulk/'
min_cells=20


#Columbia 
donors_clusters<-fread('outputs/05-donors_cluster/donors_fprs_cluster_full.csv.gz')

donors_clusters<-donors_clusters[!is.na(pmi)]

donors_clustersf<-donors_clusters[cogdx%in%c(1,4,5)]

donors_clustersf[,clus:=cogdx%in%c(4,5)]


formula=~clus+pmi+avg.mt+msex+log_cells+age_death+educ

covs_to_scale=c('pmi','age_death','educ')

categorical_covs=c('msex','cluster_full')


#get all celltypes
exprfiles<-list.files(pseudodir,full.names = TRUE,pattern = 'pseudobulk.csv.gz')

exprfiles<-exprfiles[!str_detect(basename(exprfiles),'^End|^CAMs|^T|^SMC|^Per')]



res_des<-rbindlist(lapply(exprfiles,function(file){
  
  ct=basename(file)|>str_remove('_pseudobulk.csv.gz')
  message(ct)
  
  mtfile=str_replace(file,'pseudobulk.csv.gz','meta.csv')
  
  mat=data.frame(fread(file),row.names = 'gene')|>as.matrix()
  
  mtd=fread(mtfile)
  #rm sample if less than 20 cells
  mtd<-mtd[n.cells>=min_cells]
  
  mtd<-merge(donors_clustersf,mtd,by='individualID')|>unique()
  
  
  mat<-mat[,mtd$individualID]
  dim(mat)
  
  mtd[,log_cells:=log(n.cells)]
  
  samples<-colnames(mat)
  
  if(length(samples)>0){
    
    if(length(table(mtd$clus))==2&all(table(mtd$clus)>=4)){
      message('testing ',length(samples),' individuals')
      
      #QC genes : 1 cpm in more than 10%
      tokeep<-rowSums(edgeR::cpm(mat)>=1)>0.1*ncol(mat)
      message('QC genes: keeping ',sum(tokeep),' / ',nrow(mat),' genes')
      mat<-mat[tokeep,]
      
      #scale numerical covariates
      message(paste(covs_to_scale,collapse=', '),' covariates will be scaled')
      
      mtd_scaled<-copy(mtd)
      mtd_scaled[,(covs_to_scale):=lapply(.SD,scale),.SDcols=covs_to_scale]
      
      #convert to factor categorical covariates
      mtd_scaled[,(categorical_covs):=lapply(.SD,as.factor),.SDcols=categorical_covs]
      #DESEQ
      dds<-DESeqDataSetFromMatrix(mat[,samples],
                                  colData = data.frame(mtd_scaled,row.names = 'individualID')[samples,],
                                  design =formula )
      
      dds<-DESeq(dds)
      res <- results(dds, name='clusTRUE')
      resdt<-data.table(as.data.frame(res),keep.rownames = 'gene')
      
      message(nrow(resdt[padj<0.05&abs(log2FoldChange)>0.5]),' DEGs found')
      
      return(resdt[,cell_type:=ct][,nsamples:=length(samples)])
      
      
    }else{
      message('less than 4 samples with >20 cells in at least one group')
      return(data.table()[,cell_type:=ct][,nsamples:=length(samples)])
    }
    
  }else{
    message('no samples with>20cells')
    
    return(data.table()[,cell_type:=ct][,nsamples:=length(samples)])
  }
  
  
  
  
}),fill = TRUE)


res_des[,contrast:=paste(compa,collapse = 'vs')][,population:=paste(pop,collapse = '+')]



fwrite(res_des,fp(out,ps('res_deseq_cogdx',paste(pop,collapse = '.'),'donors_clus',paste(compa,collapse = 'vs'),'.csv.gz')))

resgs<-RunFgseaMsigdb(res_des,group.by = c('cell_type','contrast','population'))


fwrite(resgs,fp(out,ps('res_gsea_cogdx',paste(pop,collapse = '.'),'donors_clus',paste(compa,collapse = 'vs'),'.csv.gz')))
