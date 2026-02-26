

out<-'outputs/10-ROSMAP_Mega'
dir.create(out)

source('../../utils/r_utils.R')


#aggregate pseudobulk count from MIT and Columbia


out1<-fp(out,'pseudobulk')
dir.create(out1)
pseudodirs<-c('outputs/06-ROSMAP_MIT_snRNA/reprocessing/pseudobulk/',
              'outputs/08-ROSMAP_Columbia_snRNA/pseudobulk/')

celltypes<-list.files(pseudodirs[1],full.names = FALSE,pattern = 'pseudobulk.csv.gz')|>str_remove('_pseudobulk.csv.gz')

celltypes<-celltypes[!file.exists(fp(out1,paste0(celltypes,'_pseudobulk.csv.gz')))]


for(ct in celltypes){
  message(ct)
  pseudofiles<-fp(pseudodirs,paste0(ct,'_pseudobulk.csv.gz'))
  pseudofiles<-pseudofiles[file.exists(pseudofiles)]
  
  counts<-rbindlist(lapply(pseudofiles,function(file)fread(file)[,dataset:=str_extract(file,'MIT|Columbia')]|>melt.data.table(id.vars = c('gene','dataset'),
                                                                                                                              variable.name = 'individualID')))
  counts[,pct.rna.mit:=sum(value[dataset=='MIT'])/sum(value),by='individualID']
  
  aggrcounts<-counts[,.(count=sum(value)),by=.(individualID,gene)]
  mat<-dcast(aggrcounts,gene~individualID,value.var = 'count')
  
  fwrite(mat,fp(out1,paste0(ct,'_pseudobulk.csv.gz')))
  
  mtdfiles<-fp(pseudodirs,paste0(ct,'_meta.csv'))
  mtdfiles<-mtdfiles[file.exists(mtdfiles)]
  mtd<-rbindlist(lapply(mtdfiles,function(f)fread(f)[,dataset:=str_extract(f,'MIT|Columbia')]))
  
  aggrmtd<-mtd[,.(med_umis=sum(med_umis*n.cells)/sum(n.cells),
                  med_genes=sum(med_genes*n.cells)/sum(n.cells),
                  avg.mt=sum(avg.mt*n.cells)/sum(n.cells),
                  n.cells.mit=n.cells[dataset=='MIT'],
                  pct.mit=n.cells[dataset=='MIT']/sum(n.cells),
                  n.cells=sum(n.cells)),by=.(individualID)]
  aggrmtd<-merge(aggrmtd,unique(counts[,.(individualID,pct.rna.mit)]))
  
  fwrite(aggrmtd,fp(out1,paste0(ct,'_meta.csv')))
  
}


