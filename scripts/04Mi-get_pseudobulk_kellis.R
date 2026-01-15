
library(SummarizedExperiment)
out<-'outputs/04M-compa_with_kellis'
dir.create(out)
out1<-fp(out,'kellis_pseudobulk_data')
dir.create(out1)

mtctf<-fread('outputs/04-ROSMAP_MIT_ATAC/all_final_ATACseq_nuclei_main_cell_type_level_qc.csv.gz')

peaks_mat<-readRDS('~/tcwlab/ShareSpace/MIT_ROSMAP_Multiomics/snATAC-seq/PeakMatrix.TSS6.cleaned.rds')

peaks_kellis<-as.data.frame(peaks_mat@rowRanges)|>data.table()
peaks_kellis[,kellis_peak_id:=paste(seqnames,start,end,sep='-')]

#table(peaks_mat$sequencingBatch)
colData(peaks_mat)$individualID<-unique(mtctf[,.(individualID,libraryID)])[colData(peaks_mat)$Sample,on='libraryID']$individualID
colData(peaks_mat)$sequencingBatch<-unique(mtctf[,.(sequencingBatch,libraryID)])[colData(peaks_mat)$Sample,on='libraryID']$sequencingBatch
table(colData(peaks_mat)$sequencingBatch)
colnames(matk)|>head()
colnames(matk)<-colnames(matk)|>str_replace('#','_')
rownames(matk)<-peaks_kellis$kellis_peak_id

table(colData(peaks_mat)$individualID)

for(ct in unique(peaks_mat$Celltype4)){
  print(ct)
  mat_sub<-peaks_mat[,
     colData(peaks_mat)$Celltype4 == ct]
  print(table(colData(mat_sub)$individualID))
  
    mtctf<-data.table(as.data.frame(colData(mat_sub)),keep.rownames = 'bc')
  mtctf[,n.nuclei:=.N,by=.(individualID)]
  mtctf[,avg.pct.read.in.peak.ct:=mean(FRIP),
        by=.(individualID,Celltype4)]
  mtctf[,med.nucleosome_signal.ct:=median(NucleosomeRatio),
        by=.(individualID,Celltype4)]
  mtctf[,med.n_tot_fragment.ct:=median(nFrags),
        by=.(individualID,Celltype4)]
  mtctf[,med.tss.enrich.ct:=median(TSSEnrichment),
        by=.(individualID,Celltype4)]
  mtctff<-unique(mtctf[,.(individualID,sequencingBatch,Library,Celltype4,n.nuclei,avg.pct.read.in.peak.ct,
                          med.nucleosome_signal.ct,med.n_tot_fragment.ct, med.tss.enrich.ct)])
  
  matkb<-Matrix.utils::aggregate.Matrix(t(assay(mat_sub)),
                                        colData(mat_sub)$individualID,
                                        fun = 'sum')|>t()
  
  fwrite(data.table(data.frame(as.matrix(matkb),
                               row.names = peaks_kellis$kellis_peak_id),
                    keep.rownames = 'peak_id'),
         fp(out1,ps('pseudobulk_peaks_counts_',ct,'.csv.gz')))
  
  fwrite(mtctff,
         fp(out1,ps('metadata_',ct,'.csv')))
  
  
  
}


#compare their nuclei QC vs mine
mtd_kellis<-rbindlist(lapply(unique(peaks_mat$Celltype4),function(ct){
  print(ct)
  mat_sub<-peaks_mat[,
                     colData(peaks_mat)$Celltype4 == ct]

  mtctf<-data.table(as.data.frame(colData(mat_sub)),keep.rownames = 'bc')
  mtctf[,n.nuclei:=.N,by=.(individualID)]
  mtctf[,avg.pct.read.in.peak.ct:=mean(FRIP),
        by=.(individualID,Celltype4)]
  mtctf[,med.nucleosome_signal.ct:=median(NucleosomeRatio),
        by=.(individualID,Celltype4)]
  mtctf[,med.n_tot_fragment.ct:=median(nFrags),
        by=.(individualID,Celltype4)]
  mtctf[,med.tss.enrich.ct:=median(TSSEnrichment),
        by=.(individualID,Celltype4)]

  return(mtctf[,cell_type:=ct])
  
}))
 
mtd_kel<-unique(mtd_kellis[,.(individualID,sequencingBatch,Library,Celltype4,n.nuclei,avg.pct.read.in.peak.ct,
                med.nucleosome_signal.ct,med.n_tot_fragment.ct, med.tss.enrich.ct)])
mtd_kel[,main_cell_type:=ifelse(Celltype4=='Ex','Exc',
                           ifelse(Celltype4=='In','Inh',
                                  ifelse(Celltype4=='Microglia','Mic',
                                         ifelse(Celltype4=='Ast','Astro',Celltype4)))),
                                  ]


mtd_us<-fread('outputs/04-ROSMAP_MIT_ATAC/all_final_ATACseq_nuclei_main_cell_type_level_qc.csv.gz')

mtd<-rbind(mtd_kel[,analysis:='Kellis'],mtd_us[,analysis:='Us'],fill=T)
ggplot(mtd)+geom_col(aes(x=individualID,y=n.nuclei,fill=analysis),position = 'dodge')+theme_bw()+facet_wrap('main_cell_type',scales = 'free_y')
ggplot(mtd)+geom_col(aes(x=main_cell_type,y=n.nuclei,fill=analysis),position = 'dodge')+theme_bw()

