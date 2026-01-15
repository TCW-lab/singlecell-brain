out<-'outputs/04-ROSMAP_MIT_ATAC'
dir.create(out)

source('../../utils/r_utils.R')
library(Seurat)
library(Signac)
library(EnsDb.Hsapiens.v86)
#overlap with Kellis peak
#how are they overlaping the kellis peaks?
#get from https://personal.broadinstitute.org/bjames/AD_snATAC/TSS6_highQC/PeakMatrix.TSS6.cleaned.rds')
peaks_mat<-readRDS('~/tcwlab/ShareSpace/MIT_ROSMAP_Multiomics/snATAC-seq/PeakMatrix.TSS6.cleaned.rds')


peaks_kellis<-as.data.frame(peaks_mat@rowRanges)|>data.table()
peaks_kellis[,kellis_peak_id:=paste(seqnames,start,end,sep='-')]
peaks_dt<-fread(fp(out,"perDonorGroups_celltype_peaks.csv.gz"))
peaks_inter<-bed_inter(unique(peaks_dt[,.(seqnames,start,end,peak_id)]),
                       peaks_kellis[,.(seqnames,start,end,kellis_peak_id)],
                       select = c(4,8),col.names = c('peak_id','kellis_peak_id'))

peaks_inter$kellis_peak_id|>unique()|>length() #322921/363775/531489
peaks_kellisi<-merge(peaks_inter,peaks_kellis,all.y=T)
peaks_us<-merge(peaks_inter,unique(peaks_dt[,.(seqnames,start,end,peak_id)]),all.y=T)
peaks<-merge(peaks_us[,in_our_calling:=T],peaks_kellisi[,in_kellis:=T],all=T,by=c('peak_id','kellis_peak_id'))
peaks[is.na(peak_id),peak_id:=kellis_peak_id]
peaks[is.na(in_kellis),in_kellis:=F]
peaks[is.na(in_our_calling),in_our_calling:=F]
peaks[!(in_our_calling)]
peaks[(in_kellis)]

peaks[,peak_call:=ifelse(in_kellis&!in_our_calling,'In Kellis only',
                         ifelse(!in_kellis&in_our_calling,'In our calling only','in both'))]


peaks[,chrom:=seqid(peak_id)]
peaks[,start:=start(peak_id)]
peaks[,end:=end(peak_id)]
peaks[,width:=end-start]
ggplot(peaks)+geom_boxplot(aes(x=peak_call,y=width))

#322921/363775 88% overlap
library(ggvenn)

ggvenn(list(in_our_calling=peaks[(in_our_calling)]$peak_id,
            in_kellis=peaks[(in_kellis)]$peak_id),auto_scale = T)

#correl peak count
#for astro
library(SummarizedExperiment)
astro<-readRDS('outputs/04-ROSMAP_MIT_ATAC/Astro.rds')
astro@assays$peaksDCT
colnames(astro)|>head()

#peaks_mat<-readRDS('~/tcwlab/ShareSpace/MIT_ROSMAP_Multiomics/snATAC-seq/PeakMatrix.TSS6.cleaned.rds')

matk<-assay(peaks_mat)
colnames(matk)|>head()
colnames(matk)<-colnames(matk)|>str_replace('#','_')
rownames(matk)<-peaks_kellis$kellis_peak_id


matkf<-matk[peaks[(in_our_calling)&(in_kellis)]$kellis_peak_id,
            intersect(colnames(astro),colnames(matk))]
dim(matkf)
matus<-astro@assays$peaksDCT@counts[peaks[(in_our_calling)&(in_kellis)]$peak_id,
                                    intersect(colnames(astro),colnames(matk))]
dim(matus)
#keep only peak expr > 5% samples
tk<-rowMeans(matus>0)>0.2
sum(tk)
matusf<-matus[tk,]
matkff<-matkf[tk,]

cor(as.vector(matkff),as.vector(matusf),
    method = 'spearman')^2

# Pearson's product-moment correlation
# 
# data:  as.vector(matkff) and as.vector(matusf)
# t = 6006.3, df = 151227230, p-value < 2.2e-16
# alternative hypothesis: true correlation is not equal to 0
# 95 percent confidence interval:
#  0.4387428 0.4390001
# sample estimates:
#       cor 
# 0.4388715 
cor.test(as.vector(matkff),as.vector(matusf))
matusfb<-Matrix.utils::aggregate.Matrix(t(matusf),
                                        intersect(colnames(astro),
                                                  colnames(matk))|>str_extract('D[0-9]+-[0-9]+'),fun = 'sum')|>t()


matkfb<-Matrix.utils::aggregate.Matrix(t(matkff),
                                       intersect(colnames(astro),
                                                 colnames(matk))|>str_extract('D[0-9]+-[0-9]+'),fun = 'sum')|>t()


data.table(us=as.vector(matusfb),kellis=as.vector(matkfb))|>ggplot(aes(us,kellis))+
  geom_point()+geom_density2d()+
  theme_bw()
cor.test(as.vector(matusfb),as.vector(matkfb))

data.table(us=rowSums(matusf),kellis=rowSums(matkff))|>ggplot(aes(us,kellis))+
  geom_jitter(size=0.1)+theme_bw()

#per peaks r2
r2s<-sapply(1:nrow(matusfb), function(i){
  cor(as.vector(matusfb[i,]),as.vector(matkfb[i,]))^2
  
})
summary(r2s)
#    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 0.04921 0.71697 0.80605 0.77117 0.85501 0.93973 


#keep only peak passing QC (min count >5 in >10% samples)
res<-fread('Astro_residuals.txt.gz')
tk=rownames(matus)%in%res$V1
matusf<-matus[tk,]
dim(matusf)

matkff<-matkf[tk,]
dim(matkff)

#cor.test(as.vector(matkff),as.vector(matusf))
matusfb<-Matrix.utils::aggregate.Matrix(t(matusf),
                                        intersect(colnames(astro),
                                                  colnames(matk))|>str_extract('D[0-9]+-[0-9]+'),fun = 'sum')|>t()


matkfb<-Matrix.utils::aggregate.Matrix(t(matkff),
                                       intersect(colnames(astro),
                                                 colnames(matk))|>str_extract('D[0-9]+-[0-9]+'),fun = 'sum')|>t()



#per peaks r2
r2s<-sapply(sample(1:nrow(matusfb),5000), function(i){
  cor(as.vector(matusfb[i,]),as.vector(matkfb[i,]))^2
  
})
summary(r2s)

ps<-sapply(sample(1:nrow(matusfb),500), function(i){
  cor.test(as.vector(matusfb[i,]),as.vector(matkfb[i,]))$p.value
  
})
summary(-log10(ps))

#keep only peak passing QC (min count >2 in >10% samples)
res2<-fread('Astro_residuals2.txt.gz')
tk=rownames(matus)%in%res2$V1
matusf<-matus[tk,]
dim(matusf)

matkff<-matkf[tk,]
dim(matkff)

#cor.test(as.vector(matkff),as.vector(matusf))
matusfb<-Matrix.utils::aggregate.Matrix(t(matusf),
                                        intersect(colnames(astro),
                                                  colnames(matk))|>str_extract('D[0-9]+-[0-9]+'),fun = 'sum')|>t()


matkfb<-Matrix.utils::aggregate.Matrix(t(matkff),
                                       intersect(colnames(astro),
                                                 colnames(matk))|>str_extract('D[0-9]+-[0-9]+'),fun = 'sum')|>t()



#per peaks r2
is<-sample(1:nrow(matusfb),4000)
r2s<-sapply(is, function(i){
  cor(as.vector(matusfb[i,]),as.vector(matkfb[i,]))^2
  
})
r2s<-data.table(peak_id=rownames(matusfb)[is],
                r2=r2s)
r2s[,peak:=ifelse(peak_id%in%res$V1,'count >=5','count [2,5]')]
ggplot(r2s)+geom_boxplot(aes(x=peak,y=r2))+theme_bw()

ps<-sapply(sample(1:nrow(matusfb),500), function(i){
  cor.test(as.vector(matusfb[i,]),as.vector(matkfb[i,]))$p.value
  
})
summary(-log10(ps))
##TSS enrichment compared to kellis
#distrib of closest_tss_distance
obj<-readRDS('../../utils/data/atac_withhg38anno_small.rds')
annos<-Annotation(object = obj)|>as.data.table()
annos[,tss:=ifelse(strand=='+',min(start[type=='exon']),max(end[type=='exon'])),by='tx_id']

table(annos$gene_biotype)
table(annos$type)

unique(annos$gene_id)|>length()

peaks_tss<-ClosestFeature(obj,
                          regions =as(peaks[!is.na(start)][,.(chrom,start,end)],'GRanges'),
                          annotation = as(unique(annos[,.(seqnames,start=tss,end=tss+1,width=1,strand,tx_id)]),'GRanges') )
peaks_tss<-data.table(peaks_tss)
peaks_tss<-merge(peaks_tss,unique(peaks[,.(query_region=peak_id,in_kellis,in_our_calling,peak_call)]))
peaks_tss[,tss_distance:=distance]
ggplot(peaks_tss[distance<100000][peak_call=='In our calling only'])+
  geom_density(aes(x=tss_distance))+theme_bw()


#ChromHMM enrichment
anno<-fread('ref-data/ChromHMM_brain_dlpfc/chromHMM_18states_all_chr.csv.gz')
peaks_anno<-bed_inter(peaks[,.(chrom,start,end,peak_id)], 
                      anno[,.(chr,start,end,state_name)],
                      opt1 ='',opt2 = '-wb',
                      select = c(1:4,8),col.names = c('chr','start','end',
                                                      'peak_id','state_name'))
peaks_anno<-merge(peaks_anno,
                  unique(peaks[,.(peak_id,in_kellis,in_our_calling,peak_call)]))|>unique()


tot_anno<-peaks_anno[,.(total_size=sum(end-start)),
                     by=c('state_name','peak_call')]
tot_anno[,size_per_million:=total_size/sum(total_size)*1e6]
#norm by state size
sizes<-anno[,.(total_size=sum(end-start)),by='state_name']
sizes[,size_per_million:=total_size/sum(total_size)*1e6]

tot_anno<-merge(tot_anno,sizes[,.(state_name,size_per_million.whole=size_per_million)])
tot_anno[,fold.enrichment:=size_per_million/size_per_million.whole]
ggplot(tot_anno)+geom_col(aes(x=peak_call,y=fold.enrichment,fill=state_name),position = 'dodge')
#enrichment in both but not our exlusive peaks


ggplot(peaks_anno)+geom_bar(aes(x=peak_call,fill=state_name),position = 'dodge')

#enrichment for enhancer from brainscope
grns<-list.files('~/tcwlab/RefData/brainScope/GRNs/',pattern = '.txt',full.names = T)|>lapply(fread)
grnsdt<-rbindlist(grns)
grnsdt[,chr:=seqid(enhancer[1]),by='enhancer']
grnsdt[,start:=start(enhancer[1]),by='enhancer']
grnsdt[,end:=end(enhancer[1]),by='enhancer']

peaks_anno2<-bed_inter(peaks[,.(chrom,start,end,peak_id)], 
                       unique(grnsdt[!is.na(chr)&chr!=''][,.(chr,start,end,celltype)]),
                       select = c(4,8),col.names = c('peak_id','celltype'))

peaks_anno2<-merge(peaks_anno2,
                   unique(peaks[,.(peak_id,in_kellis,in_our_calling,peak_call)]),
                   all.y=T)|>unique()

peaks_anno2[!is.na(celltype)&(peak_call=='In our calling only')]$peak_id|>unique()#5k/300k 2%
peaks_anno2[(peak_call=='In our calling only')]$peak_id|>unique()

peaks_anno2[!is.na(celltype)&(peak_call=='in both')]$peak_id|>unique()|>length()#68k/240k 28%
peaks_anno2[(peak_call=='in both')]$peak_id|>unique()|>length()

peaks_anno2[!is.na(celltype)&(peak_call=='In Kellis only')]$peak_id|>unique()|>length()#5k/40k 12%
peaks_anno2[(peak_call=='In Kellis only')]$peak_id|>unique()|>length()

#not here 



