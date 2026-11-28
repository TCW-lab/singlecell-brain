out<-'../singlecell-brain/outputs/05-ROSMAP_MIT_WGS/'
dir.create(out)

source('../../utils/r_utils.R')
genotype_file<-'/projectnb/tcwlab-adsp/member/adpelle1/projects/fungen-xqtl/ref-data/ROSMAP/ROSMAP_NIA_geno/ROSMAP_NIA_WGS.leftnorm.bcftools_qc.plink_qc'

pipelines<-'/projectnb/tcwlab-adsp/member/adpelle1/projects/fungen-xqtl/xqtl-pipeline/pipeline/'


#Functions####

Container<-function(name){
  container_address<-'oras://ghcr.io/cumc/*_apptainer:latest'
  return(str_replace(container_address,'\\*',name))
}

#All ROSMAP WGS samples PCA####
#2)PCA analysis to find global structure of the genotype data (i.e. the population ancestry characteristic)
#2a)need to be done on unrelated samples
#use KING to estimate relatedness between individual, remove the related one.
analysis_name='ROSMAP-WGS' 

cmds<-list(kinship=paste('sos run', file.path(pipelines,'GWAS_QC.ipynb'),'king',
                         '--cwd',fp(out,'kinship_full') ,
                         '--genoFile',paste0(genotype_file,'.bed') ,
                         '--name', analysis_name,
                         '--no-maximize-unrelated',
                         '--mem 100G',
                         '-s force',
                         '--container', Container('bioinfo')
))

CreateJobFile(cmds,file = 'scripts/05i-kinship.qsub',
              micromamba_env = 'pisces-rabbit',nThreads = 28,loadBashrc = T,proj_name = 'tcwlab-adsp'
)
RunQsub('scripts/05i-kinship.qsub',job_name = 'kinship')


#2b) need to be done on High Quality and unrelated vairants: 
#using missingness > 10% ,MAC > 5 , and LD-prunning in preparation for PCA analysis
#run variants QC
CreateJobForRfile('scripts/05ii-pca_qc.R',proj_name = 'tcwlab')
RunQsub('scripts/05ii-pca_qc.R',job_name = 'pca_qc',wait_for = 'kinship')

#2c) perform the pca on unrelated samples and variants
#run pca
CreateJobForRfile('scripts/05iii-pca.R',proj_name = 'tcwlab')
RunQsub('scripts/05iii-pca.R',job_name = 'pca',wait_for = 'pca_qc')

#see pca
unrelated_pca_model<-list.files(out,pattern='prune.pca.rds$',full.names = T)

pca<-readRDS(unrelated_pca_model)

pca_dt<-fread(str_replace(unrelated_pca_model,'rds$','txt'))

ggplot(pca_dt)+geom_point(aes(x=PC1,y=PC2))
ps<-lapply(1.5:10*2,function(i)ggplot(pca_dt)+
             geom_point(aes_string(x=paste0('PC',i),y=paste0('PC',i+1)),size=0.5))
wrap_plots(ps)


#see screeplot
sum(pca$pca_model$pve)
p1<-ggplot(data.frame(PC=1:length(pca$pca_model$pve),PVE=pca$pca_model$pve),
           aes(x=PC,y=PVE))+geom_point()+geom_line()+
  ggtitle("Scree Plot") 
PVE<-pca$pca_model$pve

# Cumulative PVE plot
p2<-ggplot(data.frame(PC=1:length(pca$pca_model$pve),PVE=pca$pca_model$pve),
           aes(x=PC,y=cumsum(PVE)))+geom_point()+geom_line()+
  ggtitle("Cumulative Scree Plot") 

p1+p2
ggsave(fp(out,'scree_plot.png'))





#MIT scRNA - WGS samples overlap####
analysis_name='ROSMAP-snRNA' 

fam<-fread(ps(genotype_file,'.fam'))
biosc<-fread('~/tcwlab/ShareSpace/MIT_ROSMAP_Multiomics/Metadata/MIT_ROSMAP_Multiomics_biospecimen_metadata.csv')
bio<-fread('~/tcwlab/ShareSpace/MIT_ROSMAP_Multiomics/ROSMAP_biospecimen_metadata.csv')

length(unique(biosc$individualID)) #447
comm_inds<-intersect(bio[specimenID%in%fam$V2][assay=='wholeGenomeSeq']$individualID,
          unique(biosc$individualID)) #388/447


wgs_tokeep<-bio[specimenID%in%fam$V2][assay=='wholeGenomeSeq'][comm_inds,on='individualID']$specimenID
fwrite(data.table(0,wgs_tokeep),fp(out,'scRNA_WGS_common_samples.tsv'),sep='\t',col.names = F)

mtd_match<-bio[specimenID%in%fam$V2][assay=='wholeGenomeSeq'][comm_inds,on='individualID'][,.(specimenID,individualID)]
fwrite(mtd_match,fp(out,'scRNA_WGS_samples_and_individual_id.tsv'),sep='\t',col.names = F)

#1)keep only samples overlap with scRNA samples
genotype_file_match<-fp(out,ps(basename(genotype_file),'_match_snRNA.bed'))

cmd_matchwgs<-paste('plink2' ,
                 '--bfile' ,genotype_file ,
                 '--keep',fp(out,'scRNA_WGS_common_samples.tsv'),
                 '--make-bed', 
                 '--out' ,tools::file_path_sans_ext(genotype_file_match), 
                 '--threads' ,'8',
                 '--new-id-max-allele-len','1000',
                 '--set-all-var-ids ','chr@:#_\\$r_\\$a')



CreateJobFile(cmd_matchwgs,file = 'scripts/05A-wgs_match_snRNA.qsub',
              loadBashrc = T,proj_name = 'tcwlab')

RunQsub('scripts/05A-wgs_match_snRNA.qsub',job_name = 'scRNAWGS')


#2)PCA analysis to find global structure of the genotype data (i.e. the population ancestry characteristic)
#2a)need to be done on unrelated samples
#use KING to estimate relatedness between individual, remove the related one.

cmds<-list(kinship=paste('sos run', file.path(pipelines,'GWAS_QC.ipynb'),'king',
                         '--cwd',fp(out,'kinship') ,
                         '--genoFile',genotype_file_match ,
                         '--name', analysis_name,
                         '--no-maximize-unrelated',
                         '--mem 100G',
                         '-s force',
                         '--container', Container('bioinfo')
))

CreateJobFile(cmds,file = 'scripts/05B-kinship.qsub',
              micromamba_env = 'pisces-rabbit',nThreads = 28,loadBashrc = T,proj_name = 'tcwlab-adsp'
)
RunQsub('scripts/05B-kinship.qsub',job_name = 'kinship')


#2b) need to be done on High Quality and unrelated vairants: 
#using missingness > 10% ,MAC > 5 , and LD-prunning in preparation for PCA analysis
#run variants QC
CreateJobForRfile('scripts/05C-pca_qc.R',proj_name = 'tcwlab')
RunQsub('scripts/05C-pca_qc.R',job_name = 'pca_qc',wait_for = 'kinship')

#2c) perform the pca on unrelated samples and variants
#run pca
CreateJobForRfile('scripts/05D-pca.R',proj_name = 'tcwlab')
RunQsub('scripts/05D-pca.R',job_name = 'pca',wait_for = 'pca_qc')

#see pca
unrelated_pca_model<-list.files(out,pattern='prune.pca.rds$',full.names = T)

pca<-readRDS(unrelated_pca_model)

pca_dt<-fread(str_replace(unrelated_pca_model,'rds$','txt'))

ggplot(pca_dt)+geom_point(aes(x=PC1,y=PC2))
ps<-lapply(1.5:10*2,function(i)ggplot(pca_dt)+
             geom_point(aes_string(x=paste0('PC',i),y=paste0('PC',i+1)),size=0.5))
wrap_plots(ps)


#see screeplot
sum(pca$pca_model$pve)
p1<-ggplot(data.frame(PC=1:length(pca$pca_model$pve),PVE=pca$pca_model$pve),
           aes(x=PC,y=PVE))+geom_point()+geom_line()+
  ggtitle("Scree Plot") 
PVE<-pca$pca_model$pve

# Cumulative PVE plot
p2<-ggplot(data.frame(PC=1:length(pca$pca_model$pve),PVE=pca$pca_model$pve),
           aes(x=PC,y=cumsum(PVE)))+geom_point()+geom_line()+
  ggtitle("Cumulative Scree Plot") 

p1+p2
ggsave(fp(out,'scree_plot.png'))



#projection of all WGS Samples in the MIT space####
out1<-fp(out,'all_WGS_proj_in_MITpca')
dir.create(out1)

#keep same variants 
fam<-fread(ps(genotype_file,'.fam'))
mit_samples<-fread('outputs/05-ROSMAP_MIT_WGS/scRNA_WGS_common_samples.tsv')

noMIT_id<-setdiff(fam$V2,mit_samples$V2)
fwrite(data.table(0,noMIT_id),fp(out1,'no_MIT_individuals.tsv'),col.names = FALSE,sep = '\t')

pca<-readRDS('outputs/05-ROSMAP_MIT_WGS/ROSMAP_NIA_WGS.leftnorm.bcftools_qc.plink_qc_match_snRNA.ROSMAP-snRNA.plink_qc.prune.pca.rds')
variants_tokeep<-rownames(pca$pca_model$loadings)
fwrite(data.table(variants_tokeep),fp(out1,'pca_MIT_variants'),col.names = FALSE)


#create plink file

cmd_prune<-paste('plink2' ,
                    '--bfile' ,genotype_file ,
                    '--extract',fp(out1,'pca_MIT_variants'),
                    '--keep',fp(out1,'no_MIT_individuals.tsv'),
                    '--make-bed', 
                    '--out' ,fp(out1,'ROSMAP_NIA_WGS.leftnorm.bcftools_qc.plink_qc_no_MIT'), 
                    '--threads' ,'8',
                    '--new-id-max-allele-len','1000',
                    '--set-all-var-ids ','chr@:#_\\$r_\\$a')
system(cmd_prune)



# prepared also related ind to pca by keeping same SNPs than unrelated samples
cmd_proj_rel<-paste('sos run',file.path(pipelines,'PCA.ipynb'), 'project_samples',
                    '--cwd', out1,
                    '--genoFile', fp(out1,'ROSMAP_NIA_WGS.leftnorm.bcftools_qc.plink_qc_no_MIT.bed'),
                    '--pca-model',  'outputs/05-ROSMAP_MIT_WGS/ROSMAP_NIA_WGS.leftnorm.bcftools_qc.plink_qc_match_snRNA.ROSMAP-snRNA.plink_qc.prune.pca.rds', 
                    '--maha-k' ,'2',
                    '--container', Container('flashpcar'))


CreateJobFile(cmd_proj_rel,file = 'scripts/05E-proj_others_donors.qsub',
              micromamba_env = 'pisces-rabbit',nThreads = 16,proj_name = 'tcwlab-adsp'
)
RunQsub('scripts/05E-proj_others_donors.qsub',job_name = 'proj_others',wait_for = 'pca_unrel')

#check good / cor with neuropatho one.
pcs<-fread('../singlecell-brain/outputs/05-ROSMAP_MIT_WGS/all_WGS_proj_in_MITpca/ROSMAP_NIA_WGS.leftnorm.bcftools_qc.plink_qc_no_MIT.pca.projected.txt')
pcs
#add indiv id
specimens<-fread('~/tcwlab/ShareSpace/ROSMAP_Neuropatho/ROSMAP_biospecimen_metadata.csv')
pcs<-merge(pcs,specimens[,.(IID=specimenID,individualID)])
ggplot(pcs)+geom_point(aes(x=PC1,y=PC2))
ggplot(pcs)+geom_point(aes(x=PC2,y=PC3))
fwrite(pcs,'../singlecell-brain/outputs/05-ROSMAP_MIT_WGS/all_WGS_proj_in_MITpca/ROSMAP_WGS_geno_pcs.csv.gz')
pcsneu<-merge(pcs,merge(neuropathf,unique(donors_fprs[,.(projid,individualID)])),by='individualID')
ggplot(pcsneu)+geom_point(aes(x=PC3,y=genoPC3))#okish



