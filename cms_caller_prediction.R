
library("CMScaller")
library("randomForest")
library("limma")
library("Biobase")
library("gplots")
library("DESeq2")
library("preprocessCore")

counts = read.table(file ="coad_tcga_gdc/data_mrna_seq_read_counts.txt", header = TRUE,sep = "\t",row.names=1)
counts[1:4,1:10] #mostra la testa del file, ovvero le prime 5 linee
dim(counts) # le dimensioni della tabella caricata. numero di righe e colonne.

counts = replaceGeneId(counts, id.in = "symbol", id.out = "entrez")
counts[1:10,1:10] #mostra la testa del file, ovvero le prime 5 linee
dim(counts) # le dimensioni della tabella caricata. numero di righe e colonne.

par(mfrow=c(1,2)) #serve solo per creare una finestra vuota nella quale mettere i plot
res <- CMScaller(emat=counts, RNAseq=TRUE, FDR=0.05) # chiamo la funzione CMScaller che mi fa da classificatore  e salvo il risultato in res 
# CMScaller e' solo un Wrapper che all'intero chiama un algoritmo chiamato: "Nearest Template Prediction".
# questa funzione serve per scrivere il risultato res
head(res)
write.table(res,file = "prediction_table.txt", quote = FALSE,col.names = TRUE,sep = "\t")

res2=(t(res))[1,]
res3 = rep("T",length(res2))
res3[1:137] = "F"
res4=rbind(res2,res3)
rownames(res4)= c("type","train")
write.table(res4,file = "design_data_mrna_seq_read_counts.txt", quote = FALSE,col.names = TRUE,sep = "\t")
