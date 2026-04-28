setwd("~/Desktop/LIFE4136/Rotation2/output")
list.files()
sampleTable <- data.frame(
  +   sampleName = c(
    +     "Fat1","Fat2","Fat3",
    +     "InVitro1","InVitro2","InVitro3","InVitro4","InVitro5"
    +   ),
  +   fileName = c(
    +     "Fat1_output.txt","Fat2_output.txt","Fat3_output.txt",
    +     "In_vitro1_output.txt","In_vitro2_output.txt","In_vitro3_output.txt",
    +     "In_vitro4_output.txt","In_vitro5_output.txt"
    +   ),
  +   condition = c(
    +     "Fat","Fat","Fat",
    +     "InVitro","InVitro","InVitro","InVitro","InVitro"
    +   )
  + )
> library(DESeq2)
> dds <- DESeqDataSetFromHTSeqCount(
  +   sampleTable = sampleTable,
  +   directory = ".",
  +   design = ~ condition
  + )
> dds <- DESeq(dds)
> vsd <- vst(dds, blind=FALSE)
> plotPCA(vsd, intgroup="condition")

### 1
library(DESeq2)
library(pheatmap)
### 2
setwd("~/Desktop/LIFE4136/Rotation2/output")

### 3
sampleTable <- data.frame(
  sampleName = c(
    "Fat1","Fat2","Fat3",
    "InVitro1","InVitro2","InVitro3","InVitro4","InVitro5"
  ),
  fileName = c(
    "Fat1_output.txt","Fat2_output.txt","Fat3_output.txt",
    "In_vitro1_output.txt","In_vitro2_output.txt","In_vitro3_output.txt",
    "In_vitro4_output.txt","In_vitro5_output.txt"
  ),
  condition = c(
    "Fat","Fat","Fat",
    "InVitro","InVitro","InVitro","InVitro","InVitro"
  )
)

### download htseq
dds <- DESeqDataSetFromHTSeqCount(
  sampleTable = sampleTable,
  directory = ".",
  design = ~ condition
)

### delete Fat3 and InVitro4
dds <- dds[, !(colnames(dds) %in% c("Fat3","InVitro4"))]

### restart DESeq
dds <- DESeq(dds)

###  VST 
vsd <- vst(dds, blind=FALSE)

###  PCA (without fat3 and in4)
plotPCA(vsd, intgroup="condition")

###  sample distance heatmap
sampleDists <- dist(t(assay(vsd)))
mat <- as.matrix(sampleDists)

pheatmap(mat,
         labels_row=colnames(dds),
         labels_col=colnames(dds),
         main="Sample distance heatmap (Fat3 & InVitro4 removed)")
library(ggplot2)



install.packages("ggrepel")
library(ggplot2)
library(ggrepel)

pcaData <- plotPCA(vsd, intgroup="condition", returnData=TRUE)

ggplot(pcaData, aes(PC1, PC2, color=condition, label=name)) +
  geom_point(size=4) +
  geom_text_repel(size=4) +
  xlab(paste0("PC1: ", round(attr(pcaData,"percentVar")[1]*100), "% variance")) +
  ylab(paste0("PC2: ", round(attr(pcaData,"percentVar")[2]*100), "% variance")) +
  theme_classic()

# 
library(DESeq2)
library(ggplot2)
if (!requireNamespace("ggrepel", quietly = TRUE)) install.packages("ggrepel")
library(ggrepel)

# find counts file
setwd("~/Desktop/LIFE4136/Rotation2/output")

# sampleTable(have Fat3 and InVitro4）
sampleTable_all <- data.frame(
  sampleName = c("Fat1","Fat2","Fat3","InVitro1","InVitro2","InVitro3","InVitro4","InVitro5"),
  fileName   = c("Fat1_output.txt","Fat2_output.txt","Fat3_output.txt",
                 "In_vitro1_output.txt","In_vitro2_output.txt","In_vitro3_output.txt",
                 "In_vitro4_output.txt","In_vitro5_output.txt"),
  condition  = c("Fat","Fat","Fat","InVitro","InVitro","InVitro","InVitro","InVitro")
)

# 3
dds_all <- DESeqDataSetFromHTSeqCount(
  sampleTable = sampleTable_all,
  directory   = ".",
  design      = ~ condition
)

dds_all <- DESeq(dds_all)
vsd_all <- vst(dds_all, blind = FALSE)

# 4) PCA  + labels
pcaData_all <- plotPCA(vsd_all, intgroup = "condition", returnData = TRUE)
percentVar  <- round(100 * attr(pcaData_all, "percentVar"))

ggplot(pcaData_all, aes(PC1, PC2, color = condition, label = name)) +
  geom_point(size = 4) +
  geom_text_repel(size = 4, max.overlaps = Inf) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  theme_classic()
