GSE60450 小鼠 RNA-seq：edgeR 與基因集分析
================
教學練習
2026-12-03

- [1 使用說明](#1-使用說明)
- [2 研究目的](#2-研究目的)
- [3 分析流程](#3-分析流程)
- [4 執行前準備](#4-執行前準備)
- [5 R 程式碼與圖表](#5-r-程式碼與圖表)
  - [5.1 targets](#51-targets)
  - [5.2 group](#52-group)
  - [5.3 checkdownload](#53-checkdownload)
  - [5.4 readcounts](#54-readcounts)
  - [5.5 DGEList](#55-dgelist)
  - [5.6 symbols](#56-symbols)
  - [5.7 dropNAsymbols](#57-dropnasymbols)
  - [5.8 keep](#58-keep)
  - [5.9 filter](#59-filter)
  - [5.10 norm](#510-norm)
  - [5.11 mdsplot](#511-mdsplot)
  - [5.12 mdplot1](#512-mdplot1)
  - [5.13 mdplot11](#513-mdplot11)
  - [5.14 design](#514-design)
  - [5.15 estimateDisp](#515-estimatedisp)
  - [5.16 plotBCV](#516-plotbcv)
  - [5.17 glmQLFit](#517-glmqlfit)
  - [5.18 QLDisp](#518-qldisp)
  - [5.19 df-prior](#519-df-prior)
  - [5.20 B-PvsL](#520-b-pvsl)
  - [5.21 glmQLFTest](#521-glmqlftest)
  - [5.22 topTags](#522-toptags)
  - [5.23 decideTests](#523-decidetests)
  - [5.24 plotMDfit](#524-plotmdfit)
  - [5.25 treat](#525-treat)
  - [5.26 treatdecideTests](#526-treatdecidetests)
  - [5.27 plotMDtreat](#527-plotmdtreat)
  - [5.28 cpm](#528-cpm)
  - [5.29 order](#529-order)
  - [5.30 scale](#530-scale)
  - [5.31 heatmap](#531-heatmap)
  - [5.32 makeContrasts](#532-makecontrasts)
  - [5.33 anovaQLFtest](#533-anovaqlftest)
  - [5.34 complicatedContrasts](#534-complicatedcontrasts)
  - [5.35 complicatedQLTest](#535-complicatedqltest)
  - [5.36 kegga](#536-kegga)
  - [5.37 camera](#537-camera)
  - [5.38 id2indices-Mm-c2](#538-id2indices-mm-c2)
  - [5.39 cam-BVvsLV](#539-cam-bvvslv)
  - [5.40 barcode2](#540-barcode2)
  - [5.41 info](#541-info)
  - [5.42 camera fry comparison](#542-camera-fry-comparison)
  - [5.43 go fry](#543-go-fry)
  - [5.44 GSEA 單一路徑富集圖](#544-gsea-單一路徑富集圖)
  - [5.45 GSEA 多路徑表格圖](#545-gsea-多路徑表格圖)
  - [5.46 GSEA 氣泡圖](#546-gsea-氣泡圖)
- [6 自動摘要表格與資料檢查](#6-自動摘要表格與資料檢查)
- [7 重要問題、相容性與未驗證項目](#7-重要問題相容性與未驗證項目)
- [8 重現方式](#8-重現方式)

> **執行狀態：未執行。** 本轉換環境沒有 Rscript，因此所有圖、數值與顯著性結果都必須在具備資料、套件及網路的 R 環境中 Knit 後才能確認。

# 1 使用說明

本報告依原始 Word 的 RNA-seq 程式建立。原文件開頭提到 Control/Treatment 與長條圖，但實際程式是 GSE60450 的 Basal/Luminal × virgin/pregnant/lactating 差異表現、熱圖與基因集分析；**不虛構未提供的 Control/Treatment 資料或長條圖**。

# 2 研究目的

本練習示範以 **edgeR** 進行小鼠 RNA-seq 計數資料的品質檢查、正規化、差異表現分析與基因集分析。

# 3 分析流程

1.  讀取 `targets.txt` 樣本資訊與 GEO 計數資料。
2.  建立群組、DGEList，註解基因符號並過濾低表現基因。
3.  TMM 正規化、MDS/MD、BCV 與 QL dispersion 診斷圖。
4.  QL F-test、glmTreat、topTags 與差異表現摘要表。
5.  熱圖、複合對比、KEGG、CAMERA、FRY、GO 與 GSEA 圖表。
6.  輸出摘要表格、CSV 與 R sessionInfo。

# 4 執行前準備

請把 **`targets.txt`** 放在 `.Rmd` 相同資料夾；原始 Word 沒有附這個檔案。程式需要網路下載 GEO 計數資料、AnnotationHub 註解與基因集資料。原始程式的 MSigDB 舊版 `.rdata` 下載網址也可能失效。

``` r
cran_pkgs <- c("knitr", "rmarkdown", "ggplot2", "dplyr", "gplots", "msigdbr")
bioc_pkgs <- c("edgeR", "AnnotationDbi", "AnnotationHub", "fgsea")
missing_cran <- cran_pkgs[!vapply(cran_pkgs, requireNamespace, logical(1), quietly=TRUE)]
missing_bioc <- bioc_pkgs[!vapply(bioc_pkgs, requireNamespace, logical(1), quietly=TRUE)]
if (length(missing_cran) || length(missing_bioc)) {
  stop("缺少套件：", paste(c(missing_cran, missing_bioc), collapse=", "),
       "。CRAN: install.packages(missing_cran)；Bioconductor: BiocManager::install(missing_bioc)")
}
if (!file.exists("targets.txt")) stop("缺少 targets.txt：請提供與 GSE60450 計數矩陣欄位順序一致的樣本資料。")
```

**套件安裝（只需首次執行；請在 R Console 執行，不會在 Knit 時自動安裝）：**

``` r
install.packages(c("rmarkdown", "knitr", "ggplot2", "dplyr", "gplots", "msigdbr", "BiocManager"))
BiocManager::install(c("edgeR", "AnnotationDbi", "AnnotationHub", "fgsea"))
```

# 5 R 程式碼與圖表

## 5.1 targets

``` r
targets <- read.delim("targets.txt", stringsAsFactors=FALSE)
targets
```

    ##                GEO        SRA CellType    Status
    ## MCL1.DG GSM1480297 SRR1552450        B    virgin
    ## MCL1.DH GSM1480298 SRR1552451        B    virgin
    ## MCL1.DI GSM1480299 SRR1552452        B  pregnant
    ## MCL1.DJ GSM1480300 SRR1552453        B  pregnant
    ## MCL1.DK GSM1480301 SRR1552454        B lactating
    ## MCL1.DL GSM1480302 SRR1552455        B lactating
    ## MCL1.LA GSM1480291 SRR1552444        L    virgin
    ## MCL1.LB GSM1480292 SRR1552445        L    virgin
    ## MCL1.LC GSM1480293 SRR1552446        L  pregnant
    ## MCL1.LD GSM1480294 SRR1552447        L  pregnant
    ## MCL1.LE GSM1480295 SRR1552448        L lactating
    ## MCL1.LF GSM1480296 SRR1552449        L lactating

## 5.2 group

``` r
group <- paste(targets$CellType, targets$Status, sep=".")
group <- factor(group)
table(group)
```

    ## group
    ## B.lactating  B.pregnant    B.virgin L.lactating  L.pregnant    L.virgin 
    ##           2           2           2           2           2           2

``` r
levels(group)
```

    ## [1] "B.lactating" "B.pregnant"  "B.virgin"    "L.lactating" "L.pregnant" 
    ## [6] "L.virgin"

## 5.3 checkdownload

``` r
if( !file.exists("GSE60450_Lactation-GenewiseCounts.txt.gz") ) {
FileURL <- paste(
  "https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE60450",
  "format=file",
  "file=GSE60450_Lactation-GenewiseCounts.txt.gz",
  sep="&")
download.file(FileURL, "GSE60450_Lactation-GenewiseCounts.txt.gz", mode="wb")
}
```

## 5.4 readcounts

``` r
GenewiseCounts <- read.delim("GSE60450_Lactation-GenewiseCounts.txt.gz",
                             row.names="EntrezGeneID")
colnames(GenewiseCounts) <- substring(colnames(GenewiseCounts),1,7)
dim(GenewiseCounts)
```

    ## [1] 27179    13

``` r
head(GenewiseCounts)
```

    ##           Length MCL1.DG MCL1.DH MCL1.DI MCL1.DJ MCL1.DK MCL1.DL MCL1.LA
    ## 497097      3634     438     300      65     237     354     287       0
    ## 100503874   3259       1       0       1       1       0       4       0
    ## 100038431   1634       0       0       0       0       0       0       0
    ## 19888       9747       1       1       0       0       0       0      10
    ## 20671       3130     106     182      82     105      43      82      16
    ## 27395       4203     309     234     337     300     290     270     560
    ##           MCL1.LB MCL1.LC MCL1.LD MCL1.LE MCL1.LF
    ## 497097          0       0       0       0       0
    ## 100503874       0       0       0       0       0
    ## 100038431       0       0       0       0       0
    ## 19888           3      10       2       0       0
    ## 20671          25      18       8       3      10
    ## 27395         464     489     328     307     342

## 5.5 DGEList

``` r
library(edgeR)
y <- DGEList(GenewiseCounts[,-1], group=group,
             genes=GenewiseCounts[,1,drop=FALSE])
stopifnot(ncol(y) == length(group))
options(digits=3)
y$samples
```

    ##               group lib.size norm.factors
    ## MCL1.DG    B.virgin 23227641            1
    ## MCL1.DH    B.virgin 21777891            1
    ## MCL1.DI  B.pregnant 24100765            1
    ## MCL1.DJ  B.pregnant 22665371            1
    ## MCL1.DK B.lactating 21529331            1
    ## MCL1.DL B.lactating 20015386            1
    ## MCL1.LA    L.virgin 20392113            1
    ## MCL1.LB    L.virgin 21708152            1
    ## MCL1.LC  L.pregnant 22241607            1
    ## MCL1.LD  L.pregnant 21988240            1
    ## MCL1.LE L.lactating 24723827            1
    ## MCL1.LF L.lactating 24657293            1

## 5.6 symbols

**注意：** 原始文件用 `tail(names(mm_query), 1)` 取得 OrgDb；這並不保證是最新版本，且 AnnotationHub 需網路。

``` r
library(edgeR)
library(AnnotationDbi)
```

    ## Warning: package 'generics' was built under R version 4.6.2

``` r
library(AnnotationHub)
```

    ## Warning: package 'dbplyr' was built under R version 4.6.2

``` r
# 從 AnnotationHub 取得最新版小鼠 OrgDb 物件
ah <- AnnotationHub()
```

``` r
mm_query <- query(ah, c("OrgDb", "Mus musculus"))
if (length(mm_query) == 0L) stop("AnnotationHub 找不到 Mus musculus OrgDb")
latest_mm_id <- tail(names(mm_query), 1) # 原始選取邏輯；不保證一定是最新版

# 將載入的 SQLite 物件直接命名為 org.Mm.eg.db，保持下游程式碼一致相容
org.Mm.eg.db <- ah[[latest_mm_id]]
###################################

y$genes$Symbol <- mapIds(org.Mm.eg.db, rownames(y),
                         keytype="ENTREZID", column="SYMBOL")
head(y$genes)
```

    ##           Length  Symbol
    ## 497097      3634    Xkr4
    ## 100503874   3259 Gm19938
    ## 100038431   1634 Gm10568
    ## 19888       9747     Rp1
    ## 20671       3130   Sox17
    ## 27395       4203  Mrpl15

``` r
dim(y)
```

    ## [1] 27179    12

## 5.7 dropNAsymbols

``` r
y <- y[!is.na(y$genes$Symbol), ]
dim(y)
```

    ## [1] 25849    12

## 5.8 keep

``` r
keep <- rowSums(cpm(y) > 0.5) >= 2
table(keep)
```

    ## keep
    ## FALSE  TRUE 
    ## 10337 15512

## 5.9 filter

``` r
y <- y[keep, , keep.lib.sizes=FALSE]
```

## 5.10 norm

``` r
y <- calcNormFactors(y)
y$samples
```

    ##               group lib.size norm.factors
    ## MCL1.DG    B.virgin 23063623        1.237
    ## MCL1.DH    B.virgin 21605579        1.215
    ## MCL1.DI  B.pregnant 23898731        1.127
    ## MCL1.DJ  B.pregnant 22472363        1.069
    ## MCL1.DK B.lactating 21368155        1.036
    ## MCL1.DL B.lactating 19871760        1.087
    ## MCL1.LA    L.virgin 20185826        1.371
    ## MCL1.LB    L.virgin 21481150        1.368
    ## MCL1.LC  L.pregnant 22051402        1.005
    ## MCL1.LD  L.pregnant 21817537        0.923
    ## MCL1.LE L.lactating 24628528        0.528
    ## MCL1.LF L.lactating 24571027        0.533

## 5.11 mdsplot

``` r
pch <- c(0,1,2,15,16,17)
colors <- rep(c("darkgreen", "red", "blue"), 2)
plotMDS(y, col=colors[group], pch=pch[group])
legend("topleft", legend=levels(group), pch=pch, col=colors, ncol=2,cex=0.7)
```

<figure>
<img src="Word_to_RMarkdown_Practice_GitHub_files/figure-gfm/mdsplot-1.png" alt="The MDS plot of the data set. Samples are separated by the cell type in the first dimension, and by the mouse status in the second dimension." />
<figcaption aria-hidden="true">The MDS plot of the data set. Samples are separated by the cell type in the first dimension, and by the mouse status in the second dimension.</figcaption>
</figure>

## 5.12 mdplot1

``` r
plotMD(y, column=1)
abline(h=0, col="red", lty=2, lwd=2)
```

<figure>
<img src="Word_to_RMarkdown_Practice_GitHub_files/figure-gfm/mdplot1-1.png" alt="MD plot of log2-expression in sample 1 versus the average log2-expression across all other samples. Each point represents a gene, and the red line indicates a log-ratio of zero. The majority of points cluster around the red line." />
<figcaption aria-hidden="true">MD plot of log2-expression in sample 1 versus the average log2-expression across all other samples. Each point represents a gene, and the red line indicates a log-ratio of zero. The majority of points cluster around the red line.</figcaption>
</figure>

## 5.13 mdplot11

``` r
plotMD(y, column=11)
abline(h=0, col="red", lty=2, lwd=2)
```

<figure>
<img src="Word_to_RMarkdown_Practice_GitHub_files/figure-gfm/mdplot11-1.png" alt="MD plot of log2-expression in sample 11 versus the average log2-expression across all other samples. The plot shows a number of genes that are both highly expressed and highly up-regulated." />
<figcaption aria-hidden="true">MD plot of log2-expression in sample 11 versus the average log2-expression across all other samples. The plot shows a number of genes that are both highly expressed and highly up-regulated.</figcaption>
</figure>

## 5.14 design

``` r
design <- model.matrix(~0+group)
colnames(design) <- levels(group)
design
```

    ##    B.lactating B.pregnant B.virgin L.lactating L.pregnant L.virgin
    ## 1            0          0        1           0          0        0
    ## 2            0          0        1           0          0        0
    ## 3            0          1        0           0          0        0
    ## 4            0          1        0           0          0        0
    ## 5            1          0        0           0          0        0
    ## 6            1          0        0           0          0        0
    ## 7            0          0        0           0          0        1
    ## 8            0          0        0           0          0        1
    ## 9            0          0        0           0          1        0
    ## 10           0          0        0           0          1        0
    ## 11           0          0        0           1          0        0
    ## 12           0          0        0           1          0        0
    ## attr(,"assign")
    ## [1] 1 1 1 1 1 1
    ## attr(,"contrasts")
    ## attr(,"contrasts")$group
    ## [1] "contr.treatment"

## 5.15 estimateDisp

``` r
y <- estimateDisp(y, design, robust=TRUE)
```

## 5.16 plotBCV

``` r
plotBCV(y)
```

<figure>
<img src="Word_to_RMarkdown_Practice_GitHub_files/figure-gfm/plotBCV-1.png" alt="Scatterplot of the biological coefficient of variation (BCV) against the average abundance of each gene. The plot shows the square-root estimates of the common, trended and tagwise NB dispersions." />
<figcaption aria-hidden="true">Scatterplot of the biological coefficient of variation (BCV) against the average abundance of each gene. The plot shows the square-root estimates of the common, trended and tagwise NB dispersions.</figcaption>
</figure>

## 5.17 glmQLFit

``` r
fit <- glmQLFit(y, design, robust=TRUE)
head(fit$coefficients)
```

    ##        B.lactating B.pregnant B.virgin L.lactating L.pregnant L.virgin
    ## 497097      -11.13     -12.01   -11.22       -19.0     -19.03    -19.0
    ## 20671       -12.76     -12.51   -12.15       -14.5     -14.30    -14.1
    ## 27395       -11.27     -11.29   -11.52       -10.6     -10.86    -10.9
    ## 18777       -10.15     -10.20   -10.76       -10.1     -10.38    -10.4
    ## 21399        -9.89      -9.73    -9.78       -10.2      -9.96    -10.0
    ## 58175       -16.15     -14.84   -15.98       -13.3     -12.28    -12.0

``` r
save(y, group, design, fit, file="CP3_QLfit.RData") 
#新的 下次執行就直接跳到此行即可
#load("CP3_QLfit.RData")
#library(edgeR)
```

## 5.18 QLDisp

``` r
plotQLDisp(fit)
```

<div class="figure">

<img src="Word_to_RMarkdown_Practice_GitHub_files/figure-gfm/QLDisp-1.png" alt="A plot of the quarter-root QL dispersion against the average abundance of each gene. Estimates are shown for the raw (before EB moderation), trended and squeezed (after EB moderation) dispersions. Note that the QL dispersions and trend shown here are relative to the NB dispersion trend shown in the BCV plot." width="3.8in" />
<p class="caption">

A plot of the quarter-root QL dispersion against the average abundance of each gene. Estimates are shown for the raw (before EB moderation), trended and squeezed (after EB moderation) dispersions. Note that the QL dispersions and trend shown here are relative to the NB dispersion trend shown in the BCV plot.
</p>

</div>

## 5.19 df-prior

``` r
summary(fit$df.prior)
```

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##    6.27    6.27    6.27    6.27    6.27    6.27

## 5.20 B-PvsL

``` r
B.LvsP <- makeContrasts(B.lactating-B.pregnant, levels=design)
```

## 5.21 glmQLFTest

``` r
res <- glmQLFTest(fit, contrast=B.LvsP)
```

## 5.22 topTags

``` r
topTags(res)
```

    ## Coefficient:  1*B.lactating -1*B.pregnant 
    ##        Length  Symbol logFC logCPM   F   PValue      FDR
    ## 211577   2006  Mrgprf  5.15   2.75 471 8.48e-13 1.31e-08
    ## 140474  11281    Muc4 -7.18   6.06 338 4.96e-11 3.26e-07
    ## 12992     765 Csn1s2b  6.08  10.19 431 6.31e-11 3.26e-07
    ## 24117    2242    Wif1 -1.82   6.77 288 1.47e-10 5.69e-07
    ## 21953     667   Tnni2  5.75   3.87 357 1.94e-10 6.01e-07
    ## 226101   7094    Myof  2.32   6.45 310 4.46e-10 9.24e-07
    ## 381290   8292  Atp2b4  2.14   6.15 309 4.56e-10 9.24e-07
    ## 14621    1445    Gjb4 -4.54   5.55 235 5.34e-10 9.24e-07
    ## 12740    1812   Cldn4 -5.32   9.88 300 5.36e-10 9.24e-07
    ## 78896     888   Ecrg4 -2.81   6.69 228 6.49e-10 1.01e-06

## 5.23 decideTests

``` r
is.de <- decideTests(res) #改decideTestsDGE
summary(is.de)
```

    ##        1*B.lactating -1*B.pregnant
    ## Down                          2789
    ## NotSig                       10145
    ## Up                            2578

## 5.24 plotMDfit

``` r
plotMD(res, status=is.de, values=c(1,-1), col=c("red","blue"),
       legend="topright")
```

<figure>
<img src="Word_to_RMarkdown_Practice_GitHub_files/figure-gfm/plotMDfit-1.png" alt="MD plot showing the log-fold change and average abundance of each gene. Significantly up and down DE genes are highlighted in red and blue, respectively." />
<figcaption aria-hidden="true">MD plot showing the log-fold change and average abundance of each gene. Significantly up and down DE genes are highlighted in red and blue, respectively.</figcaption>
</figure>

## 5.25 treat

``` r
tr <- glmTreat(fit, contrast=B.LvsP, lfc=log2(1.5))
topTags(tr)
```

    ## Coefficient:  1*B.lactating -1*B.pregnant 
    ##        Length  Symbol logFC unshrunk.logFC logCPM   PValue      FDR
    ## 211577   2006  Mrgprf  5.15           5.15   2.75 1.47e-12 2.29e-08
    ## 12992     765 Csn1s2b  6.08           6.09  10.19 8.33e-11 4.38e-07
    ## 140474  11281    Muc4 -7.18          -7.34   6.06 8.48e-11 4.38e-07
    ## 21953     667   Tnni2  5.75           5.76   3.87 2.55e-10 9.89e-07
    ## 12740    1812   Cldn4 -5.32          -5.33   9.88 7.32e-10 2.23e-06
    ## 14621    1445    Gjb4 -4.54          -4.54   5.55 8.62e-10 2.23e-06
    ## 226101   7094    Myof  2.32           2.32   6.45 2.04e-09 3.51e-06
    ## 14620    1922    Gjb3 -3.58          -3.58   5.51 2.06e-09 3.51e-06
    ## 78896     888   Ecrg4 -2.81          -2.81   6.69 2.07e-09 3.51e-06
    ## 24117    2242    Wif1 -1.82          -1.82   6.77 2.27e-09 3.51e-06

## 5.26 treatdecideTests

``` r
is.de <- decideTests(tr) #改decideTestsDGE
summary(is.de)
```

    ##        1*B.lactating -1*B.pregnant
    ## Down                           708
    ## NotSig                       14403
    ## Up                             401

## 5.27 plotMDtreat

``` r
plotMD(tr, status=is.de, values=c(1,-1), col=c("red","blue"),
       legend="topright")
```

<figure>
<img src="Word_to_RMarkdown_Practice_GitHub_files/figure-gfm/plotMDtreat-1.png" alt="MD plot showing the log-fold change and average abundance of each gene. Genes with fold-changes significantly greater than 1.5 are highlighted." />
<figcaption aria-hidden="true">MD plot showing the log-fold change and average abundance of each gene. Genes with fold-changes significantly greater than 1.5 are highlighted.</figcaption>
</figure>

## 5.28 cpm

``` r
logCPM <- cpm(y, prior.count=2, log=TRUE)
rownames(logCPM) <- y$genes$Symbol
colnames(logCPM) <- paste(y$samples$group, seq_len(ncol(logCPM)), sep="-") # 避免固定 1:2 的回收問題
```

## 5.29 order

``` r
o <- order(tr$table$PValue)
logCPM <- logCPM[o[1:30],]
```

## 5.30 scale

``` r
logCPM <- t(scale(t(logCPM)))
```

## 5.31 heatmap

``` r
library(gplots)
```

    ## Warning: package 'gplots' was built under R version 4.6.2

``` r
col.pan <- colorpanel(100, "blue", "white", "red")
heatmap.2(logCPM, col=col.pan, Rowv=TRUE, scale="none", 
    trace="none", dendrogram="both", cexRow=1, cexCol=1.4, density.info="none",
    margin=c(10,9), lhei=c(2,10), lwid=c(2,6))
```

![](Word_to_RMarkdown_Practice_GitHub_files/figure-gfm/heatmap-1.png)<!-- -->

## 5.32 makeContrasts

``` r
con <- makeContrasts(
     L.PvsL = L.pregnant - L.lactating,
     L.VvsL = L.virgin - L.lactating,
     L.VvsP = L.virgin - L.pregnant, levels=design)
```

## 5.33 anovaQLFtest

``` r
res <- glmQLFTest(fit, contrast=con)
topTags(res)
```

    ## Coefficient:  LR test on 2 degrees of freedom 
    ##       Length  Symbol logFC.L.PvsL logFC.L.VvsL logFC.L.VvsP logCPM    F
    ## 19242   2021     Ptn        -1.54         7.26         8.80   7.98 2437
    ## 13645   4757     Egf        -5.36        -7.22        -1.86   3.68 1202
    ## 12992    765 Csn1s2b        -8.55       -11.36        -2.81  10.19 1143
    ## 11941   7050  Atp2b2        -7.37       -10.56        -3.19   6.61 1124
    ## 83492   2382   Gsdmc        -4.84       -11.35        -6.51   3.17  453
    ## 15439   1345      Hp         1.08         5.42         4.34   4.94  997
    ## 52150   4089   Kcnk6        -2.42        -7.00        -4.58   5.92  984
    ## 14183   5346   Fgfr2        -1.15         3.95         5.10   7.39  949
    ## 17068    691    Ly6d         3.42         9.24         5.82   4.69  872
    ## 20856   1793    Stc2        -1.81         3.20         5.01   6.11  891
    ##         PValue      FDR
    ## 19242 1.12e-16 1.73e-12
    ## 13645 8.96e-15 5.50e-11
    ## 12992 1.15e-14 5.50e-11
    ## 11941 1.42e-14 5.50e-11
    ## 83492 2.35e-14 6.31e-11
    ## 15439 2.83e-14 6.31e-11
    ## 52150 2.85e-14 6.31e-11
    ## 14183 3.56e-14 6.89e-11
    ## 17068 4.89e-14 7.81e-11
    ## 20856 5.22e-14 7.81e-11

## 5.34 complicatedContrasts

``` r
con <- makeContrasts(
     (L.lactating-L.pregnant)-(B.lactating-B.pregnant), 
     levels=design)
```

## 5.35 complicatedQLTest

``` r
res <- glmQLFTest(fit, contrast=con)
topTags(res)
```

    ## Coefficient:  -1*B.lactating 1*B.pregnant 1*L.lactating -1*L.pregnant 
    ##        Length   Symbol logFC logCPM   F   PValue      FDR
    ## 19041    6277      Ppl -4.62   6.97 511 2.25e-11 3.49e-07
    ## 231991   2873    Creb5 -5.61   4.88 426 6.74e-11 3.61e-07
    ## 20512    4206   Slc1a3  5.03   3.66 427 6.97e-11 3.61e-07
    ## 67547    3707  Slc39a8  6.19   5.08 377 1.38e-10 4.86e-07
    ## 217294   1952 BC006965 -3.88   4.68 370 1.57e-10 4.86e-07
    ## 13358    1678  Slc25a1  3.47   7.50 351 2.14e-10 5.13e-07
    ## 14598    2022     Ggt1  3.18   6.38 346 2.32e-10 5.13e-07
    ## 192166   4558    Sardh  2.92   5.11 335 2.79e-10 5.35e-07
    ## 19659    2628     Rbp1 -4.39   6.83 329 3.10e-10 5.35e-07
    ## 20440    4836  St6gal1  3.35   7.61 300 5.42e-10 8.40e-07

## 5.36 kegga

``` r
keg <- kegga(tr, species="Mm")
topKEGG(keg, n=15, truncate=34)
```

    ##                                     Pathway   N Up Down     P.Up   P.Down
    ## mmu04110                         Cell cycle 153  0   31 1.00e+00 1.82e-12
    ## mmu03008 Ribosome biogenesis in eukaryot...  75  0   19 1.00e+00 6.86e-10
    ## mmu05150    Staphylococcus aureus infection  47  3   11 1.21e-01 6.41e-06
    ## mmu04911                  Insulin secretion  61  9    5 2.49e-05 1.45e-01
    ## mmu01232              Nucleotide metabolism  76  1   13 8.64e-01 3.57e-05
    ## mmu04382       Cornified envelope formation 138 13   11 6.02e-05 5.11e-02
    ## mmu04972               Pancreatic secretion  69  9    4 6.78e-05 3.87e-01
    ## mmu00240              Pyrimidine metabolism  51  0   10 1.00e+00 8.60e-05
    ## mmu00100               Steroid biosynthesis  19  5    0 9.71e-05 1.00e+00
    ## mmu04925 Aldosterone synthesis and secre...  77  9    6 1.61e-04 1.39e-01
    ## mmu05323               Rheumatoid arthritis  66  1   11 8.23e-01 1.79e-04
    ## mmu04970                 Salivary secretion  64  8    7 2.32e-04 2.61e-02
    ## mmu00900    Terpenoid backbone biosynthesis  23  5    0 2.58e-04 1.00e+00
    ## mmu05144                            Malaria  38  2    8 2.58e-01 2.62e-04
    ## mmu04640         Hematopoietic cell lineage  60  3   10 2.02e-01 3.50e-04

## 5.37 camera

**注意：** 下面依賴歷史 MSigDB `mouse_c2_v5p1.rdata`；來源若失效，後續 CAMERA/FRY 與 barcodeplot 無法繼續，不能當作已驗證成功。

``` r
load(url("http://bioinf.wehi.edu.au/software/MSigDB/mouse_c2_v5p1.rdata")) # 舊版遠端檔案可能無法取得
```

## 5.38 id2indices-Mm-c2

``` r
idx <- ids2indices(Mm.c2,id=rownames(y))
```

## 5.39 cam-BVvsLV

``` r
BvsL.v <- makeContrasts(B.virgin - L.virgin, levels=design)
cam <- camera(y, idx, design, contrast=BvsL.v, inter.gene.cor=0.01)
options(digits=2)
head(cam,14)
```

    ##                                                     NGenes Direction  PValue
    ## LIM_MAMMARY_STEM_CELL_UP                               781        Up 3.2e-43
    ## LIM_MAMMARY_LUMINAL_MATURE_DN                          168        Up 6.1e-25
    ## SASAI_RESISTANCE_TO_NEOPLASTIC_TRANSFROMATION           80        Up 5.2e-20
    ## LIM_MAMMARY_STEM_CELL_DN                               664      Down 2.3e-19
    ## FARMER_BREAST_CANCER_CLUSTER_4                          74        Up 3.0e-19
    ## NABA_BASEMENT_MEMBRANES                                 52        Up 1.2e-17
    ## HAEGERSTRAND_RESPONSE_TO_IMATINIB                       35        Up 3.5e-17
    ## ROZANOV_MMP14_TARGETS_SUBSET                            83        Up 5.6e-16
    ## REACTOME_COLLAGEN_FORMATION                             70        Up 1.1e-15
    ## REACTOME_NCAM1_INTERACTIONS                             71        Up 1.7e-15
    ## OXFORD_RALB_TARGETS_UP                                  27        Up 3.9e-15
    ## ANASTASSIOU_CANCER_MESENCHYMAL_TRANSITION_SIGNATURE    148        Up 7.5e-15
    ## PAPASPYRIDONOS_UNSTABLE_ATEROSCLEROTIC_PLAQUE_DN        68        Up 1.9e-14
    ## LIM_MAMMARY_LUMINAL_PROGENITOR_UP                       92      Down 1.9e-14
    ##                                                         FDR
    ## LIM_MAMMARY_STEM_CELL_UP                            1.5e-39
    ## LIM_MAMMARY_LUMINAL_MATURE_DN                       1.5e-21
    ## SASAI_RESISTANCE_TO_NEOPLASTIC_TRANSFROMATION       8.2e-17
    ## LIM_MAMMARY_STEM_CELL_DN                            2.7e-16
    ## FARMER_BREAST_CANCER_CLUSTER_4                      2.8e-16
    ## NABA_BASEMENT_MEMBRANES                             9.5e-15
    ## HAEGERSTRAND_RESPONSE_TO_IMATINIB                   2.3e-14
    ## ROZANOV_MMP14_TARGETS_SUBSET                        3.3e-13
    ## REACTOME_COLLAGEN_FORMATION                         5.7e-13
    ## REACTOME_NCAM1_INTERACTIONS                         7.8e-13
    ## OXFORD_RALB_TARGETS_UP                              1.7e-12
    ## ANASTASSIOU_CANCER_MESENCHYMAL_TRANSITION_SIGNATURE 3.0e-12
    ## PAPASPYRIDONOS_UNSTABLE_ATEROSCLEROTIC_PLAQUE_DN    6.1e-12
    ## LIM_MAMMARY_LUMINAL_PROGENITOR_UP                   6.1e-12

## 5.40 barcode2

``` r
res <- glmQLFTest(fit, contrast=BvsL.v)
barcodeplot(res$table$logFC,
            index=idx[["LIM_MAMMARY_STEM_CELL_UP"]],
            index2=idx[["LIM_MAMMARY_STEM_CELL_DN"]],
            labels=c("B.virgin","L.virgin"),
            main="LIM_MAMMARY_STEM_CELL",
            alpha=1)
```

<div class="figure">

<img src="Word_to_RMarkdown_Practice_GitHub_files/figure-gfm/barcode2-1.png" alt="Barcode plot showing strong enrichment of mammary stem cell signature in the stem cell vs luminal cell comparison. Red bars show up signature genes, blue bars show down genes. The worms show relative enrichment." width="5.4in" height="4.3in" />
<p class="caption">

Barcode plot showing strong enrichment of mammary stem cell signature in the stem cell vs luminal cell comparison. Red bars show up signature genes, blue bars show down genes. The worms show relative enrichment.
</p>

</div>

## 5.41 info

``` r
sessionInfo()
```

    ## R version 4.6.1 (2026-06-24 ucrt)
    ## Platform: x86_64-w64-mingw32/x64
    ## Running under: Windows 11 x64 (build 26300)
    ## 
    ## Matrix products: default
    ##   LAPACK version 3.12.1
    ## 
    ## locale:
    ## [1] LC_COLLATE=Chinese (Traditional)_Taiwan.utf8 
    ## [2] LC_CTYPE=Chinese (Traditional)_Taiwan.utf8   
    ## [3] LC_MONETARY=Chinese (Traditional)_Taiwan.utf8
    ## [4] LC_NUMERIC=C                                 
    ## [5] LC_TIME=Chinese (Traditional)_Taiwan.utf8    
    ## 
    ## time zone: Asia/Taipei
    ## tzcode source: internal
    ## 
    ## attached base packages:
    ## [1] stats4    stats     graphics  grDevices utils     datasets  methods  
    ## [8] base     
    ## 
    ## other attached packages:
    ##  [1] gplots_3.3.0         AnnotationHub_4.2.2  BiocFileCache_3.2.0 
    ##  [4] dbplyr_2.6.0         AnnotationDbi_1.74.0 IRanges_2.46.0      
    ##  [7] S4Vectors_0.50.3     Biobase_2.72.0       BiocGenerics_0.58.1 
    ## [10] generics_0.1.4       edgeR_4.10.7         limma_3.68.5        
    ## 
    ## loaded via a namespace (and not attached):
    ##  [1] fastmatch_1.1-8     KEGGREST_1.52.2     gtable_0.3.6       
    ##  [4] httr2_1.3.0         xfun_0.62           ggplot2_4.0.4      
    ##  [7] caTools_1.18.4      lattice_0.23-1      vctrs_0.7.3        
    ## [10] tools_4.6.1         bitops_1.1-0        parallel_4.6.1     
    ## [13] curl_8.1.0          tibble_3.3.1        RSQLite_3.53.3     
    ## [16] blob_1.3.0          pkgconfig_2.0.3     Matrix_1.7-6       
    ## [19] KernSmooth_2.23-27  data.table_1.18.6.1 RColorBrewer_1.1-3 
    ## [22] S7_0.2.2            assertthat_0.2.1    lifecycle_1.0.5    
    ## [25] compiler_4.6.1      farver_2.1.2        Biostrings_2.80.2  
    ## [28] statmod_1.5.2       fgsea_1.38.0        codetools_0.2-20   
    ## [31] Seqinfo_1.2.0       htmltools_0.5.9     yaml_2.3.12        
    ## [34] pillar_1.11.1       crayon_1.5.3        BiocParallel_1.46.0
    ## [37] cachem_1.1.0        gtools_3.9.5        tidyselect_1.2.1   
    ## [40] locfit_1.5-9.12     digest_0.6.39       purrr_1.2.2        
    ## [43] dplyr_1.2.1         BiocVersion_3.23.1  cowplot_1.2.0      
    ## [46] fastmap_1.2.0       grid_4.6.1          cli_3.6.6          
    ## [49] magrittr_2.0.5      withr_3.0.3         rappdirs_0.3.4     
    ## [52] filelock_1.0.3      scales_1.4.0        bit64_4.8.6        
    ## [55] rmarkdown_2.32      XVector_0.52.0      httr_1.4.9         
    ## [58] bit_4.6.0           otel_0.3.0          png_0.1-9          
    ## [61] memoise_2.0.1       evaluate_1.0.5      knitr_1.52         
    ## [64] msigdbr_26.1.1      rlang_1.3.0         Rcpp_1.1.2         
    ## [67] glue_1.8.1          DBI_1.3.0           BiocManager_1.30.27
    ## [70] rstudioapi_0.19.0   R6_2.6.1

## 5.42 camera fry comparison

``` r
###
# ==========================================
# Same contrast for CAMERA and FRY
# Basal virgin vs Luminal virgin
# ==========================================

BvsL.v <- makeContrasts(
  B.virgin - L.virgin,
  levels = design
)

# CAMERA
cam <- camera(
  y,
  index = idx,
  design = design,
  contrast = BvsL.v,
  inter.gene.cor = 0.01
)

head(cam, 15)
```

    ##                                                     NGenes Direction  PValue
    ## LIM_MAMMARY_STEM_CELL_UP                               781        Up 3.2e-43
    ## LIM_MAMMARY_LUMINAL_MATURE_DN                          168        Up 6.1e-25
    ## SASAI_RESISTANCE_TO_NEOPLASTIC_TRANSFROMATION           80        Up 5.2e-20
    ## LIM_MAMMARY_STEM_CELL_DN                               664      Down 2.3e-19
    ## FARMER_BREAST_CANCER_CLUSTER_4                          74        Up 3.0e-19
    ## NABA_BASEMENT_MEMBRANES                                 52        Up 1.2e-17
    ## HAEGERSTRAND_RESPONSE_TO_IMATINIB                       35        Up 3.5e-17
    ## ROZANOV_MMP14_TARGETS_SUBSET                            83        Up 5.6e-16
    ## REACTOME_COLLAGEN_FORMATION                             70        Up 1.1e-15
    ## REACTOME_NCAM1_INTERACTIONS                             71        Up 1.7e-15
    ## OXFORD_RALB_TARGETS_UP                                  27        Up 3.9e-15
    ## ANASTASSIOU_CANCER_MESENCHYMAL_TRANSITION_SIGNATURE    148        Up 7.5e-15
    ## PAPASPYRIDONOS_UNSTABLE_ATEROSCLEROTIC_PLAQUE_DN        68        Up 1.9e-14
    ## LIM_MAMMARY_LUMINAL_PROGENITOR_UP                       92      Down 1.9e-14
    ## WESTON_VEGFA_TARGETS_6HR                               109        Up 2.0e-14
    ##                                                         FDR
    ## LIM_MAMMARY_STEM_CELL_UP                            1.5e-39
    ## LIM_MAMMARY_LUMINAL_MATURE_DN                       1.5e-21
    ## SASAI_RESISTANCE_TO_NEOPLASTIC_TRANSFROMATION       8.2e-17
    ## LIM_MAMMARY_STEM_CELL_DN                            2.7e-16
    ## FARMER_BREAST_CANCER_CLUSTER_4                      2.8e-16
    ## NABA_BASEMENT_MEMBRANES                             9.5e-15
    ## HAEGERSTRAND_RESPONSE_TO_IMATINIB                   2.3e-14
    ## ROZANOV_MMP14_TARGETS_SUBSET                        3.3e-13
    ## REACTOME_COLLAGEN_FORMATION                         5.7e-13
    ## REACTOME_NCAM1_INTERACTIONS                         7.8e-13
    ## OXFORD_RALB_TARGETS_UP                              1.7e-12
    ## ANASTASSIOU_CANCER_MESENCHYMAL_TRANSITION_SIGNATURE 3.0e-12
    ## PAPASPYRIDONOS_UNSTABLE_ATEROSCLEROTIC_PLAQUE_DN    6.1e-12
    ## LIM_MAMMARY_LUMINAL_PROGENITOR_UP                   6.1e-12
    ## WESTON_VEGFA_TARGETS_6HR                            6.1e-12

``` r
# FRY
fry_result <- fry(
  y,
  index = idx,
  design = design,
  contrast = BvsL.v
)

head(fry_result, 15)
```

    ##                                                                          NGenes
    ## REACTOME_A_TETRASACCHARIDE_LINKER_SEQUENCE_IS_REQUIRED_FOR_GAG_SYNTHESIS     22
    ## REACTOME_N_GLYCAN_ANTENNAE_ELONGATION_IN_THE_MEDIAL_TRANS_GOLGI              17
    ## REACTOME_PRE_NOTCH_EXPRESSION_AND_PROCESSING                                 52
    ## WATANABE_ULCERATIVE_COLITIS_WITH_CANCER_UP                                   35
    ## ALONSO_METASTASIS_EMT_DN                                                     10
    ## LEI_HOXC8_TARGETS_UP                                                         16
    ## HIRSCH_CELLULAR_TRANSFORMATION_SIGNATURE_DN                                 211
    ## LIM_MAMMARY_LUMINAL_MATURE_DN                                               168
    ## ST_WNT_BETA_CATENIN_PATHWAY                                                  46
    ## BIOCARTA_ALK_PATHWAY                                                         39
    ## REACTOME_CHONDROITIN_SULFATE_DERMATAN_SULFATE_METABOLISM                     48
    ## ROZANOV_MMP14_CORRELATED                                                     21
    ## DOUGLAS_BMI1_TARGETS_UP                                                     858
    ## LIAO_METASTASIS                                                             830
    ## REACTOME_DSCAM_INTERACTIONS                                                  15
    ##                                                                          Direction
    ## REACTOME_A_TETRASACCHARIDE_LINKER_SEQUENCE_IS_REQUIRED_FOR_GAG_SYNTHESIS        Up
    ## REACTOME_N_GLYCAN_ANTENNAE_ELONGATION_IN_THE_MEDIAL_TRANS_GOLGI                 Up
    ## REACTOME_PRE_NOTCH_EXPRESSION_AND_PROCESSING                                    Up
    ## WATANABE_ULCERATIVE_COLITIS_WITH_CANCER_UP                                      Up
    ## ALONSO_METASTASIS_EMT_DN                                                        Up
    ## LEI_HOXC8_TARGETS_UP                                                            Up
    ## HIRSCH_CELLULAR_TRANSFORMATION_SIGNATURE_DN                                     Up
    ## LIM_MAMMARY_LUMINAL_MATURE_DN                                                   Up
    ## ST_WNT_BETA_CATENIN_PATHWAY                                                     Up
    ## BIOCARTA_ALK_PATHWAY                                                            Up
    ## REACTOME_CHONDROITIN_SULFATE_DERMATAN_SULFATE_METABOLISM                        Up
    ## ROZANOV_MMP14_CORRELATED                                                        Up
    ## DOUGLAS_BMI1_TARGETS_UP                                                         Up
    ## LIAO_METASTASIS                                                                 Up
    ## REACTOME_DSCAM_INTERACTIONS                                                   Down
    ##                                                                           PValue
    ## REACTOME_A_TETRASACCHARIDE_LINKER_SEQUENCE_IS_REQUIRED_FOR_GAG_SYNTHESIS 1.4e-09
    ## REACTOME_N_GLYCAN_ANTENNAE_ELONGATION_IN_THE_MEDIAL_TRANS_GOLGI          1.8e-09
    ## REACTOME_PRE_NOTCH_EXPRESSION_AND_PROCESSING                             2.1e-09
    ## WATANABE_ULCERATIVE_COLITIS_WITH_CANCER_UP                               2.4e-09
    ## ALONSO_METASTASIS_EMT_DN                                                 2.8e-09
    ## LEI_HOXC8_TARGETS_UP                                                     3.9e-09
    ## HIRSCH_CELLULAR_TRANSFORMATION_SIGNATURE_DN                              4.8e-09
    ## LIM_MAMMARY_LUMINAL_MATURE_DN                                            5.0e-09
    ## ST_WNT_BETA_CATENIN_PATHWAY                                              5.5e-09
    ## BIOCARTA_ALK_PATHWAY                                                     5.8e-09
    ## REACTOME_CHONDROITIN_SULFATE_DERMATAN_SULFATE_METABOLISM                 7.8e-09
    ## ROZANOV_MMP14_CORRELATED                                                 8.1e-09
    ## DOUGLAS_BMI1_TARGETS_UP                                                  8.3e-09
    ## LIAO_METASTASIS                                                          9.0e-09
    ## REACTOME_DSCAM_INTERACTIONS                                              9.2e-09
    ##                                                                              FDR
    ## REACTOME_A_TETRASACCHARIDE_LINKER_SEQUENCE_IS_REQUIRED_FOR_GAG_SYNTHESIS 2.7e-06
    ## REACTOME_N_GLYCAN_ANTENNAE_ELONGATION_IN_THE_MEDIAL_TRANS_GOLGI          2.7e-06
    ## REACTOME_PRE_NOTCH_EXPRESSION_AND_PROCESSING                             2.7e-06
    ## WATANABE_ULCERATIVE_COLITIS_WITH_CANCER_UP                               2.7e-06
    ## ALONSO_METASTASIS_EMT_DN                                                 2.7e-06
    ## LEI_HOXC8_TARGETS_UP                                                     2.7e-06
    ## HIRSCH_CELLULAR_TRANSFORMATION_SIGNATURE_DN                              2.7e-06
    ## LIM_MAMMARY_LUMINAL_MATURE_DN                                            2.7e-06
    ## ST_WNT_BETA_CATENIN_PATHWAY                                              2.7e-06
    ## BIOCARTA_ALK_PATHWAY                                                     2.7e-06
    ## REACTOME_CHONDROITIN_SULFATE_DERMATAN_SULFATE_METABOLISM                 2.8e-06
    ## ROZANOV_MMP14_CORRELATED                                                 2.8e-06
    ## DOUGLAS_BMI1_TARGETS_UP                                                  2.8e-06
    ## LIAO_METASTASIS                                                          2.8e-06
    ## REACTOME_DSCAM_INTERACTIONS                                              2.8e-06
    ##                                                                          PValue.Mixed
    ## REACTOME_A_TETRASACCHARIDE_LINKER_SEQUENCE_IS_REQUIRED_FOR_GAG_SYNTHESIS      2.2e-10
    ## REACTOME_N_GLYCAN_ANTENNAE_ELONGATION_IN_THE_MEDIAL_TRANS_GOLGI               3.6e-09
    ## REACTOME_PRE_NOTCH_EXPRESSION_AND_PROCESSING                                  5.6e-09
    ## WATANABE_ULCERATIVE_COLITIS_WITH_CANCER_UP                                    5.8e-12
    ## ALONSO_METASTASIS_EMT_DN                                                      3.8e-09
    ## LEI_HOXC8_TARGETS_UP                                                          3.1e-09
    ## HIRSCH_CELLULAR_TRANSFORMATION_SIGNATURE_DN                                   1.0e-09
    ## LIM_MAMMARY_LUMINAL_MATURE_DN                                                 8.3e-11
    ## ST_WNT_BETA_CATENIN_PATHWAY                                                   8.7e-11
    ## BIOCARTA_ALK_PATHWAY                                                          3.1e-11
    ## REACTOME_CHONDROITIN_SULFATE_DERMATAN_SULFATE_METABOLISM                      2.0e-10
    ## ROZANOV_MMP14_CORRELATED                                                      1.2e-09
    ## DOUGLAS_BMI1_TARGETS_UP                                                       4.8e-11
    ## LIAO_METASTASIS                                                               4.9e-11
    ## REACTOME_DSCAM_INTERACTIONS                                                   1.3e-08
    ##                                                                          FDR.Mixed
    ## REACTOME_A_TETRASACCHARIDE_LINKER_SEQUENCE_IS_REQUIRED_FOR_GAG_SYNTHESIS   9.5e-10
    ## REACTOME_N_GLYCAN_ANTENNAE_ELONGATION_IN_THE_MEDIAL_TRANS_GOLGI            6.3e-09
    ## REACTOME_PRE_NOTCH_EXPRESSION_AND_PROCESSING                               9.1e-09
    ## WATANABE_ULCERATIVE_COLITIS_WITH_CANCER_UP                                 3.3e-10
    ## ALONSO_METASTASIS_EMT_DN                                                   6.6e-09
    ## LEI_HOXC8_TARGETS_UP                                                       5.7e-09
    ## HIRSCH_CELLULAR_TRANSFORMATION_SIGNATURE_DN                                2.5e-09
    ## LIM_MAMMARY_LUMINAL_MATURE_DN                                              6.1e-10
    ## ST_WNT_BETA_CATENIN_PATHWAY                                                6.2e-10
    ## BIOCARTA_ALK_PATHWAY                                                       4.6e-10
    ## REACTOME_CHONDROITIN_SULFATE_DERMATAN_SULFATE_METABOLISM                   9.0e-10
    ## ROZANOV_MMP14_CORRELATED                                                   2.8e-09
    ## DOUGLAS_BMI1_TARGETS_UP                                                    5.0e-10
    ## LIAO_METASTASIS                                                            5.0e-10
    ## REACTOME_DSCAM_INTERACTIONS                                                1.8e-08

``` r
write.csv(fry_result, file = "fry_BvsL_results.csv", row.names = TRUE)

#                    MSigDB mouse C2
#                           ↓
#                          idx
#                    ┌──────┴──────┐
#                    ↓             ↓
#                 CAMERA           FRY
#                    ↓             ↓
#             Competitive       Self-contained
#                 test             test
#
#
#
#CAMERA 和 FRY 最重要的差別
#CAMERA 問：
#這個 pathway 的 genes，是否比「其他 genes」表現出更強的 differential expression？
#因此是 competitive gene-set test。

#FRY 問：
#這個 pathway 本身是否有 differential expression 的證據？
#因此是 self-contained gene-set test。

#所以同一個 pathway 有可能：
#FRY       significant
#CAMERA    not significant

#這並不矛盾。

#因為 FRY 說：「這群 genes 有變。」

#而 CAMERA 的要求更像：「這群 genes 不只要變，而且要比其他 genes 更突出。」
```

## 5.43 go fry

此段使用 `msigdbr` 取得 GO gene sets；來源文件註解宣稱某 GO ID 無匹配基因，但未經實際執行驗證。

``` r
# ============================================================
#to test for particular gene expression signatures or particular pathways
# QuickGO -> mouse genes -> FRY -> barcodeplot
# ============================================================

library(edgeR)
library(msigdbr)
```

    ## Warning: package 'msigdbr' was built under R version 4.6.2

``` r
# 1. 載入小鼠的所有 C5 (Gene Ontology) 基因集到本地
m_t2g <- msigdbr(species = "Mus musculus", category = "C5")
```

    ## Warning: The `category` argument of `msigdbr()` is deprecated as of msigdbr 10.0.0.
    ## ℹ Please use the `collection` argument instead.
    ## This warning is displayed once per session.
    ## Call `lifecycle::last_lifecycle_warnings()` to see where this warning was
    ## generated.

``` r
# ---------------------------------
# 2. 定義你要查詢的 GO ID
cyt.go <- c(
  "GO:0032465",
  "GO:0000281",
  "GO:0000920"
)

# 3. 從本地資料庫直接萃取基因符號
cyt.go.symbols <- lapply(
  cyt.go,
  function(goid) {
    unique(m_t2g$gene_symbol[m_t2g$gs_exact_source == goid])
  }
)

names(cyt.go.symbols) <- cyt.go

# 4. Match GO genes to genes in our RNA-seq dataset

cyt.go.index <- lapply(
  cyt.go.symbols,
  function(g) {
    which(y$genes$Symbol %in% g)
  }
)

names(cyt.go.index) <- cyt.go


# ------------------------------------------------------------
# 5. Check number of matched genes
# ------------------------------------------------------------

cat("Number of genes matched to each GO term:\n")
```

    ## Number of genes matched to each GO term:

``` r
print(
  sapply(cyt.go.index, length)
)
```

    ## GO:0032465 GO:0000281 GO:0000920 
    ##         82         96          0

``` r
# ------------------------------------------------------------
# 6. Remove GO terms with zero matched genes
#    In your current data GO:0000920 has 0 genes
# ------------------------------------------------------------

cyt.go.index <- cyt.go.index[
  sapply(cyt.go.index, length) > 0
]

cat("\nGO terms retained for FRY:\n")
```

    ## 
    ## GO terms retained for FRY:

``` r
print(
  sapply(cyt.go.index, length)
)
```

    ## GO:0032465 GO:0000281 
    ##         82         96

``` r
# ------------------------------------------------------------
# 7. Define contrast
#    Basal virgin vs Basal lactating
# ------------------------------------------------------------

B.VvsL <- makeContrasts(
  B.virgin - B.lactating,
  levels = design
)


# ------------------------------------------------------------
# 8. Run FRY
# ------------------------------------------------------------

fry.result <- fry(
  y,
  index = cyt.go.index,
  design = design,
  contrast = B.VvsL
)

cat("\nFRY results:\n")
```

    ## 
    ## FRY results:

``` r
print(fry.result)
```

    ##            NGenes Direction PValue   FDR PValue.Mixed FDR.Mixed
    ## GO:0032465     82        Up 0.0094 0.014      8.5e-06   8.5e-06
    ## GO:0000281     96        Up 0.0138 0.014      8.4e-06   8.5e-06

``` r
# ------------------------------------------------------------
# 9. Differential expression test for the same contrast
# ------------------------------------------------------------

res <- glmQLFTest(
  fit,
  contrast = B.VvsL
)


# ------------------------------------------------------------
# 10. Barcode plot for GO:0032465
# ------------------------------------------------------------

barcodeplot(
  res$table$logFC,
  index = cyt.go.index[["GO:0032465"]],
  labels = c("B.virgin", "B.lactating"),
  main = "GO:0032465"
)
```

![](Word_to_RMarkdown_Practice_GitHub_files/figure-gfm/go_fry-1.png)<!-- -->

``` r
#########  GSEA#####################################################
library(fgsea)
library(msigdbr)

# 1. 取得小鼠 GO:BP 的本地基因集
m_df <- msigdbr(species = "Mus musculus", category = "C5", subcollection = "GO:BP") # msigdbr 新版 subcollection 名稱
pathways <- split(m_df$gene_symbol, m_df$gs_name)

# 2. 準備排序好的基因列表（例如用 t 統計量或 logFC 降冪排序）
# 假設 res 是 glmQLFTest 的結果表格

res <- glmQLFTest(
  fit,
  contrast = B.VvsL
)

gene_list <- res$table$logFC

res$table$Symbol <- fit$genes$Symbol
names(gene_list) <- res$table$Symbol
gene_list <- gene_list[!is.na(names(gene_list)) & nzchar(names(gene_list)) & is.finite(gene_list)]
gene_list <- gene_list[!duplicated(names(gene_list))] # fgsea 要求唯一基因名稱
gene_list <- sort(gene_list, decreasing = TRUE)

# 3. 執行 fgsea
fgseaRes <- fgsea(pathways = pathways, stats = gene_list, minSize = 15, maxSize = 500)
```

    ## Warning in prepareStats(stats, scoreType, gseaParam): There are ties in the preranked stats (0.67% of the list).
    ## The order of those tied genes will be arbitrary, which may produce unexpected results.

``` r
fgseaRes <- fgseaRes[order(fgseaRes$pval), ]

# 4. 排序並檢視前 15 名
head(fgseaRes[order(fgseaRes$pval), ], 15)
```

    ##                                         pathway    pval    padj log2err    ES
    ##                                          <char>   <num>   <num>   <num> <num>
    ##  1:   GOBP_MITOTIC_SISTER_CHROMATID_SEGREGATION 1.1e-14 3.9e-11    0.99  0.61
    ##  2:               GOBP_MITOTIC_NUCLEAR_DIVISION 2.6e-14 4.3e-11    0.98  0.56
    ##  3:                 GOBP_CHROMOSOME_SEGREGATION 3.5e-14 4.3e-11    0.97  0.51
    ##  4:   GOBP_RIBONUCLEOPROTEIN_COMPLEX_BIOGENESIS 5.0e-14 4.7e-11    0.97  0.49
    ##  5:           GOBP_SISTER_CHROMATID_SEGREGATION 9.0e-14 6.6e-11    0.95  0.57
    ##  6:                    GOBP_RIBOSOME_BIOGENESIS 1.1e-13 6.6e-11    0.95  0.54
    ##  7:                 GOBP_RRNA_METABOLIC_PROCESS 2.1e-13 1.1e-10    0.94  0.55
    ##  8:         GOBP_NUCLEAR_CHROMOSOME_SEGREGATION 4.2e-13 1.7e-10    0.93  0.54
    ##  9:                  GOBP_CHROMOSOME_SEPARATION 4.2e-13 1.7e-10    0.93  0.72
    ## 10:                        GOBP_RRNA_PROCESSING 6.5e-13 2.4e-10    0.92  0.57
    ## 11:    GOBP_MITOTIC_SISTER_CHROMATID_SEPARATION 1.9e-12 6.3e-10    0.90  0.74
    ## 12:         GOBP_METAPHASE_CHROMOSOME_ALIGNMENT 1.8e-11 5.5e-09    0.86  0.66
    ## 13:                        GOBP_DNA_REPLICATION 3.7e-11 1.1e-08    0.85  0.51
    ## 14: GOBP_REGULATION_OF_MITOTIC_NUCLEAR_DIVISION 4.5e-11 1.2e-08    0.85  0.64
    ## 15:   GOBP_REGULATION_OF_CHROMOSOME_SEGREGATION 6.6e-11 1.6e-08    0.84  0.62
    ##       NES  size                                   leadingEdge
    ##     <num> <int>                                        <list>
    ##  1:   2.3   198    Ska1,Kif23,Aurkb,Bub1,Kif18b,Cep55,...[60]
    ##  2:   2.1   276    Ska1,Kif23,Aurkb,Bub1,Kif18b,Cep55,...[82]
    ##  3:   2.0   402      Ska1,Bex4,Rmi2,Kif23,Aurkb,Bub1,...[106]
    ##  4:   1.9   472   Grwd1,Rpusd2,Nufip1,Rcl1,Ppan,Nhp2,...[253]
    ##  5:   2.2   237     Ska1,Rmi2,Kif23,Aurkb,Bub1,Kif18b,...[65]
    ##  6:   2.1   314     Grwd1,Rpusd2,Rcl1,Ppan,Nhp2,Nle1,...[170]
    ##  7:   2.1   277 Slfn4,Slfn5,Rpusd2,Rcl1,Polr1b,Slfn8,...[162]
    ##  8:   2.1   301     Ska1,Rmi2,Kif23,Aurkb,Bub1,Kif18b,...[86]
    ##  9:   2.4    86     Ska1,Aurkb,Bub1,Ncapg,Spc24,Ube2c,...[32]
    ## 10:   2.1   226     Rpusd2,Rcl1,Ppan,Nhp2,Tsr1,Wdr43,...[140]
    ## 11:   2.4    68     Ska1,Aurkb,Bub1,Spc24,Ube2c,Kntc1,...[27]
    ## 12:   2.3   107    Ska1,Aurkb,Cep55,Spc24,Kntc1,Cdca8,...[41]
    ## 13:   2.0   300      Pclaf,Ticrr,Rmi2,Exo1,Mcm5,Dscc1,...[97]
    ## 14:   2.3   115     Ska1,Aurkb,Bub1,Spc24,Ube2c,Kntc1,...[46]
    ## 15:   2.2   132      Ska1,Rmi2,Aurkb,Bub1,Ncapg,Spc24,...[38]

## 5.44 GSEA 單一路徑富集圖

``` r
#繪製單一通路的富集圖
library(fgsea)
library(ggplot2)
```

    ## Warning: package 'ggplot2' was built under R version 4.6.2

``` r
# 假設你要看排名前幾名的某個通路 ID
top_pathway_id <- fgseaRes$pathway[order(fgseaRes$pval)][1] # 對應最小 p 值的 pathway 

# 畫出該通路的富集分數曲線圖
plotEnrichment(
  pathway = pathways[[top_pathway_id]], 
  stats   = gene_list
) + ggplot2::labs(title = top_pathway_id)
```

![](Word_to_RMarkdown_Practice_GitHub_files/figure-gfm/gsea-enrichment-plot-1.png)<!-- -->

## 5.45 GSEA 多路徑表格圖

``` r
#繪製多個通路的總結表格圖
# 挑選出前 10 個最顯著的通路名稱
topPaths <- head(fgseaRes$pathway[order(fgseaRes$pval)], 10)

# 繪製總結表格與走勢圖
plotGseaTable(
  pathways = pathways[topPaths], 
  stats    = gene_list, 
  fgseaRes = fgseaRes, 
  gseaParam = 1
)
```

![](Word_to_RMarkdown_Practice_GitHub_files/figure-gfm/gsea-table-plot-1.png)<!-- -->

## 5.46 GSEA 氣泡圖

``` r
library(ggplot2)
library(dplyr)

# 1. 挑選顯著且排名前 15 的通路（可依需求改用 padj < 0.05 篩選）
plot_df <- fgseaRes %>%
  dplyr::filter(!is.na(padj)) %>%
  dplyr::arrange(padj, desc(abs(NES))) %>%
  dplyr::slice_head(n = 15) %>%
  dplyr::mutate(
    # 計算 leading edge 基因數作為氣泡大小
    leading_edge_n = lengths(leadingEdge),
    # 避免 padj 極小或為 0 導致 -log10(padj) 變成 Inf
    neg_log10_padj = -log10(pmax(padj, .Machine$double.xmin)),
    # 美化通路名稱：移除 GOBP_ 前綴並將底線改為空白
    pathway_clean = gsub("^GOBP_", "", pathway),
    pathway_clean = gsub("_", " ", pathway_clean),
    # 依 NES 排序 y 軸，讓正負富集一目了然
    pathway_clean = reorder(pathway_clean, NES)
  )

# 2. 繪製 Bubble Plot
ggplot(plot_df, aes(x = NES, y = pathway_clean)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
  geom_point(
    aes(size = leading_edge_n, color = neg_log10_padj),
    alpha = 0.85
  ) +
  scale_color_gradient(
    low = "#4575B4",
    high = "#D73027",
    name = expression(-log[10](padj))
  ) +
  scale_size_continuous(
    name = "Leading Edge Genes",
    range = c(3, 10)
  ) +
  labs(
    title = "fgsea Bubble Plot (GO:BP)",
    x = "Normalized Enrichment Score (NES)",
    y = NULL
  ) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    axis.text.y = element_text(size = 10)
  )
```

![](Word_to_RMarkdown_Practice_GitHub_files/figure-gfm/gsea-bubble-plot-1.png)<!-- -->

# 6 自動摘要表格與資料檢查

以下摘要只在 Knit 時依真實資料計算，不提供預先填入的統計數字。

``` r
knitr::kable(as.data.frame(table(group)), caption="各組樣本數")
```

| group       | Freq |
|:------------|-----:|
| B.lactating |    2 |
| B.pregnant  |    2 |
| B.virgin    |    2 |
| L.lactating |    2 |
| L.pregnant  |    2 |
| L.virgin    |    2 |

各組樣本數

``` r
knitr::kable(data.frame(metric=c("genes_after_filter", "samples", "DE_genes_at_FDR_0.05"),
 value=c(nrow(y), ncol(y), sum(decideTests(glmQLFTest(fit, contrast=B.LvsP)) != 0))),
 caption="資料與差異表現摘要（Basal lactating vs pregnant）")
```

| metric               | value |
|:---------------------|------:|
| genes_after_filter   | 15512 |
| samples              |    12 |
| DE_genes_at_FDR_0.05 |  5367 |

資料與差異表現摘要（Basal lactating vs pregnant）

# 7 重要問題、相容性與未驗證項目

| 項目 | 檢查結果 / 處理方式 |
|:---|:---|
| R 執行 | 此環境未安裝 Rscript，**未能實際 Knit 或驗證圖表**。 |
| 資料缺漏 | `targets.txt` 未隨 Word 提供；GEO 計數資料須下載，並確認欄位與樣本順序一致。 |
| 研究目的不一致 | Word 說 Control/Treatment 與長條圖，但原始程式實際比較 Basal/Luminal 與生理狀態；未捏造長條圖。 |
| 舊版 gene sets | `mouse_c2_v5p1.rdata` 的 HTTP 連結可能無法取得；CAMERA/FRY/barcodeplot 依賴該物件。 |
| AnnotationHub | `tail(names(mm_query),1)` 不保證最新註解；需要核對物件版本與 keytype。 |
| barcodeplot 語法 | 原碼 `alpha=1,)` 多一個逗號，已改為 `alpha=1)`，不改變參數值。 |
| fgsea 排名 | 原碼圖表未必按 p 值排序；補上排序以符合「最顯著」文字要求。 |
| 基因名稱 | fgsea 的 `stats` 必須是具名且無重複名稱的有限數值；增加最小清理，可能影響輸入基因數。 |
| <GO:BP> 版本 | `msigdbr` 的 `subcollection` 名稱可能隨版本不同，已改用 `GO:BP`；仍需實際版本驗證。 |
| 套件安裝 | 請先執行上述安裝指令，Knit 會明確停止並顯示缺少的套件。 |
| 原始 Word 表格 | 檔案內沒有 Word 表格；已將分析流程整理成清單，並加入由真實資料計算的摘要表。 |

# 8 重現方式

在 RStudio 開啟此 `.Rmd`，將 `targets.txt` 放在同一資料夾，安裝套件後點選 **Knit**；或執行：

``` r
rmarkdown::render("Word_to_RMarkdown_Practice_GitHub.Rmd", output_format="github_document")
```

完成後預期產生同名 `.md` 與圖片資料夾，適合與資料來源說明、程式碼一併提交 GitHub。
