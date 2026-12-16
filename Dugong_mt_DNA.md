Whole mitogenomes of dugongs: analyses for Paulus et al.
================
2026-12-15

This document contains the final analyses for the manuscript *“Beyond
the control region: whole mitogenomes of Australian dugongs resolve
lineage history but not fine-scale structure”*. It starts from the point
where the historical mitogenomes of Furness et al. (2024) were added to
the modern samples, and follows the order of the manuscript:

1.  Historical data (Furness et al. 2024): mapping and consensus
    sequences
2.  Alignment and sample table
3.  Phylogenies (Figure 4)
4.  PCoA, DAPC and AMOVA (Figure 3, Figure S3)
5.  Haplotype networks (Figure 2)
6.  Genetic diversity (Tables 1 and 2, Figure 5)
7.  Lineage-diagnostic variation (Table S2, Table 3, Figure S4)
8.  Demographic history (Figure 6)
9.  Maps of each lineage (supplementary figure)

## 0. Setup

``` r
library(ape)
library(pegas)
```

    ## 
    ## Attaching package: 'pegas'

    ## The following object is masked from 'package:ape':
    ## 
    ##     mst

``` r
library(adegenet)
```

    ## Loading required package: ade4

    ## Registered S3 method overwritten by 'ade4':
    ##   method      from 
    ##   print.amova pegas

    ## 
    ## Attaching package: 'ade4'

    ## The following object is masked from 'package:pegas':
    ## 
    ##     amova

    ## 
    ##    /// adegenet 2.1.11 is loaded ////////////
    ## 
    ##    > overview: '?adegenet'
    ##    > tutorials/doc/questions: 'adegenetWeb()' 
    ##    > bug reports/feature requests: adegenetIssues()

``` r
library(ggtree)
```

    ## ggtree v3.14.0 Learn more at https://yulab-smu.top/contribution-tree-data/
    ## 
    ## Please cite:
    ## 
    ## Guangchuang Yu. Using ggtree to visualize data on tree-like structures.
    ## Current Protocols in Bioinformatics. 2020, 69:e96. doi:10.1002/cpbi.96

    ## 
    ## Attaching package: 'ggtree'

    ## The following object is masked from 'package:ape':
    ## 
    ##     rotate

``` r
library(tidyverse)
```

    ## ── Attaching core tidyverse packages ──────────────────────── tidyverse 2.0.0 ──
    ## ✔ dplyr     1.2.0     ✔ readr     2.2.0
    ## ✔ forcats   1.0.1     ✔ stringr   1.6.0
    ## ✔ ggplot2   4.0.2     ✔ tibble    3.3.1
    ## ✔ lubridate 1.9.5     ✔ tidyr     1.3.2
    ## ✔ purrr     1.2.1

    ## ── Conflicts ────────────────────────────────────────── tidyverse_conflicts() ──
    ## ✖ tidyr::expand() masks ggtree::expand()
    ## ✖ dplyr::filter() masks stats::filter()
    ## ✖ dplyr::lag()    masks stats::lag()
    ## ✖ dplyr::where()  masks ape::where()
    ## ℹ Use the conflicted package (<http://conflicted.r-lib.org/>) to force all conflicts to become errors

``` r
library(readxl)
library(writexl)
library(ggtext)
library(patchwork)
library(cowplot)
```

    ## 
    ## Attaching package: 'cowplot'
    ## 
    ## The following object is masked from 'package:patchwork':
    ## 
    ##     align_plots
    ## 
    ## The following object is masked from 'package:lubridate':
    ## 
    ##     stamp

``` r
library(maps)
```

    ## 
    ## Attaching package: 'maps'
    ## 
    ## The following object is masked from 'package:purrr':
    ## 
    ##     map

``` r
library(svglite)
```

All input files:

``` r
f <- list(
  aln_mito    = "dugong_aln_final.fasta",            # 236 mitogenomes, reference coordinates, no manatee
  ref         = "mDugDug1.MT.20230221.fasta",        # reference mitogenome
  tree_mito   = "dugong_mito_final.treefile",        # IQ-TREE, whole mitogenomes + manatee
  tree_cr     = "dugong_cr_final.treefile",          # IQ-TREE, control region + manatee
  cr_nexus    = "Final_final_incl_Furness_mt_cr_aln_nodup.nex",  
  meta_mod    = "Dugong_metadata_FINAL.csv",         # modern samples (Bioplatforms metadata)
  meta_cr     = "Eva_metadata_Blair_alignmentv2.xlsx",  # control-region dataset (incl. Blair et al.)
  furness_si  = "rsos240599_si_003.xlsx",            # Furness et al. (2024) supplementary tables
  sea_level   = "SPRATT2016_SEALEVEL-data.txt",      # Spratt & Lisiecki (2016)
  sky_III     = "Clade_III_30m_MCMC.txt",           
  sky_IV      = "Clade_IV_skyline_30m_MCMC.txt"
)
```

Lineage names, colours and the gene annotation are used throughout:

``` r
lineages <- c("Eastern Clade III", "Eastern Clade IV", "Western Clade",
              "Eastern Clade II", "Eastern Clade I")

lineage_cols <- c("Eastern Clade III" = "red",
                  "Eastern Clade IV"  = "chartreuse2",
                  "Western Clade"     = "rosybrown4",
                  "Eastern Clade II"  = "turquoise",
                  "Eastern Clade I"   = "purple")

src_shapes <- c("Modern" = 16, "Historical (Furness et al. 2024)" = 1)

outgroup <- "Manatee_AM904728.1"   # Trichechus manatus, AM904728.1

# Gene annotation (MITOS2, reference mDugDug1)
genes <- tribble(
  ~gene, ~start, ~end,
  "trnF", 1, 69,        "rrnS", 70, 1025,      "trnV", 1026, 1093,
  "rrnL", 1094, 2660,   "trnL2", 2661, 2735,   "nad1", 2736, 3692,
  "trnI", 3693, 3761,   "trnQ", 3759, 3830,    "trnM", 3835, 3903,
  "nad2", 3904, 4947,   "trnW", 4946, 5013,    "trnA", 5017, 5085,
  "trnN", 5086, 5158,   "trnC", 5194, 5260,    "trnY", 5261, 5327,
  "cox1", 5305, 6870,   "trnS2", 6873, 6941,   "trnD", 6949, 7017,
  "cox2", 7018, 7701,   "trnK", 7704, 7770,    "atp8", 7771, 7974,
  "atp6", 7932, 8612,   "cox3", 8612, 9396,    "trnG", 9396, 9464,
  "nad3", 9474, 9821,   "trnR", 9812, 9878,    "nad4l", 9881, 10177,
  "nad4", 10198, 11578, "trnH", 11549, 11617,  "trnS1", 11618, 11676,
  "trnL1", 11677, 11746,"nad5", 11738, 13558,  "nad6", 13555, 14079,
  "trnE", 14083, 14151, "cob", 14157, 15291,   "trnT", 15296, 15364,
  "trnP", 15366, 15432, "control_region", 15433, 16858
) %>%
  mutate(length_kb = (end - start + 1) / 1000,
         type = case_when(str_detect(gene, "^trn") ~ "tRNA",
                          str_detect(gene, "^rrn") ~ "rRNA",
                          gene == "control_region" ~ "Control region",
                          TRUE ~ "Protein-coding"))

cr_pos  <- 15433:16858     
ncr_pos <- 1:15432        

gene_at <- function(pos) {
  sapply(pos, function(p) {
    g <- genes$gene[genes$start <= p & genes$end >= p]
    if (length(g)) paste(g, collapse = "/") else "intergenic"
  })
}
```

``` r
complete_sites <- function(x) {
  ok <- colSums(matrix(!(as.character(x) %in% c("a", "c", "g", "t")),
                       nrow = nrow(x))) == 0
  x[, ok, drop = FALSE]
}

calc_stats <- function(x, name = NA) {
  x   <- complete_sites(x)
  n   <- nrow(x)
  S   <- length(seg.sites(x))
  taj <- if (n >= 4 && S > 0) tajima.test(x) else list(D = NA, Pval.normal = NA)
  tibble(Dataset = name, n = n, sites = ncol(x),
         Nh = nrow(haplotype(x)),
         Hd = round(hap.div(x), 4),
         pi = round(nuc.div(x), 5),
         S  = S,
         TajimaD = round(as.numeric(taj$D), 2),
         p  = round(taj$Pval.normal, 3))
}
```

## 1. Historical data (Furness et al. 2024)

The BAM files of Furness et al. (2024) were re-mapped to the same
reference as the modern samples and consensus sequences were called.

``` bash
ref=mDugDug1.MT.20230221.fasta
indir=mitobams/Furness
outdir=mitobams_furness
mkdir -p ${outdir} tmp
[ -f ${ref}.bwt ] || bwa index ${ref}

for input in ${indir}/*.Dugong_MT.bam; do
  sample=$(basename ${input} .Dugong_MT.bam)
  output=${outdir}/${sample}_mito.bam
  [ -s ${output} ] && { echo "Skipping ${sample}"; continue; }

  samtools collate -Oun128 ${input} tmp/${sample} \
    | samtools fastq - 2> /dev/null \
    | bwa mem -M -p -t 8 ${ref} - \
    | samtools view -F 4 -q 25 -u - \
    | samtools sort -o ${output} -
  samtools index ${output}
done
```

``` bash
ref=mDugDug1.MT.20230221.fasta
mindepth=3
outdir=mito_fasta_furness
mkdir -p ${outdir} tmp
[ -f ${ref}.fai ] || samtools faidx ${ref}

for bam in mitobams_furness/*_mito.bam; do
  sample=$(basename "$bam" _mito.bam)

  # positions with depth < mindepth (BED)
  samtools depth -a -Q 25 "$bam" \
    | awk -v d=${mindepth} 'BEGIN{OFS="\t"} $3 < d {print $1, $2-1, $2}' \
    > tmp/${sample}.lowcov.bed

  # haploid variant calls
  bcftools mpileup -f ${ref} -q 25 -Q 30 "$bam" 2> /dev/null \
    | bcftools call -mv --ploidy 1 -Oz -o ${outdir}/${sample}.vcf.gz
  bcftools index -f ${outdir}/${sample}.vcf.gz

  # consensus, low-coverage positions as N
  bcftools consensus -f ${ref} -m tmp/${sample}.lowcov.bed \
      ${outdir}/${sample}.vcf.gz 2> /dev/null \
    | sed "1s/.*/>${sample}/" > ${outdir}/${sample}.fasta
done
```

## 2. Alignment and sample table

`dugong_aln_final.fasta` contains 236 mitogenomes in reference
coordinates (16,858 bp): 194 modern samples (this study, Tian et
al. 2024, DRR251525, ERR5621402 and the reference mitogenome) and 41
historical specimens (Furness et al. 2024).

``` r
aln <- read.dna(f$aln_mito, format = "fasta")
dim(aln)    # 236 x 16858
```

    ## [1]   236 16858

Each sample is assigned to its lineage from the whole-mitogenome tree.

``` r
tree_mito   <- read.tree(f$tree_mito)
tree_mito_r <- root(tree_mito, outgroup = outgroup, resolve.root = TRUE, edgelabel = TRUE)

anchors <- list(
  "Eastern Clade III" = c("628056", "628067", "682047", "628083"),
  "Eastern Clade IV"  = c("SRR29328990", "SRR29328972", "628099"),
  "Western Clade"     = c("SDG131", "SDG352L1"),
  "Eastern Clade II"  = c("SDG003L1", "DRR251525"),
  "Eastern Clade I"   = c("SDG012L2", "SDG203L2")
)

tip_df <- imap_dfr(anchors, function(a, l)
  tibble(label = extract.clade(tree_mito_r, getMRCA(tree_mito_r, a))$tip.label,
         lineage = l)) %>%
  mutate(source = if_else(str_detect(label, "^SDG"),
                          "Historical (Furness et al. 2024)", "Modern"),
         id = str_remove(label, "L[0-9]+$"))

stopifnot(!any(duplicated(tip_df$label)))
count(tip_df, lineage, source)
```

    ## # A tibble: 9 × 3
    ##   lineage           source                               n
    ##   <chr>             <chr>                            <int>
    ## 1 Eastern Clade I   Historical (Furness et al. 2024)     2
    ## 2 Eastern Clade II  Historical (Furness et al. 2024)     4
    ## 3 Eastern Clade II  Modern                               4
    ## 4 Eastern Clade III Historical (Furness et al. 2024)     5
    ## 5 Eastern Clade III Modern                              88
    ## 6 Eastern Clade IV  Historical (Furness et al. 2024)     5
    ## 7 Eastern Clade IV  Modern                             100
    ## 8 Western Clade     Historical (Furness et al. 2024)    25
    ## 9 Western Clade     Modern                               3

Country labels for the historical specimens (from Furness et al. 2024,
Table 4; old place names translated):

``` r
hist_country <- tribble(
  ~id,      ~hist_country,
  "SDG001", "Queensland",  "SDG003", "Indonesia",   "SDG004", "Indonesia",
  "SDG005", "Madagascar",  "SDG006", "Indonesia",   "SDG008", "Indonesia",
  "SDG009", "Indonesia",   "SDG011", "Madagascar",  "SDG012", "Indonesia",
  "SDG091", "Madagascar",  "SDG101", "Egypt",       "SDG107", "Sudan",
  "SDG115", "Egypt",       "SDG123", "Madagascar",  "SDG131", "UAE",
  "SDG133", "Queensland",  "SDG197", "UAE",         "SDG199", "UAE",
  "SDG203", "Sri Lanka",   "SDG221", "Egypt",       "SDG245", "Kenya",
  "SDG255", "Djibouti",    "SDG259", "Djibouti",    "SDG263", "Djibouti",
  "SDG267", "Djibouti",    "SDG271", "Comoros",     "SDG277", "Tanzania",
  "SDG287", "Tanzania",    "SDG289", "Yemen",       "SDG309", "unknown",   # recorded as Chatham Is., NZ
  "SDG333", "Queensland",  "SDG337", "Queensland",  "SDG339", "Queensland",
  "SDG351", "India",       "SDG352", "Nicobar Islands", "SDG355", "UAE",
  "SDG357", "Bahrain",     "SDG358", "Red Sea",     "SDG360", "Queensland",
  "SDG362", "Queensland",  "SDG363", "Queensland"
)

tip_df <- tip_df %>% left_join(hist_country, by = "id")

# New Caledonian samples
dugong_meta <- read_csv(f$meta_mod, col_types = cols(.default = col_character()))
```

    ## New names:
    ## • `specimen_id` -> `specimen_id...6`
    ## • `specimen_id` -> `specimen_id...7`

``` r
nc_ids <- intersect(dugong_meta$bioplatforms_library_id[
  dugong_meta$country %in% c("New Caledonia", "New_Caledonia")], tip_df$label)
length(nc_ids)   # 9
```

    ## [1] 9

## 3. Phylogenies (Figure 4)

Maximum-likelihood trees were built with IQ-TREE 3, with ModelFinder,
1,000 ultrafast bootstraps and 1,000 SH-aLRT replicates. The exact
command is in the header of each `.iqtree` file.

``` bash
# whole mitogenomes (with manatee outgroup)
iqtree3 -s dugong_aln_final_with_manatee.fasta -m MFP -B 1000 -alrt 1000 -T AUTO --prefix dugong_mito_final
# control region only
iqtree3 -s dugong_cr_final_with_manatee.fasta  -m MFP -B 1000 -alrt 1000 -T AUTO --prefix dugong_cr_final
```

Tree plots: the outgroup branch is shortened (marked “//”), support
values are shown for each lineage and for nodes joining lineages, and
black dots mark nodes with SH-aLRT ≥ 80 and UFBoot ≥ 95.

``` r
plot_tree_og <- function(tr, og_label, sb_width = 0.001, cut_frac = 0.15) {
  # shorten the outgroup branch
  og_edge <- which(tr$edge[, 2] == which(tr$tip.label == outgroup))
  tr$edge.length[og_edge] <- max(node.depth.edgelength(drop.tip(tr, outgroup))) * cut_frac

  # lineage nodes, Eastern Clade I node, and nodes joining complete lineages
  lin_nodes <- sapply(lineages, function(l)
    getMRCA(tr, intersect(tip_df$label[tip_df$lineage == l], tr$tip.label)))
  pair_node <- getMRCA(tr, c("SDG012L2", "SDG203L2"))

  lin_of <- setNames(tip_df$lineage, tip_df$label)
  lin_n  <- table(lin_of[tr$tip.label])
  inter_nodes <- Filter(function(n) {
    l <- lin_of[extract.clade(tr, n)$tip.label]
    if (anyNA(l)) return(FALSE)
    tab <- table(l)
    length(tab) >= 2 && all(tab == lin_n[names(tab)])
  }, (Ntip(tr) + 1):(Ntip(tr) + tr$Nnode))

  p <- ggtree(tr, size = 0.3) %<+% tip_df
  p$data <- p$data %>%
    mutate(shalrt = suppressWarnings(as.numeric(sub("/.*", "", ifelse(isTip, NA, label)))),
           ufb    = suppressWarnings(as.numeric(sub(".*/", "", ifelse(isTip, NA, label)))),
           clade_node = node %in% lin_nodes & node != pair_node,
           pair_lab   = node == pair_node,
           inter_lab  = node %in% inter_nodes,
           strong     = !isTip & !is.na(shalrt) & !is.na(ufb) & shalrt >= 80 & ufb >= 95)
  og_row <- filter(p$data, label == outgroup)

  p +
    geom_tippoint(aes(colour = lineage, shape = source), size = 1.5, na.rm = TRUE) +
    geom_point2(aes(subset = strong), shape = 21, fill = "black", size = 0.7) +
    geom_nodelab(aes(subset = clade_node), size = 2.5, hjust = 1.1, vjust = -0.5) +
    geom_nodelab(aes(subset = pair_lab),   size = 2.5, hjust = -0.2, vjust = -0.5) +
    geom_nodelab(aes(subset = inter_lab),  size = 2.5, hjust = 1.1, vjust = -0.5,
                 colour = "grey30") +
    geom_label(data = og_row, aes(x = branch, y = y), label = "//", fill = "white",
               label.size = 0, size = 3.5, label.padding = unit(0.05, "lines")) +
    geom_text(data = og_row, aes(x = x, y = y), label = og_label,
              hjust = -0.05, size = 2.5, fontface = "italic") +
    scale_colour_manual(values = lineage_cols, na.translate = FALSE) +
    scale_shape_manual(values = src_shapes, na.translate = FALSE, name = NULL) +
    geom_treescale(x = 0, y = -6, width = sb_width, fontsize = 3, linesize = 0.5) +
    hexpand(0.2) +
    theme_tree() +
    labs(colour = "Lineage")
}
```

``` r
mito_plot <- plot_tree_og(tree_mito_r, "Trichechus manatus (AM904728.1)", sb_width = 0.001)
```

    ## Warning: `aes_()` was deprecated in ggplot2 3.0.0.
    ## ℹ Please use tidy evaluation idioms with `aes()`
    ## ℹ The deprecated feature was likely used in the ggtree package.
    ##   Please report the issue at <https://github.com/YuLab-SMU/ggtree/issues>.
    ## This warning is displayed once per session.
    ## Call `lifecycle::last_lifecycle_warnings()` to see where this warning was
    ## generated.

    ## Warning in fortify(data, ...): Arguments in `...` must be used.
    ## ✖ Problematic arguments:
    ## • as.Date = as.Date
    ## • yscale_mapping = yscale_mapping
    ## • hang = hang
    ## • size = 0.3
    ## ℹ Did you misspell an argument name?

    ## Warning: Using `size` aesthetic for lines was deprecated in ggplot2 3.4.0.
    ## ℹ Please use `linewidth` instead.
    ## ℹ The deprecated feature was likely used in the ggtree package.
    ##   Please report the issue at <https://github.com/YuLab-SMU/ggtree/issues>.
    ## This warning is displayed once per session.
    ## Call `lifecycle::last_lifecycle_warnings()` to see where this warning was
    ## generated.

    ## Warning: `aes_string()` was deprecated in ggplot2 3.0.0.
    ## ℹ Please use tidy evaluation idioms with `aes()`.
    ## ℹ See also `vignette("ggplot2-in-packages")` for more information.
    ## ℹ The deprecated feature was likely used in the ggtree package.
    ##   Please report the issue at <https://github.com/YuLab-SMU/ggtree/issues>.
    ## This warning is displayed once per session.
    ## Call `lifecycle::last_lifecycle_warnings()` to see where this warning was
    ## generated.

    ## Warning: The `label.size` argument of `geom_label()` is deprecated as of ggplot2 3.5.0.
    ## ℹ Please use the `linewidth` argument instead.
    ## This warning is displayed once per session.
    ## Call `lifecycle::last_lifecycle_warnings()` to see where this warning was
    ## generated.

``` r
tree_cr   <- read.tree(f$tree_cr)
tree_cr_r <- root(tree_cr, outgroup = outgroup, resolve.root = TRUE, edgelabel = TRUE)
cr_plot   <- plot_tree_og(tree_cr_r, "Trichechus manatus (AM904728.1)", sb_width = 0.005)
```

    ## Warning in fortify(data, ...): Arguments in `...` must be used.
    ## ✖ Problematic arguments:
    ## • as.Date = as.Date
    ## • yscale_mapping = yscale_mapping
    ## • hang = hang
    ## • size = 0.3
    ## ℹ Did you misspell an argument name?

``` r
# Support and monophyly of each lineage in both trees
support_table <- function(tr) {
  map_dfr(lineages, function(l) {
    tips <- intersect(tip_df$label[tip_df$lineage == l], tr$tip.label)
    tibble(lineage = l, n = length(tips),
           monophyletic = is.monophyletic(tr, tips),
           support = tr$node.label[getMRCA(tr, tips) - Ntip(tr)])
  })
}
support_table(tree_mito_r)
```

    ## # A tibble: 5 × 4
    ##   lineage               n monophyletic support
    ##   <chr>             <int> <lgl>        <chr>  
    ## 1 Eastern Clade III    93 TRUE         100/100
    ## 2 Eastern Clade IV    105 TRUE         100/100
    ## 3 Western Clade        28 TRUE         99.9/99
    ## 4 Eastern Clade II      8 TRUE         99/100 
    ## 5 Eastern Clade I       2 TRUE         100/100

``` r
support_table(tree_cr_r)
```

    ## # A tibble: 5 × 4
    ##   lineage               n monophyletic support  
    ##   <chr>             <int> <lgl>        <chr>    
    ## 1 Eastern Clade III    93 FALSE        ""       
    ## 2 Eastern Clade IV    105 TRUE         "92.9/96"
    ## 3 Western Clade        28 FALSE        "98.5/89"
    ## 4 Eastern Clade II      8 TRUE         "97.2/99"
    ## 5 Eastern Clade I       2 TRUE         "100/98"

## 4. PCoA, DAPC and AMOVA

### PCoA (Figure 3)

``` r
pcoa <- cmdscale(dist.dna(aln, model = "raw", pairwise.deletion = TRUE), k = 2, eig = TRUE)
var_exp <- pcoa$eig[pcoa$eig > 0] / sum(pcoa$eig[pcoa$eig > 0]) * 100

pcoa_df <- tibble(label = rownames(pcoa$points),
                  PC1 = pcoa$points[, 1], PC2 = pcoa$points[, 2]) %>%
  left_join(tip_df, by = "label")

pcoa_plot <- ggplot(pcoa_df, aes(PC1, PC2, colour = lineage, shape = source)) +
  geom_point(size = 2.5, stroke = 0.8) +
  scale_colour_manual(values = lineage_cols) +
  scale_shape_manual(values = src_shapes, name = NULL) +
  theme_classic() +
  labs(x = sprintf("Axis 1 (%.1f%%)", var_exp[1]),
       y = sprintf("Axis 2 (%.1f%%)", var_exp[2]), colour = "Lineage")
pcoa_plot
```

![](Dugong_mt_DNA_files/figure-gfm/unnamed-chunk-13-1.png)<!-- -->

``` r
# The two Australian clades separate along Axis 1:
pcoa_df %>%
  mutate(pcoa_group = case_when(PC1 < -0.0025 ~ "Eastern Clade IV",
                                PC1 >  0.002  ~ "Eastern Clade III")) %>%
  filter(!is.na(pcoa_group), pcoa_group != lineage)    
```

    ## # A tibble: 0 × 8
    ## # ℹ 8 variables: label <chr>, PC1 <dbl>, PC2 <dbl>, lineage <chr>,
    ## #   source <chr>, id <chr>, hist_country <chr>, pcoa_group <chr>

### DAPC (Figure S3)

The number of retained principal components is K − 1; a permutation test
checks that assignment success is higher than for randomly shuffled
groups.

``` r
gen <- DNAbin2genind(aln[tip_df$label, ], polyThres = 0)
pop(gen) <- factor(tip_df$lineage[match(indNames(gen), tip_df$label)], levels = lineages)

k     <- nlevels(pop(gen))
dapc1 <- dapc(gen, pop(gen), n.pca = k - 1, n.da = k - 1)
table(Observed = pop(gen), Assigned = dapc1$assign)
```

    ##                    Assigned
    ## Observed            Eastern Clade III Eastern Clade IV Western Clade
    ##   Eastern Clade III                93                0             0
    ##   Eastern Clade IV                  0              105             0
    ##   Western Clade                     0                0            28
    ##   Eastern Clade II                  0                0             0
    ##   Eastern Clade I                   0                0             0
    ##                    Assigned
    ## Observed            Eastern Clade II Eastern Clade I
    ##   Eastern Clade III                0               0
    ##   Eastern Clade IV                 0               0
    ##   Western Clade                    0               0
    ##   Eastern Clade II                 8               0
    ##   Eastern Clade I                  0               2

``` r
set.seed(1)
obs  <- mean(dapc1$assign == pop(gen))
null <- replicate(999, {
  rand <- sample(pop(gen))
  mean(dapc(gen, rand, n.pca = k - 1, n.da = k - 1)$assign == rand)
})
c(observed = obs, null_mean = mean(null), p = (sum(null >= obs) + 1) / 1000)
```

    ##  observed null_mean         p 
    ## 1.0000000 0.4605623 0.0010000

``` r
dapc_df <- tibble(label = rownames(dapc1$ind.coord),
                  LD1 = dapc1$ind.coord[, 1], LD2 = dapc1$ind.coord[, 2]) %>%
  left_join(tip_df, by = "label")
ld_pct <- round(dapc1$eig / sum(dapc1$eig) * 100, 1)

dapc_plot <- ggplot(dapc_df, aes(LD1, LD2, colour = lineage, shape = source)) +
  geom_point(size = 2.5, stroke = 0.8, alpha = 0.9) +
  stat_ellipse(aes(group = lineage), level = 0.95, show.legend = FALSE) +
  scale_colour_manual(values = lineage_cols) +
  scale_shape_manual(values = src_shapes, name = NULL) +
  theme_classic() +
  labs(x = sprintf("LD1 (%.1f%%)", ld_pct[1]), y = sprintf("LD2 (%.1f%%)", ld_pct[2]),
       colour = "Lineage")
dapc_plot
```

    ## Too few points to calculate an ellipse

    ## Warning: The following aesthetics were dropped during statistical transformation: shape.
    ## ℹ This can happen when ggplot fails to infer the correct grouping structure in
    ##   the data.
    ## ℹ Did you forget to specify a `group` aesthetic or to convert a numerical
    ##   variable into a factor?

    ## Warning: Removed 1 row containing missing values or values outside the scale range
    ## (`geom_path()`).

![](Dugong_mt_DNA_files/figure-gfm/unnamed-chunk-14-1.png)<!-- -->

### AMOVA between the two Australian clades

``` r
modern <- setdiff(tip_df$label[tip_df$source == "Modern"], "SRR29329007")
ids_III <- intersect(tip_df$label[tip_df$lineage == "Eastern Clade III"], modern)
ids_IV  <- intersect(tip_df$label[tip_df$lineage == "Eastern Clade IV"],  modern)
c(III = length(ids_III), IV = length(ids_IV))    # 88, 99
```

    ## III  IV 
    ##  88  99

``` r
grp <- factor(rep(c("III", "IV"), c(length(ids_III), length(ids_IV))))
d_amova <- dist.dna(aln[c(ids_III, ids_IV), ], model = "TN93", pairwise.deletion = TRUE)
amova_res <- pegas::amova(d_amova ~ grp, nperm = 999)
amova_res
```

    ## $tab
    ##                SSD          MSD  df
    ## grp   0.0023513051 2.351305e-03   1
    ## Error 0.0001002629 5.419616e-07 185
    ## Total 0.0024515680 1.318047e-05 186

``` r
sig <- amova_res$varcomp$sigma2
c(PhiST = sig[1] / sum(sig), pct_among = 100 * sig[1] / sum(sig))
```

    ##      PhiST  pct_among 
    ##  0.9789702 97.8970188

## 5. Haplotype networks (Figure 2)

Median-joining networks were built in PopART. PopART reads a NEXUS file
with a TRAITS block, which was created here and simply added to the
bottom of the NEXUS file.

``` r
write_popart <- function(dna, traits, file) {
  write.nexus.data(dna, file = file, format = "dna", interleaved = FALSE)
  tm <- traits %>%
    mutate(region = str_replace_all(region, "[ ()]+", "_") %>% str_remove("_$"),
           value = 1) %>%
    pivot_wider(names_from = region, values_from = value, values_fill = 0)
  locs <- colnames(tm)[-1]
  write(c("", "BEGIN TRAITS;",
          paste0("  Dimensions NTRAITS=", length(locs), ";"),
          "  Format labels=yes missing=? separator=Comma;",
          paste0("  TraitLabels ", paste(locs, collapse = " "), ";"),
          "  Matrix",
          paste0(tm$ID, " ", apply(as.matrix(tm[, -1]), 1, paste, collapse = ",")),
          ";", "END;"),
        file = file, append = TRUE)
}
```

The range-wide control-region network combines the published
control-region sequences (Blair et al. 2014; Marsh et al. 2025) with the
control regions of all mitogenomes (1,161 sequences, 409 bp). Regions
for modern samples come from the metadata provided by Blair, with
Queensland split into North and South Queenslandas it was done in
McGowan et al. (2023).

``` r
north_qld <- c("Torres Strait", "Mabuiag", "Boigu", "Badu", "Turtle Head", "Bamaga",
               "Starcke", "Hope Vale", "Cooktown", "Cape Flattery", "Daintree",
               "Wonga Beach", "Port Douglas", "Yule Point", "Cairns", "Trinity Beach",
               "Cape Grafton", "False Cape", "Mourilyan", "Tully Heads", "Cardwell",
               "Hinchinbrook", "Lucinda", "Ingham", "Townsville", "Pallarenda",
               "Cleveland Bay", "Magnetic Island", "Bowling Green Bay", "Ayr", "Burdekin",
               "Upstart Bay", "Bowen", "Abbot Point", "Rose Bay", "Queens Beach",
               "Airlie Beach")
south_qld <- c("Midge Point", "Laguna Key", "Mackay", "Nebo Creek", "Cape Palmerston",
               "Clairview", "Shoalwater Bay", "Yeppoon", "Port Clinton", "Gladstone",
               "Calliope", "Facing Island", "Quoin Island", "Rockhampton", "Emu Park",
               "Bundaberg", "Moore Park", "Woodgate", "Great Sandy Strait",
               "Fraser Island", "Hervey Bay", "Moreton Bay", "Sunshine Coast")
gulf <- c("Mornington Island", "Wellesley Islands")

meta_cr <- read_excel(f$meta_cr, guess_max = 5000) %>%
  mutate(region = case_when(
    Location_state == "Queensland" & !Location_exact %in% gulf &
      str_detect(Location_exact, regex(paste(north_qld, collapse = "|"), ignore_case = TRUE)) ~ "North Queensland",
    Location_state == "Queensland" & !Location_exact %in% gulf &
      str_detect(Location_exact, regex(paste(south_qld, collapse = "|"), ignore_case = TRUE)) ~ "South Queensland",
    Location_state == "unknown" & Location_exact == "Abu Dhabi" ~ "UAE",
    Location_state == "unknown" & Location_exact == "Palau"     ~ "Palau",
    TRUE ~ Location_state))
```

    ## New names:
    ## • `` -> `...11`

``` r
regions_cr <- bind_rows(
  meta_cr %>% transmute(ID = str_trim(`sequence label`), region = str_trim(region)),
  tip_df %>% filter(source != "Modern") %>%
    transmute(ID = label,
              region = case_when(id %in% c("SDG333", "SDG360") ~ "North Queensland",
                                 TRUE ~ hist_country))
) %>%
  mutate(region = case_when(region %in% c("Nicobar Islands", "Andaman & Nicobar Islands") ~
                              "Andaman & Nicobar Islands",
                            region == "Sabah" ~ "Malaysia",
                            TRUE ~ region)) %>%
  distinct(ID, .keep_all = TRUE)

cr_aln <- as.matrix(as.DNAbin(read.nexus.data(f$cr_nexus)))
rownames(cr_aln) <- str_remove_all(rownames(cr_aln), "'") %>% str_trim()

traits_cr <- tibble(ID = rownames(cr_aln)) %>% left_join(regions_cr, by = "ID")
filter(traits_cr, is.na(region))          # should be empty
```

    ## # A tibble: 2 × 2
    ##   ID         region
    ##   <chr>      <chr> 
    ## 1 ON227092.1 <NA>  
    ## 2 ON227091.1 <NA>

``` r
count(traits_cr, region, sort = TRUE)
```

    ## # A tibble: 30 × 2
    ##    region                 n
    ##    <chr>              <int>
    ##  1 South Queensland     488
    ##  2 North Queensland     263
    ##  3 Thailand             120
    ##  4 Western Australia     79
    ##  5 New Caledonia         74
    ##  6 Northern Territory    24
    ##  7 India                 19
    ##  8 Queensland            19
    ##  9 UAE                   19
    ## 10 Indonesia              8
    ## # ℹ 20 more rows

``` r
write_popart(cr_aln, traits_cr, "network_CR_rangewide.nex")
```

## 6. Genetic diversity

### Control region: lineages and regions (Table 1)

``` r
has_N  <- rowSums(matrix(!(as.character(cr_aln) %in% c("a", "c", "g", "t")),
                         nrow = nrow(cr_aln))) > 0
rownames(cr_aln)[has_N]                   
```

    ## [1] "SDG362L1" "SDG287L2" "SDG203L2" "SDG197"   "SDG115L2" "SDG107L2" "SDG091L1"
    ## [8] "SDG006L1"

``` r
cr_full <- cr_aln[!has_N, ]                

known <- tip_df %>% filter(label %in% rownames(cr_full)) %>% select(ID = label, lineage)
d_cr  <- as.matrix(dist.dna(cr_full, model = "N"))

# Lineage of each control-region sequence, from its position in the haplotype network
cr_lineage <- read_csv("CR_network_lineage_assignment.csv", col_types = cols()) %>%
  transmute(ID = sequence, lineage) %>%
  filter(ID %in% rownames(cr_full))

count(cr_lineage, lineage)   
```

    ## # A tibble: 6 × 2
    ##   lineage                                         n
    ##   <chr>                                       <int>
    ## 1 Eastern Clade I                                 1
    ## 2 Eastern Clade II                              143
    ## 3 Eastern Clade III                             399
    ## 4 Eastern Clade IV                              545
    ## 5 Western Clade                                  62
    ## 6 ambiguous: Eastern Clade IV / Western Clade     2

``` r
count(cr_lineage, lineage)
```

    ## # A tibble: 6 × 2
    ##   lineage                                         n
    ##   <chr>                                       <int>
    ## 1 Eastern Clade I                                 1
    ## 2 Eastern Clade II                              143
    ## 3 Eastern Clade III                             399
    ## 4 Eastern Clade IV                              545
    ## 5 Western Clade                                  62
    ## 6 ambiguous: Eastern Clade IV / Western Clade     2

``` r
filter(cr_lineage, lineage == "ambiguous")  # left out of the lineage statistics
```

    ## # A tibble: 0 × 2
    ## # ℹ 2 variables: ID <chr>, lineage <chr>

``` r
table1_lineages <- map_dfr(lineages, function(l)
  calc_stats(cr_full[cr_lineage$ID[cr_lineage$lineage == l], , drop = FALSE], l))
```

    ## Warning in haplotype.DNAbin(x): no segregating site detected with these options
    ## Warning in haplotype.DNAbin(x): no segregating site detected with these options

``` r
regions_used <- traits_cr %>%
  filter(ID %in% rownames(cr_full), region != "unknown") %>%
  count(region) %>% filter(n >= 6) %>% pull(region)

table1_regions <- map_dfr(regions_used, function(r) {
  ids <- intersect(traits_cr$ID[traits_cr$region == r], rownames(cr_full))
  calc_stats(cr_full[ids, , drop = FALSE], r)
}) %>%
  arrange(desc(n))
```

    ## Warning in haplotype.DNAbin(x): no segregating site detected with these options
    ## Warning in haplotype.DNAbin(x): no segregating site detected with these options
    ## Warning in haplotype.DNAbin(x): no segregating site detected with these options
    ## Warning in haplotype.DNAbin(x): no segregating site detected with these options

``` r
# Eastern Clade I: both specimens, using the positions where both have data
# (SDG203 has missing data in the control region)
clade_I_ids <- tip_df$label[tip_df$lineage == "Eastern Clade I"]
table1_lineages <- table1_lineages %>%
  filter(Dataset != "Eastern Clade I") %>%
  bind_rows(calc_stats(cr_aln[clade_I_ids, ], "Eastern Clade I"))
table1_lineages
```

    ## # A tibble: 5 × 9
    ##   Dataset               n sites    Nh    Hd      pi     S TajimaD      p
    ##   <chr>             <int> <int> <int> <dbl>   <dbl> <int>   <dbl>  <dbl>
    ## 1 Eastern Clade III   399   409    57 0.92  0.00729    33   -1.1   0.272
    ## 2 Eastern Clade IV    545   409    18 0.700 0.0038     16   -0.77  0.438
    ## 3 Western Clade        62   409    14 0.746 0.00668    24   -1.47  0.142
    ## 4 Eastern Clade II    143   409    22 0.823 0.0146     30    0.29  0.773
    ## 5 Eastern Clade I       2   390     2 1     0.00256     1   NA    NA

``` r
table1_lineages
```

    ## # A tibble: 5 × 9
    ##   Dataset               n sites    Nh    Hd      pi     S TajimaD      p
    ##   <chr>             <int> <int> <int> <dbl>   <dbl> <int>   <dbl>  <dbl>
    ## 1 Eastern Clade III   399   409    57 0.92  0.00729    33   -1.1   0.272
    ## 2 Eastern Clade IV    545   409    18 0.700 0.0038     16   -0.77  0.438
    ## 3 Western Clade        62   409    14 0.746 0.00668    24   -1.47  0.142
    ## 4 Eastern Clade II    143   409    22 0.823 0.0146     30    0.29  0.773
    ## 5 Eastern Clade I       2   390     2 1     0.00256     1   NA    NA

``` r
table1_regions
```

    ## # A tibble: 11 × 9
    ##    Dataset                n sites    Nh     Hd      pi     S TajimaD      p
    ##    <chr>              <int> <int> <int>  <dbl>   <dbl> <int>   <dbl>  <dbl>
    ##  1 South Queensland     488   409    18 0.662  0.00957    31   -0.38  0.701
    ##  2 North Queensland     263   409    39 0.924  0.0225     38    1.38  0.169
    ##  3 Thailand             120   409    11 0.756  0.0141     21    1.34  0.179
    ##  4 Western Australia     79   409    25 0.920  0.00837    27   -1.16  0.248
    ##  5 New Caledonia         74   409     3 0.0537 0.00013     2   -1.42  0.156
    ##  6 Northern Territory    24   409    13 0.942  0.0127     30   -1.33  0.185
    ##  7 India                 19   409     6 0.784  0.00563     7    0.5   0.616
    ##  8 Queensland            18   409     6 0.830  0.0221     20    2.17  0.03 
    ##  9 UAE                   18   409     1 0      0           0   NA    NA    
    ## 10 Palau                  8   409     1 0      0           0   NA    NA    
    ## 11 Indonesia              7   409     6 0.952  0.0179     20   -0.57  0.568

``` r
write_xlsx(list(lineages = table1_lineages, regions = table1_regions), "Table1_CR_diversity.xlsx")
```

### Whole mitogenomes (Table 2)

The rows with historical specimens use fewer sites, because positions
with missing data in any sequence of a dataset are removed.

``` r
all_ids  <- setdiff(tip_df$label, "SRR29329007")
mod_ids  <- intersect(all_ids, tip_df$label[tip_df$source == "Modern"])
ids_l    <- function(l, pool) intersect(tip_df$label[tip_df$lineage == l], pool)

table2 <- bind_rows(
  # modern samples
  calc_stats(aln[mod_ids, ],                         "All mitogenomes"),
  calc_stats(aln[mod_ids, cr_pos],                   "Control region only"),
  calc_stats(aln[mod_ids, ncr_pos],                  "Mitogenomes without control region"),
  calc_stats(aln[ids_l("Eastern Clade III", mod_ids), ], "Eastern Clade III"),
  calc_stats(aln[ids_l("Eastern Clade IV",  mod_ids), ], "Eastern Clade IV"),
  calc_stats(aln[intersect(nc_ids, mod_ids), ],      "New Caledonia"),
  # including historical specimens
  calc_stats(aln[all_ids, ],                         "All mitogenomes (incl. historical)"),
  map_dfr(lineages, function(l) calc_stats(aln[ids_l(l, all_ids), ], paste(l, "(incl. historical)")))
)
table2
```

    ## # A tibble: 12 × 9
    ##    Dataset                      n sites    Nh    Hd      pi     S TajimaD      p
    ##    <chr>                    <int> <int> <int> <dbl>   <dbl> <int>   <dbl>  <dbl>
    ##  1 All mitogenomes            194 16853   158 0.996 0.00419   456   -0.31  0.758
    ##  2 Control region only        194  1421   144 0.989 0.0117     97    0     0.998
    ##  3 Mitogenomes without con…   194 15432    92 0.978 0.0035    359   -0.39  0.696
    ##  4 Eastern Clade III           88 16853    86 1.000 0.00128   171   -1.24  0.216
    ##  5 Eastern Clade IV            99 16858    66 0.984 0.00058    96   -1.57  0.118
    ##  6 New Caledonia                9 16858     8 0.972 0.00043    15    1.44  0.15 
    ##  7 All mitogenomes (incl. …   235 12505   115 0.982 0.00432   416   -0.69  0.492
    ##  8 Eastern Clade III (incl…    93 15829    62 0.987 0.00097   155   -1.66  0.097
    ##  9 Eastern Clade IV (incl.…   104 14976    38 0.939 0.00041    61   -1.53  0.125
    ## 10 Western Clade (incl. hi…    28 14222    18 0.958 0.00064    78   -2.1   0.036
    ## 11 Eastern Clade II (incl.…     8 16697     8 1     0.00179    85   -0.49  0.624
    ## 12 Eastern Clade I (incl. …     2 16147     2 1     0.00043     7   NA    NA

``` r
write_xlsx(table2, "Table2_mitogenome_diversity.xlsx")
```

### Comparison with other marine mammals (Figure 5)

``` r
pi_data <- tibble(
  common_name = c("All modern dugongs (n=194)", "Dugong Eastern Clade III (n=88)",
                  "Dugong Eastern Clade IV (n=99)", "New Caledonian dugongs (n=9)",
                  "Dugong Western Clade (n=28)", "Narwhal (n=121)", "Sperm Whale (n=175)",
                  "Atlantic bottlenose dolphin (n=386)", "Common Dolphin (n=55)",
                  "Short-finned Pilot Whale (n=181)"),
  scientific_name = c(rep("Dugong dugon", 5), "Monodon monoceros", "Physeter macrocephalus",
                      "Tursiops truncatus", "Delphinus delphis", "Globicephala macrorhynchus"),
  citation = c(rep(NA, 5), "Louis et al. 2020", "Morin et al. 2018", "Arick et al. 2025",
               "Becker et al. 2024", "Van Cise et al. 2019"),
  nucleotide_diversity = c(0.00419, 0.00128, 0.00058, 0.00043, 0.00064,
                           0.001, 0.000934, 0.0113, 0.00504, 0.002),
  haplotype_diversity  = c(0.9958, 0.9995, 0.9843, 0.9722, 0.9577,
                           0.95, 0.975, 0.8083, 0.9923, 0.98),
  group = c(rep("Dugong", 4), "Dugong (mostly historical)", rep("Other species", 5))
) %>%
  mutate(md_label = paste0("**", common_name, "**<br>*", scientific_name, "*",
                           ifelse(is.na(citation), "", paste0("<br>", citation))),
         md_label = factor(md_label, levels = md_label[order(nucleotide_diversity)]))

group_cols <- c("Dugong" = "darkred", "Dugong (mostly historical)" = "pink",
                "Other species" = "grey60")
base_font  <- 13

lollipop <- function(var, xlab) {
  ggplot(pi_data, aes(y = md_label, colour = group)) +
    geom_segment(aes(x = 0, xend = .data[[var]], yend = md_label), linewidth = 0.6) +
    geom_point(aes(x = .data[[var]]), size = 2.5) +
    scale_colour_manual(values = group_cols, name = NULL) +
    labs(x = xlab, y = NULL) +
    theme_classic(base_size = base_font)
}

p_pi <- lollipop("nucleotide_diversity", "Nucleotide diversity (π)") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
  theme(axis.text.y = element_markdown(size = 9, lineheight = 1.1, hjust = 1))

p_hd <- lollipop("haplotype_diversity", "Haplotype diversity (Hd)") +
  scale_x_continuous(expand = c(0, 0)) +
  coord_cartesian(xlim = c(0.75, 1.01)) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())

diversity_plot <- p_pi + p_hd + plot_layout(guides = "collect") &
  theme(legend.position = "bottom")
diversity_plot
```

![](Dugong_mt_DNA_files/figure-gfm/unnamed-chunk-19-1.png)<!-- -->

## 7. Lineage-diagnostic variation

A lineage is **fixed** at a site when at least 80% of its samples have
an unambiguous base and all these bases are identical.

- **Diagnostic site:** all five lineages fixed, not all for the same
  base.
- **Lineage-specific substitution:** a lineage is fixed for a base that
  no sample of any other lineage carries.
- **Fixed difference III vs IV:** both clades fixed, for different
  bases.

``` r
lin_vec <- tip_df$lineage[match(rownames(aln), tip_df$label)]
ch      <- toupper(as.character(aln))
ch[!ch %in% c("A", "C", "G", "T")] <- NA
L       <- ncol(ch)

fixed_base <- function(m) apply(m, 2, function(col) {
  ok <- col[!is.na(col)]
  if (length(ok) / length(col) < 0.8) return(NA_character_)
  if (length(unique(ok)) == 1) ok[1] else NA_character_
})
fixed <- sapply(lineages, function(l) fixed_base(ch[lin_vec == l, , drop = FALSE]))

diagnostic   <- rowSums(!is.na(fixed)) == 5 & apply(fixed, 1, function(x) n_distinct(x) > 1)
fixed_III_IV <- !is.na(fixed[, 1]) & !is.na(fixed[, 2]) & fixed[, 1] != fixed[, 2]
specific     <- sapply(lineages, function(l) {
  others <- ch[lin_vec != l, , drop = FALSE]
  vapply(seq_len(L), function(i) !is.na(fixed[i, l]) && !(fixed[i, l] %in% others[, i]), logical(1))
})

sum(diagnostic)       
```

    ## [1] 178

``` r
colSums(specific)     
```

    ## Eastern Clade III  Eastern Clade IV     Western Clade  Eastern Clade II 
    ##                28                23                15                11 
    ##   Eastern Clade I 
    ##                79

``` r
sum(fixed_III_IV)     
```

    ## [1] 87

### Table S2: per gene

``` r
sites <- tibble(pos = seq_len(L), fixed_III_IV = fixed_III_IV) %>%
  bind_cols(as_tibble(specific, .name_repair = ~ paste0("spec_", lineages)))

genes2 <- genes %>% mutate(group = if_else(type == "tRNA", "tRNA genes (combined)", gene))

table_S2 <- genes2 %>%
  mutate(pos = map2(start, end, seq)) %>% unnest(pos) %>%      # overlapping genes count for both
  select(group, pos) %>%
  inner_join(sites, by = "pos") %>%
  group_by(group) %>%
  summarise(across(c(fixed_III_IV, starts_with("spec_")), sum), .groups = "drop") %>%
  left_join(genes2 %>% group_by(group) %>%
              summarise(length_kb = sum(length_kb), first = min(start)), by = "group") %>%
  arrange(first) %>%
  transmute(Gene = group,
            `Length (kb)` = round(length_kb, 3),
            `Fixed differences III vs IV` = fixed_III_IV,
            `Fixed differences per kb` = round(fixed_III_IV / length_kb, 1),
            `Eastern Clade III` = `spec_Eastern Clade III`,
            `Eastern Clade IV`  = `spec_Eastern Clade IV`,
            `Western Clade`     = `spec_Western Clade`,
            `Eastern Clade II`  = `spec_Eastern Clade II`,
            `Eastern Clade I`   = `spec_Eastern Clade I`,
            `Lineage-specific (excl. I)` = `Eastern Clade III` + `Eastern Clade IV` +
                                           `Western Clade` + `Eastern Clade II`,
            `Lineage-specific per kb (excl. I)` = round(`Lineage-specific (excl. I)` / length_kb, 1))

table_S2
```

    ## # A tibble: 17 × 11
    ##    Gene              `Length (kb)` Fixed differences II…¹ Fixed differences pe…²
    ##    <chr>                     <dbl>                  <int>                  <dbl>
    ##  1 tRNA genes (comb…         1.51                       4                    2.6
    ##  2 rrnS                      0.956                      5                    5.2
    ##  3 rrnL                      1.57                       2                    1.3
    ##  4 nad1                      0.957                      5                    5.2
    ##  5 nad2                      1.04                       9                    8.6
    ##  6 cox1                      1.57                       6                    3.8
    ##  7 cox2                      0.684                      3                    4.4
    ##  8 atp8                      0.204                      1                    4.9
    ##  9 atp6                      0.681                      5                    7.3
    ## 10 cox3                      0.785                      2                    2.5
    ## 11 nad3                      0.348                      2                    5.7
    ## 12 nad4l                     0.297                      1                    3.4
    ## 13 nad4                      1.38                       9                    6.5
    ## 14 nad5                      1.82                      17                    9.3
    ## 15 nad6                      0.525                      5                    9.5
    ## 16 cob                       1.14                       2                    1.8
    ## 17 control_region            1.43                       9                    6.3
    ## # ℹ abbreviated names: ¹​`Fixed differences III vs IV`,
    ## #   ²​`Fixed differences per kb`
    ## # ℹ 7 more variables: `Eastern Clade III` <int>, `Eastern Clade IV` <int>,
    ## #   `Western Clade` <int>, `Eastern Clade II` <int>, `Eastern Clade I` <int>,
    ## #   `Lineage-specific (excl. I)` <int>,
    ## #   `Lineage-specific per kb (excl. I)` <dbl>

### Table 3: candidate mini-barcodes

Windows of 150 bp (typical eDNA amplicon length) are scanned in 10 bp
steps. A window is a candidate when the combination of bases at its
diagnostic sites differs among all five lineages. Candidates are ranked
by the number of lineages with a lineage-specific base in the window,
and by the number of variable sites in the 25 bp flanks (potential
primer sites).

``` r
win <- 150; step <- 10; flank <- 25

var_site  <- apply(ch, 2, function(x) n_distinct(na.omit(x)) > 1)
flank_var <- function(s) sum(var_site[s:(s + flank - 1)]) +
                         sum(var_site[(s + win - flank):(s + win - 1)])
diag_pos  <- which(diagnostic)

windows <- map_dfr(seq(1, L - win + 1, by = step), function(s) {
  p <- diag_pos[diag_pos >= s & diag_pos < s + win]
  if (!length(p)) return(NULL)
  combos <- apply(fixed[p, , drop = FALSE], 2, paste, collapse = "")
  if (n_distinct(combos) < length(lineages)) return(NULL)
  tibble(start = s, end = s + win - 1, n_diag_sites = length(p),
         lineages_with_specific_base = sum(colSums(specific[s:(s + win - 1), , drop = FALSE]) > 0),
         flank_variable_sites = flank_var(s),
         genes = paste(unique(unlist(strsplit(gene_at(s:(s + win - 1)), "/"))), collapse = "/"))
}) %>%
  arrange(desc(lineages_with_specific_base), flank_variable_sites)

nrow(windows)       # 36
```

    ## [1] 36

``` r
head(windows, 10)
```

    ## # A tibble: 10 × 6
    ##    start   end n_diag_sites lineages_with_specific_…¹ flank_variable_sites genes
    ##    <dbl> <dbl>        <int>                     <int>                <int> <chr>
    ##  1  4821  4970            5                         4                    2 nad2…
    ##  2  4931  5080            4                         4                    2 nad2…
    ##  3  4791  4940            5                         4                    3 nad2 
    ##  4  4811  4960            5                         4                    3 nad2…
    ##  5 12251 12400            6                         4                    3 nad5 
    ##  6 12261 12410            6                         4                    3 nad5 
    ##  7 12271 12420            6                         4                    3 nad5 
    ##  8  4801  4950            5                         4                    4 nad2…
    ##  9  4901  5050            5                         4                    4 nad2…
    ## 10  4911  5060            5                         4                    5 nad2…
    ## # ℹ abbreviated name: ¹​lineages_with_specific_base

``` r
# Table 3: bases at the diagnostic sites of the two chosen regions
regions3 <- tibble(region = c("Region 1", "Region 2"), start = c(12251, 4821), end = c(12400, 4970))

table3 <- regions3 %>%
  mutate(pos = map2(start, end, ~ diag_pos[diag_pos >= .x & diag_pos <= .y])) %>%
  unnest(pos) %>%
  mutate(gene = gene_at(pos)) %>%
  bind_cols(as_tibble(fixed[.$pos, , drop = FALSE])) %>%
  select(region, position = pos, gene, all_of(lineages))
table3
```

    ## # A tibble: 11 × 8
    ##    region  position gene  `Eastern Clade III` `Eastern Clade IV` `Western Clade`
    ##    <chr>      <int> <chr> <chr>               <chr>              <chr>          
    ##  1 Region…    12277 nad5  C                   C                  C              
    ##  2 Region…    12289 nad5  G                   G                  G              
    ##  3 Region…    12293 nad5  G                   G                  G              
    ##  4 Region…    12340 nad5  T                   T                  T              
    ##  5 Region…    12385 nad5  C                   T                  C              
    ##  6 Region…    12394 nad5  C                   C                  T              
    ##  7 Region…     4821 nad2  G                   A                  A              
    ##  8 Region…     4865 nad2  G                   A                  A              
    ##  9 Region…     4921 nad2  A                   G                  A              
    ## 10 Region…     4935 nad2  C                   C                  C              
    ## 11 Region…     4969 trnW  A                   A                  A              
    ## # ℹ 2 more variables: `Eastern Clade II` <chr>, `Eastern Clade I` <chr>

### Sites private to Eastern Clade I (Figure S4)

A comparison of C\>T/G\>A changes (the type caused by post-mortem DNA
damage) with the reverse T\>C/A\>G changes tests for damage in these two
historical specimens.

``` r
ch_l <- as.character(aln)
is_I <- lin_vec == "Eastern Clade I"
acgt <- function(x) x[x %in% c("a", "c", "g", "t")]

priv <- map_dfr(seq_len(L), function(i) {
  b_I <- acgt(ch_l[is_I, i]); b_o <- acgt(ch_l[!is_I, i])
  if (length(b_I) == sum(is_I) && n_distinct(b_I) == 1 && length(b_o) && !(b_I[1] %in% b_o))
    tibble(pos = i, clade_I = toupper(b_I[1]), others = toupper(names(which.max(table(b_o)))))
}) %>%
  mutate(change = paste0(others, ">", clade_I),
         type = case_when(change %in% c("C>T", "G>A") ~ "C>T / G>A",
                          change %in% c("T>C", "A>G") ~ "T>C / A>G",
                          TRUE ~ "Transversion"),
         gene = gene_at(pos))

nrow(priv)          
```

    ## [1] 79

``` r
count(priv, type)     
```

    ## # A tibble: 3 × 2
    ##   type             n
    ##   <chr>        <int>
    ## 1 C>T / G>A       37
    ## 2 T>C / A>G       37
    ## 3 Transversion     5

``` r
p_sites <- ggplot(priv, aes(x = pos, colour = type)) +
  geom_segment(aes(xend = pos, y = 0, yend = 1), linewidth = 0.5) +
  scale_colour_manual(values = c("C>T / G>A" = "#D55E00", "T>C / A>G" = "#0072B2",
                                 "Transversion" = "grey30"), name = NULL) +
  scale_x_continuous(limits = c(1, L), expand = c(0, 0)) +
  theme_void() + theme(legend.position = "top")

p_genes <- ggplot(genes) +
  geom_rect(aes(xmin = start, xmax = end, ymin = 0, ymax = 1, fill = type), colour = "white") +
  geom_text(data = filter(genes, type != "tRNA"),
            aes(x = (start + end) / 2, y = 0.5, label = gene), size = 2.3, angle = 90) +
  scale_fill_manual(values = c("Protein-coding" = "#BBD7EA", "rRNA" = "#F3D9A4",
                               "tRNA" = "grey80", "Control region" = "#C9B6DE"), name = NULL) +
  scale_x_continuous(limits = c(1, L), expand = c(0, 0),
                     labels = scales::label_number(big.mark = ",")) +
  theme_classic() +
  theme(axis.line.y = element_blank(), axis.text.y = element_blank(),
        axis.ticks.y = element_blank(), legend.position = "bottom") +
  labs(x = "Position in mitogenome (bp)", y = NULL)

clade_I_fig <- p_sites / p_genes
clade_I_fig
```

![](Dugong_mt_DNA_files/figure-gfm/unnamed-chunk-23-1.png)<!-- -->

Substitution models were selected with ModelFinder:

``` bash
iqtree3 -s Eastern_Clade_${c}_skyline.fasta -m MF \
```

### Figure 6: Demography

``` r
read_skyline <- function(file) read_tsv(file, skip = 1, col_types = cols()) %>%
  filter(!is.na(mean), !is.na(time))

x_cutoff <- 30000

plot_skyline <- function(dat, label) {
  ggplot(dat, aes(x = time)) +
    geom_ribbon(aes(ymin = lower, ymax = upper), fill = "grey80", alpha = 0.7) +
    geom_line(aes(y = mean), linewidth = 1) +
    scale_x_reverse(expand = c(0, 0)) +
    coord_cartesian(xlim = c(x_cutoff, 0)) +
    scale_y_continuous(labels = scales::label_number(scale = 1e-6, suffix = " m", accuracy = 0.1)) +
    theme_bw() +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank()) +
    labs(y = expression(N[e] %*% tau), x = NULL) +
    annotate("text", x = x_cutoff * 0.97, y = Inf, label = label,
             hjust = 0, vjust = 1.9, size = 4, fontface = "bold")
}

sea <- read_tsv(f$sea_level, comment = "#", col_types = cols()) %>%
  mutate(time = age_calkaBP * 1000)

p_sea <- ggplot(sea, aes(x = time, y = SeaLev_shortPC1)) +
  geom_ribbon(aes(ymin = SeaLev_shortPC1_err_lo, ymax = SeaLev_shortPC1_err_up),
              fill = "steelblue", alpha = 0.3) +
  geom_line(linewidth = 1) +
  scale_x_reverse(expand = c(0, 0), labels = scales::label_number(big.mark = ",")) +
  coord_cartesian(xlim = c(x_cutoff, 0)) +
  theme_bw() +
  labs(x = "Time before present (years)", y = "Sea level (m)")

skyline_fig <- plot_grid(plot_skyline(read_skyline(f$sky_III), "Eastern Clade III"),
                         plot_skyline(read_skyline(f$sky_IV),  "Eastern Clade IV"),
                         p_sea, ncol = 1, align = "v", axis = "lr",
                         rel_heights = c(1, 1, 0.6))
```

    ## Warning: Removed 368 rows containing missing values or values outside the scale range
    ## (`geom_ribbon()`).

    ## Warning: Removed 368 rows containing missing values or values outside the scale range
    ## (`geom_line()`).

``` r
skyline_fig
```

![](Dugong_mt_DNA_files/figure-gfm/unnamed-chunk-25-1.png)<!-- -->

## 9. Maps of each lineage (supplementary figure)

Modern samples use their collection coordinates. Historical specimens
are placed at approximate coordinates of the locality in the museum
record (SDG309, recorded from the Chatham Islands in New Zealand, is not
shown, as this is far outside of the normal range of dugongs).

``` r
hist_coords <- tribble(
  ~id,      ~lon,    ~lat,
  "SDG001", 153.20, -27.40,  "SDG003", 123.15,  -8.35,  "SDG004", 131.25,  -0.88,
  "SDG005",  44.00, -18.90,  "SDG006", 134.50,  -6.20,  "SDG008", 123.10, -10.75,
  "SDG009", 129.90,  -4.53,  "SDG011",  48.30, -13.60,  "SDG012", 108.27,  -2.88,
  "SDG091",  44.00, -18.90,  "SDG101",  34.28,  26.10,  "SDG107",  37.20,  19.60,
  "SDG115",  34.52,  28.50,  "SDG123",  48.30, -13.60,  "SDG131",  54.40,  24.45,
  "SDG133", 149.50, -21.00,  "SDG197",  53.80,  24.20,  "SDG199",  52.60,  24.32,
  "SDG203",  79.80,   8.50,  "SDG221",  34.28,  26.10,  "SDG245",  40.95,  -2.27,
  "SDG255",  43.26,  11.46,  "SDG259",  43.26,  11.46,  "SDG263",  43.26,  11.46,
  "SDG267",  43.15,  11.60,  "SDG271",  43.30, -11.70,  "SDG277",  39.40,  -5.00,
  "SDG287",  39.75,  -7.90,  "SDG289",  42.70,  15.70,  "SDG333", 142.30, -10.20,
  "SDG337", 146.85, -19.15,  "SDG339", 146.84, -19.18,  "SDG351",  79.50,   9.50,
  "SDG352",  93.50,   8.00,  "SDG355",  54.60,  24.60,  "SDG357",  50.60,  26.10,
  "SDG358",  38.00,  21.00,  "SDG360", 143.77,  -9.58,  "SDG362", 145.50, -16.50,
  "SDG363", 149.50, -21.00
)

pts <- bind_rows(
  dugong_meta %>%
    filter(bioplatforms_library_id %in% tip_df$label) %>%
    transmute(label = bioplatforms_library_id,
              lon = as.numeric(decimal_longitude_private),
              lat = as.numeric(decimal_latitude_private),
              location = if_else(country == "Australia", location_text,
                                 str_replace(country, "_", " ")),
              symbol = if_else(country == "Australia", "Modern, Australia",
                               "Modern, outside Australia")),
  tip_df %>% filter(source != "Modern") %>%
    inner_join(hist_coords, by = "id") %>%
    transmute(label, lon, lat,
              location = case_when(id %in% c("SDG333", "SDG360") ~ "Torres Strait",
                                   id %in% c("SDG337", "SDG339") ~ "Townsville",
                                   id == "SDG001" ~ "Moreton Bay",
                                   TRUE ~ hist_country),
              symbol = "Historical")
) %>%
  left_join(select(tip_df, label, lineage), by = "label") %>%
  filter(!is.na(lon))

count(pts, lineage, symbol)
```

    ## # A tibble: 11 × 3
    ##    lineage           symbol                        n
    ##    <chr>             <chr>                     <int>
    ##  1 Eastern Clade I   Historical                    2
    ##  2 Eastern Clade II  Historical                    4
    ##  3 Eastern Clade II  Modern, Australia             1
    ##  4 Eastern Clade II  Modern, outside Australia     3
    ##  5 Eastern Clade III Historical                    5
    ##  6 Eastern Clade III Modern, Australia            79
    ##  7 Eastern Clade III Modern, outside Australia     9
    ##  8 Eastern Clade IV  Historical                    4
    ##  9 Eastern Clade IV  Modern, Australia            99
    ## 10 Western Clade     Historical                   25
    ## 11 Western Clade     Modern, outside Australia     3

``` r
world <- map_data("world")

loc_cols <- c(
  "Shark Bay" = "#30123BFF", "Exmouth Gulf" = "#3C3286FF", "Barrow Island" = "#4452C0FF",
  "Port Hedland" = "#476FE7FF", "Broome" = "lightskyblue", "One Arm Point" = "lightblue",
  "Darwin" = "paleturquoise", "Pellew Islands" = "#18D8C9FF", "Wellesley Islands" = "darkcyan",
  "Torres Strait" = "darkgreen", "Turtle Head Island" = "seagreen", "Starcke" = "darkseagreen",
  "Elim Beach" = "lightgreen", "Daintree" = "greenyellow", "Port Douglas" = "yellow",
  "Yarrabah" = "gold", "Hinchinbrook" = "orange", "Townsville" = "darkorange",
  "Airlie Beach" = "coral", "Clairview" = "tomato", "Shoalwater Bay" = "indianred",
  "Emu Park" = "firebrick", "Gladstone" = "darkred", "Hervey Bay" = "maroon",
  "Great Sandy Strait" = "darkmagenta", "Moreton Bay" = "orchid",
  "UAE" = "rosybrown4", "Palau" = "mediumblue", "Malaysia" = "green", "Japan" = "lightpink1",
  "New Caledonia" = "khaki1", "Queensland" = "red", "Sydney" = "pink",
  "Indonesia" = "steelblue4", "Nicobar Islands" = "slateblue", "Sri Lanka" = "sienna",
  "India" = "tan3", "Bahrain" = "plum4", "Yemen" = "goldenrod4", "Red Sea" = "lightsalmon3",
  "Egypt" = "peru", "Sudan" = "burlywood3", "Djibouti" = "cadetblue", "Kenya" = "olivedrab",
  "Tanzania" = "darkolivegreen", "Comoros" = "chartreuse3", "Madagascar" = "black"
)
setdiff(unique(pts$location), names(loc_cols))    # locations without a colour: should be empty
```

    ## character(0)

``` r
loc_n   <- count(pts, location)
loc_lab <- setNames(paste0(loc_n$location, " (n = ", loc_n$n, ")"), loc_n$location)
present <- names(loc_cols)[names(loc_cols) %in% loc_n$location]
lin_n   <- count(pts, lineage)
lin_lab <- setNames(paste0(lin_n$lineage, " (n = ", lin_n$n, ")"), lin_n$lineage)

extents <- list(
  "Eastern Clade III" = list(x = c(105, 170), y = c(-36,   0)),
  "Eastern Clade IV"  = list(x = c(135, 158), y = c(-36,  -7)),
  "Western Clade"     = list(x = c( 30, 100), y = c(-28,  32)),
  "Eastern Clade II"  = list(x = c(105, 145), y = c(-16,  32)),
  "Eastern Clade I"   = list(x = c( 74, 114), y = c(-18,  30))
)

plot_lineage_map <- function(l, legend = FALSE) {
  d <- filter(pts, lineage == l)
  set.seed(1)
  ggplot() +
    geom_polygon(data = world, aes(long, lat, group = group),
                 colour = "grey70", fill = "grey95", linewidth = 0.2) +
    geom_jitter(data = filter(d, symbol == "Historical"),
                aes(lon, lat, colour = location), shape = 0, size = 2.2, stroke = 0.8,
                width = 0.3, height = 0.3) +
    geom_point(data = filter(d, symbol != "Historical"),
               aes(lon, lat, colour = location, shape = symbol), size = 2.4) +
    scale_shape_manual(values = c("Modern, Australia" = 16, "Modern, outside Australia" = 15),
                       guide = "none") +
    scale_colour_manual(values = loc_cols, limits = present, breaks = present,
                        labels = loc_lab[present], name = "Location") +
    coord_sf(xlim = extents[[l]]$x, ylim = extents[[l]]$y, expand = FALSE) +
    theme_classic() +
    theme(plot.title = element_text(face = "bold", size = 11, hjust = 0.5),
          panel.border = element_rect(colour = "grey60", fill = NA),
          axis.title = element_blank(),
          legend.position = if (legend) "right" else "none") +
    labs(title = lin_lab[l])
}

maps_l <- setNames(lapply(lineages, plot_lineage_map), lineages)

# One shared legend with every location
legend_shapes <- sapply(present, function(l) {
  s <- unique(pts$symbol[pts$location == l])
  if ("Modern, Australia" %in% s) 16 else if ("Modern, outside Australia" %in% s) 15 else 0
})
leg <- get_legend(
  ggplot(pts, aes(lon, lat, colour = location)) + geom_point() +
    scale_colour_manual(values = loc_cols, limits = present, breaks = present,
                        labels = loc_lab[present], name = "Location") +
    guides(colour = guide_legend(ncol = 2, override.aes = list(shape = unname(legend_shapes), size = 3))) +
    theme_classic()
)

top    <- maps_l[["Eastern Clade III"]] | maps_l[["Eastern Clade IV"]] | maps_l[["Western Clade"]]
bottom <- maps_l[["Eastern Clade II"]]  | maps_l[["Eastern Clade I"]]  | wrap_elements(full = leg)

map_fig <- (top + plot_layout(widths = c(1.4, 0.8, 1.2))) /
           (bottom + plot_layout(widths = c(1, 1, 1.3)))
map_fig
```

![](Dugong_mt_DNA_files/figure-gfm/unnamed-chunk-27-1.png)<!-- -->
