## Code to process 16S rRNA data and target potential pathogens in Skidaway River
# Updated 12/2/2026
# Connor Burk & Sean Anderson

# Load in packages
library(qiime2R)
library(phyloseq)
library(vegan)
library(tidyverse)
library(dplyr)
library(corrplot)
library(Hmisc)
library(mdatools)
library(corrtable)
library(ggplot2)
library(ggpubr)

# Read in the 16S table file and convert to data frame
table_16S <- read_qza("16S-table.qza")
frame_16S <- table_16S$data %>% as.data.frame()
colnames(frame_16S)[1:3] <- c("011818-A-G10", "011818-B-G11", "011818-C-G12") # Some date labels were slightly off; fix these
colnames(frame_16S)[57:59] <- c("081717-A-D7", "081717-B-D8", "081717-C-D9")
colnames(frame_16S)[89:91] <- c("120817-A-G4", "120817-B-G5", "120817-C-G6")

# Upload the 16S taxa table
taxa_table_16S <- read_qza("16S-tax.qza")

# Convert to data frame, separate data into multiple columns based on taxa levels
taxa_frame_16S <- taxa_table_16S$data %>% 
as.data.frame() %>%
separate(Taxon, sep = ';', c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")) %>% 
column_to_rownames("Feature.ID") %>% # Take 'Feature.ID' column and assign it to the row name for phyloseq friendly format
dplyr::select(-Confidence) # Remove confidence column 

# Clean up the taxonomy names for each level
taxa_frame_16S$Kingdom <- gsub("^.{0,5}", "", taxa_frame_16S$Kingdom)
taxa_frame_16S$Phylum <- gsub("^.{0,5}", "", taxa_frame_16S$Phylum)
taxa_frame_16S$Class <- gsub("^.{0,5}", "", taxa_frame_16S$Class)
taxa_frame_16S$Order <- gsub("^.{0,5}", "", taxa_frame_16S$Order)
taxa_frame_16S$Family <- gsub("^.{0,5}", "", taxa_frame_16S$Family)
taxa_frame_16S$Genus <- gsub("^.{0,5}", "", taxa_frame_16S$Genus)
taxa_frame_16S$Species<- gsub("^.{0,5}", "", taxa_frame_16S$Species)

# Load metadata file
metadata_16S <- read.table("Metadata_16S.txt", header = TRUE, row.names = 1, check.names = F, sep = "\t")

# Create phyloseq object
phylo_16S <- phyloseq(tax_table(as.matrix(taxa_frame_16S)), otu_table(frame_16S, taxa_are_rows = T), sample_data(metadata_16S))

taxa_names(phylo_16S) <- paste0("ASV", seq(ntaxa(phylo_16S))) # Rename ASVs to be sequential

# Plot rarefaction curves
tab <- otu_table(phylo_16S) 
class(tab) <- "matrix" # Force the class of otu_table to fit rarecurve 
tab <- t(tab) # Change ASVs to columns for vegan
rare <- rarecurve(tab, step = 1000, sample = 10000, lwd = 2, ylab = "ASVs", label = F) # Create rarefaction curve

# Filter out singletons (ASVs only found once)
phylo_16S_filt <- filter_taxa(phylo_16S, function (x) {sum(x) > 1}, prune = TRUE)

# Rarefy data to the minimum sequence number
phylo_16S_rare <- rarefy_even_depth(phylo_16S_filt, sample.size = min(sample_sums(phylo_16S_filt)), rngseed = 714, 
                                    replace =TRUE, trimOTUs = TRUE, verbose = TRUE)
sample_sums(phylo_16S_rare) # Verify sample depth after rarefying; now all samples have 51780 reads for analysis

# Determine relative abundance at family level; helps to find the most important groups
order_16S <- tax_glom(phylo_16S_rare, taxrank = "Family", NArm = FALSE)
order_16S <- transform_sample_counts(order_16S, function(x)100* x / sum(x)) # Turn sample counts into a relative abundance value
OTU <- otu_table(order_16S)
TAX <- tax_table(order_16S)[,"Family"]
Average <- as.data.frame(rowMeans(OTU))
names(Average) <- c("Mean")
Table <- merge(TAX, Average, by = 0, all = TRUE)

## Temporal relative abundance plots for potential pathogens: Vibrionaceae, Coxiellaceae, Legionellaceae, Francisellaceae
abund_16S <- psmelt(order_16S) # Melt phyloseq object into data frame
abund_16S$Family <- as.character(abund_16S$Family)
abund_16S_Fam <- subset(abund_16S, grepl("Vibrionaceae|Coxiellaceae|Legionellaceae|Francisellaceae", abund_16S$Family)) # Subset to taxa of interest

# Generate abundance plots of groups over time
p <- ggplot(abund_16S_Fam, aes(factor(Date), Abundance, group = Family))
p$data$Date = factor(p$data$Date, levels=c(31617, 32217, 32917, 41217, 42017, 50317, 60717, 61517, 62217, 70617, 72117, 72717, 80317, 81017, 81617, 82317, 83017, 90617, 92017, 92617, 100417, 101117, 101817, 110817, 111617, 112117, 120717, 121417, 11618, 12418, 20118, 20818, 22118)) # Reorder sampling date (x-axis)
p + geom_point(aes(fill = Family)) +
  geom_smooth(se = TRUE, linetype = "solid", size = 1, level = 0.95, fill = "grey45", color = "black", alpha = 0.4, method = "loess") +
  facet_wrap(~ Family, ncol = 2, scales = "free_y") + theme_bw() + ylab("Relative Abundance (%)") + xlab("Day") +
  theme(legend.position = "none") + guides(fill = guide_legend(ncol = 2)) + theme(axis.text.x=element_text(angle = 90, vjust = 0.5, size = 10), label)
#ggsave(filename = "FamilyAbund16S.svg", plot = p, path = "figs", scale = 1, width = 12, height = 7, dpi = 600)

# Verify abundance total = 100 by adding all abundance values together
verify <- abund_16S %>%
  group_by(Sample) %>%
  dplyr::summarize(totalAbund = sum(Abundance))
print(verify$totalAbund)

# Temporal plots -- environmental metadata over time
meta <- abund_16S[,c(4:17)] %>% # Subset metadata of interest and summarize mean across replicates
  group_by(Date) %>%
  summarize_at(.vars = c("Temp", "Salinity", "Chlorophyll","Phosphate", "Nitrate", "Silicate", "Ammonium", "POC", "PON", "Solar", "DO"), .funs = mean)
  meta_long <- meta %>%
  pivot_longer(cols = c("Temp", "Salinity", "Chlorophyll","Phosphate", "Nitrate", "Silicate", "Ammonium", "POC", "PON", "Solar", "DO"), names_to = "Variable", values_to = "Value")
p2 <- ggplot(meta_long, aes(factor(Date), Value))
p2$data$Date = factor(p2$data$Date, levels=c(31617, 32217, 32917, 41217, 42017, 50317, 60717, 61517, 62217, 70617, 72117, 72717, 80317, 81017, 81617, 82317, 83017, 90617, 92017, 92617, 100417, 101117, 101817, 110817, 111617, 112117, 120717, 121417, 11618, 12418, 20118, 20818, 22118)) # Reorder sampling date (x-axis)
p2 + geom_point(aes(fill = Value)) +
  geom_smooth(se = TRUE, linetype = "solid", size = 1, level = 0.95, fill = "grey45", color = "black", alpha = 0.4, method = "loess") +
  facet_wrap(~ Variable, ncol = 3, scales = "free") + 
  theme(axis.text.x = element_text(angle = 90, size = 8))
  
# Correlation heatmap of abundance vs. environmental factors
col_list <- c("Abundance", "Temp", "Salinity", "Chlorophyll","Phosphate", "Nitrate", "Silicate", "Ammonium", "POC", "PON", "Solar", "DO") # Define desired columns
mean.16S_Fam <- abund_16S_Fam %>%  # Data frame grouped by sample and family
  group_by(Sample, Family) %>%
  summarize_at(.vars = col_list, .funs = mean)

factors2 <- mean.16S_Fam[, c(1, 3:14)]
factors2 <- factors2[-c(257:268), ] # Remove 9/6 where nutrient data not taken (this code is done manually and needs to be changed if grep argument used to select families changes)
factors2 <- factors2[!duplicated(factors2$Sample), ]
factors2 <- factors2[,-c(1,2)]

abund_split2 <- mean.16S_Fam[, c(2,3:14)] # Create subset data frame with taxa (family-level) & relative abundance
abund_split2 <- abund_split2[-c(257:268), c(1,2)] # Remove 9/6
abund_split2 <- do.call('data.frame', split(abund_split2, abund_split2$Family)) # Split into Taxa.genus and Taxa.abundance columns
abund_final2 <- abund_split2[, c(2,4,6,8)] # Select Taxa.abundance columns only

# Rename columns for better labeling in the plot
for (i in 1:4){
  i2 = c("Coxiellaceae", "Francisellaceae", "Legionellaceae", "Vibrionaceae")
  abund_final2 <- abund_final2 %>%
    rename_at(i, ~i2[i])
}

res3 <- Hmisc::rcorr((as.matrix(factors2)), as.matrix(abund_final2), type = "spearman") # Estimate spearman correlation coefficient & p-values 
coeff2 <- res3$r # Subset coefficient 
pvalue2 <- res3$P # Subset p-values 

# Set .svg file to export 16S correlation matrix; plot correlation matrix
#svg("corrplot_family.svg")
corrplot(coeff2, p.mat = pvalue2, outline = TRUE, type = "lower", insig = "blank", sig.level = 0.05, 
         pch.col = 0.9, tl.col = "black", tl.srt = 45, method = "color", addgrid.col = "black",
         tl.cex = 1.25, cl.cex = 1.25) #create corr plot
#dev.off()

# Create correlation table (used final page of paper)
cbind <- cbind(factors2, abund_final2)
corrtable <- correlation_matrix(cbind, type = "spearman", use = "lower")
#save_correlation_matrix(cbind, filename = "corrtable.csv", type = "spearman", use = "lower", digits = 2) 

# Bar plot total # of occurrences by potential pathogen taxa 
occur <- abund_16S_Fam # Rename
occur <- occur %>% # Mutate based on where taxa is present
  mutate(Present = Abundance > 0) %>%
  group_by(Date, Season, Family) %>%
  summarise(n_present = sum(Present, na.rm = TRUE), .groups = "drop")
occur <- subset(occur, occur$n_present > 0)
occur$Family <- factor(occur$Family, levels = c("Vibrionaceae", "Coxiellaceae", "Francisellaceae", "Legionellaceae")) # Set the levels of groups in the plot
occur$Season <- factor(occur$Season, levels = c("Spring", "Summer", "Fall", "Winter")) # Set the level of seasons

# Create barplot
p3 <- ggplot(occur, aes(x = Family, fill = Season)) +
  geom_bar(stat = "count") + 
  scale_fill_manual("Season", values = c("Spring" = "mediumseagreen", "Summer" = "palegoldenrod", "Fall" = "orange", "Winter" = "darkturquoise")) +
  labs(y = "# of Sample Days Present", x = "Family") +
  theme(panel.background = element_rect(fill = "white", color = "white"), 
        panel.border = element_rect(color = "black"),
        panel.grid.major.y = element_line(color = "grey15"),
        axis.ticks.length = unit(0, "mm"),
        text = element_text(size = 28)) +
  geom_hline(yintercept = 33, linetype = 3, color = "grey15") +
  geom_text(y = 33, x = 3,label = "Total Sample Days", vjust = 1.2, size = 8, color = "grey15") +
  scale_y_continuous(expand = c(0,0), limits = c(0,35))
p3
#ggsave(filename="OccurBarplot.svg", plot = p3, path = "figs", scale = 1, width = 12, height = 12, dpi = 1200)

## Prepare for scatter plots of relative abundance vs. significant env factors
# Separate data frame into one for each of the families
grouped2 <- abund_16S_Fam %>%
  subset(Date != 90617)
coxceae_df <- grouped2[grouped2$Family == "Coxiellaceae", ]
franceae_df <- grouped2[grouped2$Family == "Francisellaceae",]
legceae_df <- grouped2[grouped2$Family == "Legionellaceae",]
vibceae_df <- grouped2[grouped2$Family == "Vibrionaceae",]

# Scatter: Coxiellaceae vs factors (base factors from the heatmap)
coxP1 <- ggscatter(coxceae_df, x = "Temp", y = "Abundance", cor.method = "spearman", cor.coef = TRUE, add = "reg.line", conf.int = TRUE)
coxP2 <- ggscatter(coxceae_df, x = "Chlorophyll", y = "Abundance", cor.method = "spearman", cor.coef = TRUE, add = "reg.line", conf.int = TRUE)
coxP3 <- ggscatter(coxceae_df, x = "Phosphate", y = "Abundance", cor.method = "spearman", cor.coef = TRUE, add = "reg.line", conf.int = TRUE)
coxP4 <- ggscatter(coxceae_df, x = "Nitrate", y = "Abundance", cor.method = "spearman", cor.coef = TRUE, add = "reg.line", conf.int = TRUE)
coxP5 <- ggscatter(coxceae_df, x = "POC", y = "Abundance", cor.method = "spearman", cor.coef = TRUE, add = "reg.line", conf.int = TRUE)
coxP6 <- ggscatter(coxceae_df, x = "PON", y = "Abundance", cor.method = "spearman", cor.coef = TRUE, add = "reg.line", conf.int = TRUE)
coxP7 <- ggscatter(coxceae_df, x = "Solar", y = "Abundance", cor.method = "spearman", cor.coef = TRUE, add = "reg.line", conf.int = TRUE)
coxP8 <- ggscatter(coxceae_df, x = "DO", y = "Abundance", cor.method = "spearman", cor.coef = TRUE, add = "reg.line", conf.int = TRUE)

# scatter: Francisellaceae vs factors (base factors from the heatmap)
franP1 <- ggscatter(franceae_df, x = "Temp", y = "Abundance", cor.method = "spearman", cor.coef = TRUE, add = "reg.line", conf.int = TRUE)
franP2 <- ggscatter(franceae_df, x = "Phosphate", y = "Abundance", cor.method = "spearman", cor.coef = TRUE, add = "reg.line", conf.int = TRUE)
franP3 <- ggscatter(franceae_df, x = "Nitrate", y = "Abundance", cor.method = "spearman", cor.coef = TRUE, add = "reg.line", conf.int = TRUE)
franP4 <- ggscatter(franceae_df, x = "Silicate", y = "Abundance", cor.method = "spearman", cor.coef = TRUE, add = "reg.line", conf.int = TRUE)
franP5 <- ggscatter(franceae_df, x = "Ammonium", y = "Abundance", cor.method = "spearman", cor.coef = TRUE, add = "reg.line", conf.int = TRUE)
franP6 <- ggscatter(franceae_df, x = "Solar", y = "Abundance", cor.method = "spearman", cor.coef = TRUE, add = "reg.line", conf.int = TRUE)
franP7 <- ggscatter(franceae_df, x = "DO", y = "Abundance", cor.method = "spearman", cor.coef = TRUE, add = "reg.line", conf.int = TRUE)

# scatter: legionellaceae vs factors (base factors from the heatmap)
legP1 <- ggscatter(legceae_df, x = "Phosphate", y = "Abundance", cor.method = "spearman", cor.coef = TRUE, add = "reg.line", conf.int = TRUE)
legP2 <- ggscatter(legceae_df, x = "Nitrate", y = "Abundance", cor.method = "spearman", cor.coef = TRUE, add = "reg.line", conf.int = TRUE)
legP3 <- ggscatter(legceae_df, x = "POC", y = "Abundance", cor.method = "spearman", cor.coef = TRUE, add = "reg.line", conf.int = TRUE)

# scatter: vibrionaceae vs factors (base factors from the heatmap)
vibP1 <- ggscatter(vibceae_df, x = "Temp", y = "Abundance", cor.method = "spearman", cor.coef = TRUE, add = "reg.line", conf.int = TRUE)
vibP2 <- ggscatter(vibceae_df, x = "Salinity", y = "Abundance", cor.method = "spearman", cor.coef = TRUE, add = "reg.line", conf.int = TRUE)
vibP3 <- ggscatter(vibceae_df, x = "DO", y = "Abundance", cor.method = "spearman", cor.coef = TRUE, add = "reg.line", conf.int = TRUE)

## Partial Least Squares Regression -- Vibrionaceae
x.vib.c <- as.matrix(vibceae_df[, c(7:17), ]) # Create independent variable data frame
y.vib.c <- as.matrix(vibceae_df[, 3, drop = FALSE]) # Create response variable data frame

m.vib <- pls(x.vib.c, y.vib.c, 11, scale = TRUE, center = TRUE, cv = 1, ncomp.selcrit = "min") # Core pls function

show(m.vib$ncomp.selected) # Show number optimal number of components
plot(m.vib) # Make plots
#summary(m.vib)
#summary(m.vib$res$cal)
plotPredictions(m.vib$res$cal, show.stat = TRUE) # Plot predictions
plotVIPScores(m.vib, type =  "h", show.labels = TRUE) # Plot VIP scores

# Identifying & filtering outliers
m1.vib = pls(x.vib.c, y.vib.c, 11, scale = TRUE, center = TRUE, cv = 1, lim.type = "ddmoments")
plotXYResiduals(m1.vib, show.labels = TRUE, labels = "indices")
m.vib = setDistanceLimits(m1.vib, lim.type = "ddrobust")
plotXYResiduals(m.vib, show.labels = TRUE, labels = "indices")
outliers = which(categorize(m.vib, m.vib$res$cal) == "outlier") # There were no outliers detected

# PLS for Coxiellaceae now
x.cox.c <- as.matrix(coxceae_df[, c(7:17), drop = FALSE])
y.cox.c <- as.matrix(coxceae_df[, 3, drop = FALSE])
 
m.cox <- pls(x.cox.c, y.cox.c, 11, scale = TRUE, center = TRUE, cv = 1, ncomp.selcrit = "min") # Core function

show(m.cox$ncomp.selected)
plot(m.cox)
#summary(m.cox)
#summary(m.cox$res$cal)
#summary(m.cox$res$test)
plotPredictions(m.cox$res$cal, show.stat = TRUE)
plotVIPScores(m.cox, type =  "h", show.labels = TRUE)

m1.cox = pls(x.cox.c, y.cox.c, 11, scale = TRUE, center = TRUE, cv = 1, lim.type = "ddmoments")
plotXYResiduals(m1.cox, show.labels = TRUE, labels = "indices")
m.cox = setDistanceLimits(m.cox, lim.type = "ddrobust")
plotXYResiduals(m.cox, show.labels = TRUE, labels = "indices")
outliers.cox = which(categorize(m.cox, m.cox$res$cal) == "outlier") # No outliers ID'd

# Repeat PLS for Francisellaceae
x.fran.c <- as.matrix(franceae_df[, c(7:17), drop = FALSE])
y.fran.c <- as.matrix(franceae_df[, 3, drop = FALSE])

m.fran <- pls(x.fran.c, y.fran.c, 11, scale = TRUE, center = TRUE, cv = 1, ncomp.selcrit = "min")

show(m.fran$ncomp.selected)
plot(m.fran)
#summary(m.fran)
#summary(m.fran$res$cal)
#summary(m.fran$res$test)
plotPredictions(m.fran$res$cal, show.stat = TRUE)
plotVIPScores(m.fran, type =  "h", show.labels = TRUE)

# Run outlier code
m1.fran = pls(x.fran.c, y.fran.c, 11, scale = TRUE, center = TRUE, cv = 1, lim.type = "ddmoments")
plotXYResiduals(m1.fran, show.labels = TRUE, labels = "indices")
m.fran = setDistanceLimits(m1.fran, lim.type = "ddrobust")
plotXYResiduals(m1.fran, show.labels = TRUE, labels = "indices")
outliers.fran = which(categorize(m.fran, m.fran$res$cal) == "outlier") 

x.fran.0 <- x.fran.c[outliers.fran, ,drop = FALSE] # Separate matrix for outliers
x.fran.1 <- x.fran.c[-outliers.fran, , drop = FALSE]

y.fran.0 <- y.fran.c[outliers.fran, ,drop = FALSE] # separate matrix for outliers
y.fran.1 <- y.fran.c[-outliers.fran, ,drop = FALSE]

m1.fran = pls(x.fran.1, x.fran.1, 11, scale = TRUE, center = TRUE, cv = 1, ncomp.selcrit = "min") # Re-run PLS function with outliers removed
show(m1.fran$ncomp.selected) # Show number of components selected
plotVIPScores(m1.fran, type = "h", show.labels = TRUE)
plotRMSE(m1.fran)
plotPredictions(m1.fran$res$cal, show.stat = TRUE)
plot(m1.fran)

# PLS for Legionellaceae
x.leg.c <- as.matrix(legceae_df[, c(7:17), drop = FALSE])
y.leg.c <- as.matrix(legceae_df[, 3, drop = FALSE])

m.leg <- pls(x.leg.c, y.leg.c, 11, scale = TRUE, center = TRUE, cv = 1, ncomp.selcrit = "min")

show(m.leg$ncomp.selected)
plot(m.leg)
#summary(m.leg)
#summary(m.leg$res$cal)
plotPredictions(m.leg$res$cal, show.stat = TRUE)
plotVIPScores(m.leg, type =  "h", show.labels = TRUE)

m1.leg = pls(x.vib.c, y.vib.c, 11, scale = TRUE, center = TRUE, cv = 1, lim.type = "ddmoments")
plotXYResiduals(m1.leg, show.labels = TRUE, labels = "indices")
m.leg = setDistanceLimits(m.leg, lim.type = "ddrobust")
plotXYResiduals(m1.leg, show.labels = TRUE, labels = "indices")
outliers.leg = which(categorize(m.leg, m.leg$res$cal) == "outlier") # No outliers ID'd

# PCA -- Vibrionaceae
vibceae_df$Season.Numeric <- as.numeric(factor(vibceae_df$Season, levels = c("Spring", "Summer", "Fall", "Winter")))
pca.vib <- pca(vibceae_df[, c(7:17)], 7, scale = TRUE, info = "PCA Model -- Vibrionaceae")
summary(pca.vib)
pca.vib <- selectCompNum(pca.vib, 5)

g <- factor(vibceae_df$Season, labels = c("Spring", "Summer", "Fall", "Winter"))
p.pcavib <- plotScores(pca.vib$res$cal, cgroup = g)
p.loadingvib <- mdaplot(pca.vib$loadings, type = "p", show.labels = TRUE, show.lines = c(0,0), cex = 1.5, colmap = c("black", "white"))
p.pcavib <- mdaplot(pca.vib$res$cal$scores, type = "p", show.lines = c(0, 0), cgroup = g, cex = 1.25, colmap = c("green", "red", "yellow", "blue"))

## Plot Akashiwo sanguinea relative abundance over time using ASV data from 18S dataset -- for comparison w/ 16S pathogen figure
abund_18S <- read.csv("ASV_abundance_rel.csv") # Import 18S abundance table
akashiwo_df <- abund_18S[,c("Date", "ASV_20")] # Subset to abundance & ASV assigned to Akashiwo (ASV 20)
akashiwo_df$ASV_20 <- akashiwo_df$ASV_20* 100
names(akashiwo_df)[names(akashiwo_df) == "Date"] <- "Sample" # Change column name to sample
akashiwo_df <- akashiwo_df %>% # Create new column with just the date, w/o "A,B,C" of the triplicates
  mutate(Date = substr(akashiwo_df$Sample, 1, 6))
akashiwo_df$Date <- as.numeric(akashiwo_df$Date) 

# Creating plots of Akashiwo over time
p_18S <- ggplot(akashiwo_df, aes(factor(Date), ASV_20))
p_18S$data$Date = factor(p_18S$data$Date, levels=c(031617, 032217, 032917, 041217, 042017, 050317, 060717, 061517, 062217, 070617, 072117, 072717, 080317, 081017, 081617, 082317, 083017, 090617, 092017, 092617, 100417, 101117, 101817, 110817, 111617, 112117, 120717, 121417, 011618, 012418, 020118, 020818, 022118)) # Reorder sampling date (x-axis)
p_18S <- p_18S + geom_point() +
  geom_smooth(aes(group = 1), se = TRUE, linetype = "solid", size = 1, level = 0.95, fill = "grey45", color = "black", alpha = 0.4, method = "loess") +
  theme_bw() + ylab("Relative Abundance (%)") + xlab("Day") +
  theme(legend.position = "none") + theme(axis.text.x=element_text(angle=90, vjust=0.5, size=10), label)
p_18S
#ggsave(filename="AkashiwoAbund.svg", plot = p_18S, path = "figs", scale = 1, width = 12, height = 7, dpi = 600)

# R Session information
sessionInfo()
