## Investigating potential pathogenic bacteria in the Skidaway River Estuary

*Connor Burk, Sean Anderson, and Natalie Cohen*<br/>

This repository contains R code used to examine the temporal and environmental dynamics of four bacterial families containing potential pathogenic members in the Skidaway River Estuary (Georgia, USA): Vibrionaceae, Coxiellaceae, Legionellaceae, and Francisellaceae. This project is a targeted reanalysis of a previously published year-long 16S and 18S rRNA gene amplicon time series:

**Estuarine microbial networks and relationships vary between environmentally distinct communities**<br/>
*Sean R. Anderson and Elizabeth L. Harvey, (2022) [PeerJ](https://peerj.com/articles/14005/)*<br/> 

Original code, QIIME 2 files, and metadata are available in the [SkIO-network](https://github.com/sra34/SkIO-network/tree/main) GitHub repository. Raw sequence data are available through NCBI BioProjects PRJNA680039 (16S) and PRJNA575563 (18S).

### Data reanalysis overview

* 16S ASV count, taxonomy, and metadata files imported into R using `qiime2R` and merged with `phyloseq`
* Singleton ASVs removed and samples rarefied to a common sequencing depth
* Relative abundance and temporal dynamics of focal pathogen-associated families
* Seasonal occurrence of focal pathogen-associated families
* Spearman correlations between family-level relative abundance and environmental variables
* Partial least squares regression and PCA of environmental relationships
* Comparison of temporal pathogen dynamics with 18S relative abundance of *Akashiwo sanguinea*


**Note**: Family-level 16S ASV assignments are treated as pathogen-associated groups and do not confirm the presence of pathogenic species or strains.
