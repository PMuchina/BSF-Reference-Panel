# BSF-Reference-Panel

 A Haplotype Reference Panel and Genotype Imputation Framework for the Black Soldier Fly (Hermetia illucens)
 A haplotype reference panel for BSF, derived from 168 individuals sequenced at an average depth of 14.4×, including both wild and captive populations. The panel captures nearly 29.9 million high-quality SNPs, including rare alleles and population-specific variants, providing a foundation for reference-based imputation in this species. To demonstrate its utility, we benchmarked three imputation tools: QUILT v1.0.5, GLIMPSE2, and STITCH v1.7.2, across a range of sequencing depths and allele frequency bins. The results highlight trade-offs between accuracy and computational efficiency, offer practical guidelines for selecting imputation workflows, and demonstrate that lcWGS can deliver accurate and scalable genotyping in BSF. 

## 📄 Publications
Muchina P. et al. (2026). A haplotype reference panel and genotype imputation framework for the black soldier fly (Hermetia illucens). Genomics, 118, 111206. https://doi.org/10.1016/j.ygeno.2026.111206

Muchina P. et al. (2026). Human-mediated dispersal and breeding reshape global genomic patterns in black soldier flies. Genomics, 118, 111208. https://doi.org/10.1016/j.ygeno.2026.111208

## 📁 Repository Structure

```
├── 01_Variant calling - FastQC, Mapping, Variant calling, VCF filtering, and Phasing
├── 02_Imputation scripts - GLIMPSE2, QUILT, and STITCH (Building a reference panel and imputation)
└── 03_Imputation accuracy - R2, NRC, IQS calculation and plotting
```

## Imputation tools
1. [GLIMPSE2](https://odelaneau.github.io/GLIMPSE/) - [Read more](https://www.nature.com/articles/s41588-023-01438-3)
2. [QUILT](https://github.com/rwdavies/QUILT) - [Read more](https://www.nature.com/articles/s41588-021-00877-0)
3. [STITCH](https://github.com/rwdavies/STITCH) - [Read more](https://www.nature.com/articles/ng.3594)

## Imputation Accuracy
1. [VcfPPR](https://github.com/Zilong-Li/vcfppR) - [Read more](https://academic.oup.com/bioinformatics/article/40/2/btae049/7589925)

## 📬 Contact
For questions or collaborations, please reach out to **[Peter Muchina]** at [kimanimuchina@gmail.com](mailto:your.email@domain.com)
