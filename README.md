# DLBCL_EV-mRNAseq

Repository for proccessing RNAseq data from extracellular vesicles related to:\
Wang, S., Steketee, M. F.B., Gómez-Martín, C. et al., Tumor-Informed Deconvolution of Circulating Extracellular Vesicle RNA in Large B-Cell Lymphoma Reveals On-treatment Tumor-Microenvironment Evolution. Available at SSRN: <https://ssrn.com/abstract=7004464> or <http://dx.doi.org/10.2139/ssrn.7004464>

## Running the pipeline

First install the snakemake environment using:

```         
conda env create -f envs/snakemake.yaml
```

Then you can run the snakemake pipeline per sequencing run:

```         
snakemake -j20 --use-conda
```
