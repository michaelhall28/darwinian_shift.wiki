# Downloading reference data

## Required files
The analysis requires a bgzipped fasta file of the genome sequence and a file containing exon start and end locations.  

The files can be prepared manually, or a couple of functions are available to automatically download the requested files.  
The functions will place the downloaded files in (a subdirectory of) the `darwinian_shift/reference_data` directory. 

For human GRCh38 or GRCh37 or mouse GRCm38, the required reference files can also be downloaded from release 0.0.1 of this repository.  
These need to be unzipped in the `darwinian_shift/reference_data` directory.

## Reference genome files

These fasta files need to be compressed using bgzip and indexed using samtools faidx.  
If downloading a `.fa.gz` file, you may need to unzip and recompress with bgzip before indexing:
```
$ gunzip assembly.fa.gz
$ bgzip assembly.fa
$ samtools faidx assembly.fa.gz
```
This compressing and indexing is done as part of the download functions described below.

## Exon files

The file of exon locations can be downloaded from Ensembl Biomart (or using one of the functions described below).  
The required columns are:  
- Gene stable ID
- Transcript stable ID
- Chromosome/scaffold name
- Strand
- CDS Length
- Exon rank in transcript
- Genomic coding start
- Genomic coding end
- Gene name

An example of the format:  
| Gene stable ID   | Transcript stable ID   |   Chromosome/scaffold name |   Strand |   CDS Length |   Exon rank in transcript |   Genomic coding start |   Genomic coding end | Gene name   |
|:-----------------|:-----------------------|---------------------------:|---------:|-------------:|--------------------------:|-----------------------:|---------------------:|:------------|
| ENSG00000130522  | ENST00000600972        |                         19 |       -1 |          500 |                         1 |               18391266 |             18391739 | JUND        |
| ENSG00000130522  | ENST00000600972        |                         19 |       -1 |          500 |                         2 |               18390829 |             18390854 | JUND        |
| ENSG00000130522  | ENST00000252818        |                         19 |       -1 |         1044 |                         1 |               18391251 |             18392294 | JUND        |
| ENSG00000130520  | ENST00000593829        |                         19 |       -1 |          420 |                         1 |               18433828 |             18433830 | LSM4        |
| ENSG00000130520  | ENST00000593829        |                         19 |       -1 |          420 |                         2 |               18426834 |             18426875 | LSM4        |


## Functions for downloading reference data

There are a couple of functions available to download reference files from the Ensembl FTP/Ensembl Biomart and store them in the `darwinian_shift/reference_data` directory   

These are set up to download GRCh37 or the latest version of a genome for a given species.   
Files can be downloaded manually for any other cases.   

To download the latest version of a genome and the accompanying exon locations, use the function `download_reference_data_from_latest_ensembl`.  
For example, this will download the reference data for mouse:
```python
from darwinian_shift import download_reference_data_from_latest_ensembl
download_reference_data_from_latest_ensembl('mus_musculus')
```

For the special case of human GRCh37, use the function `download_grch37_reference_data`. 
```python
from darwinian_shift import download_grch37_reference_data
download_grch37_reference_data()
```

# Specifying the reference files to use

Once the reference files are downloaded, you need to tell the DarwinianShift class which set of reference data to use.   
There are a few different ways of doing this.  

## Specify the source genome

This will look for the reference files in the `darwinian_shift/reference_data` directory.   

To run analysis using the mouse genome:
```python
d = DarwinianShift(
    data="tests/test_data/mouse_muts.tsv", 
    source_genome='mus_musculus'
)
```

You can also specify the Ensembl release to use, which can be useful if genomes from multiple releases are downloaded (the latest release will be used if not specified):
```python
d = DarwinianShift(
    data="tests/test_data/mouse_muts.tsv", 
    source_genome='mus_musculus',
    ensembl_release=99
)
```

The human GRCh37 reference is a special case that can be called like this:
```python 
d = DarwinianShift(
    data="tests/test_data/test_mutation_data.tsv", 
    source_genome='GRCh37'
)
```

## File paths
Alternatively, file paths for the reference data and the exon data can be given.  
This allows any fasta or exon file to be used.  
```python
d = DarwinianShift(
    data="tests/test_data/mouse_muts.tsv", 
    reference_fasta="darwinian_shift/reference_data/mus_musculus/ensembl-99/Mus_musculus.GRCm38.dna.primary_assembly.fa.gz",
    exon_file="darwinian_shift/reference_data/mus_musculus/ensembl-99/biomart_exons_mus_musculus.txt"
)
```

It is also possible to use `source_genome` with either `reference_fasta` or `exon_file`, for example to use the standard genome file together with a custom exon file. The `reference_fasta` or `exon_file` will take priority over the `source_genome` files. 