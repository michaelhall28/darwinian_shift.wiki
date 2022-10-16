This example will guide you through a typical workflow, including preparation, loading the data, testing for significance of individual categories of mutations, excluding selected mutations to reveal weaker or rarer selected mutation types, and plotting results. More detail on some of these steps, and on many options that are not explored here, can be found on the other [wiki](https://github.com/michaelhall28/darwinian_shift/wiki) pages. 

For this example we will look at the ligand-binding region of NOTCH1, looking at selection of destabilising mutations, mutations on the ligand-binding interface, and mutations affecting calcium-binding residues. 

# Preparation
Before running analysis, you will need to:
1. install the code in this repository
2. download the required reference data for your organism
3. have your mutation data ready in the correct format
4. have any data/code ready to score and categorise the mutations

## 1. Installing this package
Follow the guide [here](https://github.com/michaelhall28/darwinian_shift/wiki#installation).

## 2. Download reference data

For this example, we will be using human data analysed using GRCh37. So we can download the reference genome and a file of the exon locations using this code in Python.  

```python
from darwinian_shift import download_grch37_reference_data
download_grch37_reference_data()
```

For other reference genomes, or to create your own custom set of "exon" regions to analyse, see the guide [here](https://github.com/michaelhall28/darwinian_shift/wiki/Reference-data).

## 3. Mutation data

This can be provided as a tab-separated spreadsheet, a VCF (or `vcf.gz`) file, or a [pandas](https://pandas.pydata.org) dataframe. See [this guide](https://github.com/michaelhall28/darwinian_shift/wiki/Mutation-data) for the required format.  

For this example, we will use data from [an analysis of normal human skin](). To download the dataset, go to this [link](https://aacrjournals.org/cancerdiscovery/article/11/2/340/3261/Selection-of-Oncogenic-Mutant-Clones-in-Normal#supplementary-data) and download the Supplementary data file for tables S3-S8. This will download a file called `248092_3_supp_6645104_q35h43.xlsx`, and we will be using the data in Table S4

In python, we can load the mutation data into a dataframe ready to be analysed:
```python
mutation_data = pd.read_excel('248092_3_supp_6645104_q35h43.xlsx', sheet_name='Table S4', skiprows=4)
```

## 4. Lookup classes for scoring the mutations
The analysis works by assigning scores to each possible mutation in the gene/region analysed, and looking for significant differences between an expected distribution of scores and the observed score. We therefore have to define what these scores should be.

For this example, we will be scoring mutations based on:
- ∆∆G calculated using FoldX
- whether the mutation is on the ligand-binding interface
- whether the mutation is on a calcium-binding residue

These scores can be calculated or read using Lookup Classes included in this repository. Other ready-to-use lookup classes are available [here](https://github.com/michaelhall28/darwinian_shift/tree/master/darwinian_shift/lookup_classes), and you can also [write your own](https://github.com/michaelhall28/darwinian_shift/wiki/Lookup-Classes).


### FoldX ∆∆G
To use this Lookup, first run [FoldX](https://foldxsuite.crg.eu) to calculate the ∆∆G for all protein chains of interest. The results should be stored in the following folder structure:
```
─── foldx_results_directory
        │
        ├── ABC1    # PDB file ID used as the folder name
        │   │
        │   ├── chainA    # Subfolder for each chain of interest containing the FoldX results.
        │   │   ├── PS_f0_scanning_output.txt
        │   │   ├── PS_f1_scanning_output.txt
        │   │   ...
        │   │
        │   └── chainB
        │       ├── PS_f0_scanning_output.txt
        │       ...
        │
        └── XY2Z
            └── chainD
                ├── PS_f0_scanning_output.txt
                ...
```

### Ligand-binding and calcium-binding mutations
These mutations are just scored based on whether they occur on particular sets of residues. To prepare for these lookups, we just need to find the residues that are on the ligand-binding interface (based on [this paper](https://www.science.org/doi/10.1126/science.aaf9739)) and on calcium-binding residues (based on [MetalPDB](https://metalpdb.cerm.unifi.it)). 


# Running Analysis 

Having gone through the preparation steps above, we are now ready to analyse our protein. [Jupyter notebooks](https://jupyter.org) can be very useful for this kind of analysis, where we are exploring the patterns in the data.  

## Step 1: Loading the mutation data and calculating the mutational spectrum

We start by loading the mutation data into a `DarwinianShift` class. This is also an opportunity to set various parameters defining how to analyse the data. See [this guide](https://github.com/michaelhall28/darwinian_shift/wiki/Mutation-data) for alternative mutation data formats, [this guide](https://github.com/michaelhall28/darwinian_shift/wiki/Reference-data) for alternative methods to specifying reference data, and [this guide](https://github.com/michaelhall28/darwinian_shift/wiki/More-running-options) for a more comprehensive description of the options for the analysis.  

```python
from darwinian_shift import DarwinianShift

d = DarwinianShift(
    # We load the mutation data via pandas
    data = pd.read_excel('248092_3_supp_6645104_q35h43.xlsx', sheet_name='Table S4', skiprows=4),

    # This points the class towards the reference genome and exon data we downloaded earlier 
    source_genome='GRCh37',

    # Here we will only analyse missense mutations. 
    # (this will not exclude other single nucleotide mutations from the spectrum calculation)
    included_mutation_types='missense'
)

