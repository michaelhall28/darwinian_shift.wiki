This example will guide you through a typical workflow, including loading the data, testing for significance of individual categories of mutations, excluding selected mutations to reveal weaker or rarer selected mutation types, and plotting results. More detail on some of these steps can be found on the other [wiki](https://github.com/michaelhall28/darwinian_shift/wiki) pages. 

For this example we will look at the ligand-binding region of NOTCH1, looking at selection of destabilising mutations, mutations on the ligand-binding interface, and mutations affecting calcium-binding residues. 

# Preparation
Before running analysis, you will need to:
1. [install the code in this repository](https://github.com/michaelhall28/darwinian_shift/wiki#installation)
2. [download the required reference data for your organism](https://github.com/michaelhall28/darwinian_shift/wiki/Reference-data)
3. [have your mutation data ready in the correct format](https://github.com/michaelhall28/darwinian_shift/wiki/Mutation-data)
4. [have any data/code ready to score and categorise the mutations](https://github.com/michaelhall28/darwinian_shift/wiki/Lookup-Classes)

## 1. Installing this package
Follow the guide [here](https://github.com/michaelhall28/darwinian_shift/wiki#installation).

## 2. Download reference data

For this example, we will be using human data analysed using GRCh37. So we can download the reference genome and a file of the exon locations using this code in Python.  

```python
from darwinian_shift import download_grch37_reference_data
download_grch37_reference_data()
```

Then you need to prepare the mutation data to be analysed, and any data/code that will used to score or categorise the mutations.  

## 3. Mutation data

This can be provided as a tab-separated spreadsheet, a VCF (or `vcf.gz`) file, or a [pandas](https://pandas.pydata.org) dataframe. See [this guide](https://github.com/michaelhall28/darwinian_shift/wiki/Mutation-data) for the required format.  

For this example, we will use data from [an analysis of normal human skin](). To download the dataset, go to this [link](https://aacrjournals.org/cancerdiscovery/article/11/2/340/3261/Selection-of-Oncogenic-Mutant-Clones-in-Normal#supplementary-data) and download the Supplementary data file for tables S3-S8. This will download a file called `248092_3_supp_6645104_q35h43.xlsx`, and we will be using the data in Table S4

In python, we can load the mutation data into a Pandas dataframe:
```python
mutation_data = pd.read_excel('248092_3_supp_6645104_q35h43.xlsx', sheet_name='Table S4', skiprows=4)
```

## 4. Lookup classes for scoring the mutations
The analysis works by assigning scores to each possible mutation in the gene/region analysed, and looking for significant differences between an expected distribution of scores and the observed score. We therefore have to define what these scores should be.  

For this example, we will be scoring mutations based on:
- ∆∆G calculated using FoldX
- whether the mutation is on the ligand-binding interface
- whether the mutation is on a calcium-binding residue

These scores can be calculated using Lookup Classes included in this repository. Other lookup classes are available [here](https://github.com/michaelhall28/darwinian_shift/tree/master/darwinian_shift/lookup_classes), and you can also [write your own](https://github.com/michaelhall28/darwinian_shift/wiki/Lookup-Classes).

### FoldX ∆∆G

