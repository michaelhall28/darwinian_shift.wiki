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
import pandas as pd

d = DarwinianShift(
    # We load the mutation data via pandas
    data = pd.read_excel('248092_3_supp_6645104_q35h43.xlsx', sheet_name='Table S4', skiprows=4),

    # This points the class towards the reference genome and exon data we downloaded earlier 
    source_genome='GRCh37',

    # Here we will only analyse missense mutations. 
    # (this will not exclude other single nucleotide mutations from the spectrum calculation)
    included_mutation_types='missense'
)
```
Running this code will load the mutations and calculate the mutation spectrum (see [this guide](https://github.com/michaelhall28/darwinian_shift/wiki/Mutational-spectra) for options defining the mutational spectrum).  

Tip!: You can [save the spectrum to a file so you can reload it later](https://github.com/michaelhall28/darwinian_shift/wiki/Mutational-spectra#saving-and-loading-mutational-spectra). This will speed things up if you are going to re-analyse the same data set. 

## Step 2: Define your first lookup

We will start with the FoldX lookup. Testing for selection of destabilising mutations is a good place to start - especially for genes/proteins which may be under selection for loss of function mutations. 

```python
# Define the FoldX lookup
from darwinian_shift import FoldXLookup
fold = FoldXLookup(
    foldx_results_directory="FoldX_results",  # Point this at the directory of FoldX results we calculated earlier

    # SIFTS is used to align the residues in PDB files with the protein sequence.
    # We will download the SIFTS files in the current directory
    sifts_directory='.',
    download_sifts=True   
)
```

## Define the region to test

Here we will just be analysing the ligand-binding region of NOTCH1 (EGF repeats 11 and 12). We can use a dictionary to define this region. To run the FoldX analysis, we also need to define the PDB file and the chain that we will be analysing. 

```python
notch1_lbr = {
    'gene': 'NOTCH1',
    'pdb_id': '2vj3', 
    'pdb_chain': 'A'
}
```

For a more comprehensive guide for this step, see [this guide](https://github.com/michaelhall28/darwinian_shift/wiki/More-running-options#setting-options-for-an-individual-analysis).

## Run the analysis on the region

We can now use the dictionary we just defined above, and the FoldX lookup we created earlier to statistically test the region. This is testing whether the ∆∆G values of the observed mutations are significantly higher or lower then would be expected under neutral selection. 

```python
s = d.run_section(notch1_lbr, lookup=fold)
```

For a alternative methods for running analysis of a single gene, transcript or transcript section, see [this guide](https://github.com/michaelhall28/darwinian_shift/wiki/More-running-options#setting-options-for-an-individual-analysis).

## Look at the results

You can see a summary of the results:
```python
s.get_results_dictionary()
```
> ```
> {'gene': 'NOTCH1',
>  'transcript_id': 'ENST00000277541',
>  'chrom': '9',
>  'section_id': '2vj3:A',
>  'num_mutations': 926,
>  'observed_median': 1.945055,
>  'observed_mean': 3.5131318255939528,
>  'expected_median_glob_k3': 0.724244,
>  'median_shift_glob_k3': 1.2208109999999999,
>  'expected_mean_glob_k3': 1.7760949600759328,
>  'mean_shift_glob_k3': 1.73703686551802,
>  'CDF_MC_glob_k3_num_smaller_or_equal': 10001,
>  'CDF_MC_glob_k3_num_larger_or_equal': 1,
>  'CDF_MC_glob_k3_pvalue': 0.00019998000199980003,
>  'CDF_MC_glob_k3_cdf_mean': 0.647549546421372}
> ```

The statistical test run by default is called `CDF_MC_glob_k3` (a Monte Carlo test based on the cumulative distribution function scores using a global trinucleotide spectrum). See [this guide](https://github.com/michaelhall28/darwinian_shift/wiki/Statistics) for the options for statistical testing. The results here show that there is a significant difference (p<0.0002) between the expected neutral distribution of ∆∆G values (expected median=0.72) and the observed distribution (observed median=1.95). The observed ∆∆G values are larger than expected, suggesting positive selection of destabilising mutations. 

There are a [variety of plots](https://github.com/michaelhall28/darwinian_shift/wiki/Plotting-results-from-a-single-analysis) available to help visualise the data. For example, the boxplot, violinplot or cdf plot compare the observed distribution of values to the expected distribution:

```python
s.plot_boxplot(plot_scale='symlog')
```
![image](https://user-images.githubusercontent.com/22741246/196043310-090649d3-c7d0-4d33-b5a7-51b670172666.png)

