This example will guide you through a typical workflow, including preparation, loading and visualising the data, testing for significance of individual categories of mutations, and excluding selected mutations to reveal weaker or rarer selected mutation types. More detail on some of these steps, and on many options that are not explored here, can be found on the other [wiki](https://github.com/michaelhall28/darwinian_shift/wiki) pages. 

For this example we will look at the ligand-binding region of NOTCH1, looking at selection of destabilising mutations and mutations on the ligand-binding interface. 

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
import pandas as pd
mutation_data = pd.read_excel('248092_3_supp_6645104_q35h43.xlsx', sheet_name='Table S4', skiprows=4)
```

## 4. Lookup classes for scoring the mutations
The analysis works by assigning scores to each possible mutation in the gene/region analysed, and looking for significant differences between an expected distribution of scores under neutral selection and scores actually observed in the data set. We therefore have to define what these scores should be.

For this example, we will be scoring mutations based on:
- ∆∆G calculated using FoldX
- whether the mutation is on the ligand-binding interface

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

### Ligand-binding interface mutations
These mutations are just scored based on whether they occur on particular sets of residues. To prepare for these lookups, we just need to find the residues that are on the ligand-binding interface (based on [this paper](https://www.science.org/doi/10.1126/science.aaf9739)). 


# Running Analysis 

Having gone through the preparation steps above, we are now ready to analyse our protein. [Jupyter notebooks](https://jupyter.org) can be very useful for this kind of analysis, where we are exploring the patterns in the data.  

## Loading the mutation data and calculating the mutational spectrum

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
Running this code will load the mutations and calculate the mutational spectrum (see [this guide](https://github.com/michaelhall28/darwinian_shift/wiki/Mutational-spectra) for options defining the mutational spectrum). The mutational spectrum is used to calculate the expected distribution of scores under neutral selection - i.e. the null hypothesis of the statistical tests we will run.  

Tip! You can [save the spectrum to a file so you can reload it later](https://github.com/michaelhall28/darwinian_shift/wiki/Mutational-spectra#saving-and-loading-mutational-spectra). This will speed things up if you are going to re-analyse the same data set. 

## Visualising mutations across the gene or region of interest

This is not a necessary step, but it can be very helpful to have a quick look where the mutations are occurring. 

Let's look where the missense mutations are in NOTCH1 

```python
# First make a Section object, which is used to analyse a gene or region  
s = d.make_section(gene="NOTCH1")

# We can plot a sliding window of mutation density
s.plot_sliding_window()
```
![image](https://user-images.githubusercontent.com/22741246/197349766-19bc1d55-0179-48b6-9702-67a1c2591384.png)


The sliding window plot shows the observed location of mutations (blue) and also the distribution of mutations if they were spread only according to the mutational spectrum (orange).  

The biggest concentration of mutations is in the ligand binding region (we are going to focus particularly on EGF repeats 11 and 12, because there is an available structure for that region).  

Lets zoom in on the the mutations in that region and see which residues they are on:

```python
s.plot_lollipop(xlim=[412, 488])
```
![image](https://user-images.githubusercontent.com/22741246/197350280-72cc6740-3bed-473e-97d2-f1f984f04f16.png)

Have a look [here](https://github.com/michaelhall28/darwinian_shift/wiki/Plotting-results-from-a-single-analysis#plotting-mutation-locations) for some more options for plotting the location of mutations in a region, and there are also functions to make it slightly easier to [plot the density of mutations in each domain of a gene](https://github.com/michaelhall28/darwinian_shift/wiki/Plotting-UniProt-domains).
  

Now we have looked at our data a bit and decided to focus of EGF11 and EGF12 in the ligand binding region, we will start the process of statistically testing for selection of different mutational effects. 

## Define your first lookup

We will start with the FoldX lookup. Testing for selection of destabilising mutations is often a good place to start - especially for genes/proteins which may be under selection for loss of function mutations. 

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

Here we will just be analysing the ligand-binding region of NOTCH1 (EGF repeats 11 and 12). We can use a dictionary to define this region. To run the FoldX analysis, we need to define the PDB file and the chain that we will be analysing. We also specify the start and end residue so that only that part of the structure is included in the analysis. 

```python
notch1_lbr = {
    'gene': 'NOTCH1',
    'pdb_id': '2vj3', 
    'pdb_chain': 'A',
    'start': 412,
    'end': 488
}
```

[This guide](https://github.com/michaelhall28/darwinian_shift/wiki/More-running-options#setting-options-for-an-individual-analysis) describes more options for this step. 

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
>  'num_mutations': 905,
>  'observed_median': 1.96125,
>  'observed_mean': 3.567908390607735,
>  'expected_median_glob_k3': 0.72928,
>  'median_shift_glob_k3': 1.23197,
>  'expected_mean_glob_k3': 1.6596849584588906,
>  'mean_shift_glob_k3': 1.9082234321488445,
>  'CDF_MC_glob_k3_num_smaller_or_equal': 10001,
>  'CDF_MC_glob_k3_num_larger_or_equal': 1,
>  'CDF_MC_glob_k3_pvalue': 0.00019998000199980003,
>  'CDF_MC_glob_k3_cdf_mean': 0.647772821958449}
> ```

The statistical test run by default is called `CDF_MC_glob_k3` (a Monte Carlo test based on the cumulative distribution function scores using a global trinucleotide spectrum). See [this guide](https://github.com/michaelhall28/darwinian_shift/wiki/Statistics) for the options for statistical testing. The results here show that there is a significant difference (p<0.0002) between the expected neutral distribution of ∆∆G values (expected median=0.73) and the observed distribution (observed median=1.96). The observed ∆∆G values are larger than expected, suggesting positive selection of destabilising mutations. 

There are a [variety of plots](https://github.com/michaelhall28/darwinian_shift/wiki/Plotting-results-from-a-single-analysis) available to help visualise the data. The scatter plots shows the scores (here ∆∆G) for each mutation, with frequently occuring mutations appearing as larger markers:

```python
s.plot_scatter(plot_scale='symlog', show_legend=False)
```
![image](https://user-images.githubusercontent.com/22741246/197402377-66e4ac78-7d4b-4754-b92e-248a97ee1149.png)


The boxplot, violinplot and cdf plot compare the observed distribution of values to the expected distribution:

```python
s.plot_boxplot(plot_scale='symlog')
```
![image](https://user-images.githubusercontent.com/22741246/197402418-bfbabd1a-4fc6-4cf2-883e-ad9ff67f74df.png)

## Testing your next mutation category

The above results for FoldX suggest that there is positive selection of missense mutations that destabilise the ligand-binding region of NOTCH1. But there might be other mutational effects that are positively selected, so we keep investigating.  


We will test next if missense mutations on the interface with the NOTCH1 ligand are selected for.

We go through the same process as above:
1. Define the lookup
2. Define the region to test (which will be the same as before)
3. Run the statistical test

 
Define the lookup:
```python
# This lookup determines whether mutations are on the NOTCH1-ligand interface. 
from darwinian_shift import SequenceDistanceLookup
interface_lookup = SequenceDistanceLookup(
    boolean=True,   # Just a boolean on/off interface. 
    target_key='interface_residues',   # Use this entry in the region dict below to define the target residues
    position_type='residue',   # Use the residue number (as opposed to cdspos or chromosomal position)
)
```

Define the region to test. We add any information needed for the lookup - here the 'interface_residues'.

```python
notch1_lbr['interface_residues'] = [  # defined in Luca et al 2017
    413, 415, 418, 420, 421, 422, 423, 424, 425, 
    435, 436, 444, 447, 448, 450, 451, 452, 454, 
    466, 467, 468, 469, 470, 471, 475, 477, 478, 
    479, 480
] 
```

Run the statistical test. In this case, the scores are boolean, either 1 or 0, so we can use a binomial test to see if the proportion of mutations on the interface is significantly different than we would expect under the neutral-selection null hypothesis. See [here](https://github.com/michaelhall28/darwinian_shift/wiki/Statistics) for a discussion of the statistical tests available and when they are appropriate to use. 
```
# Run the statistical test
from darwinian_shift import BinomTest
s = d.run_section(
    notch1_lbr, 
    lookup=interface_lookup, 
    statistics=BinomTest()   # Here we specify the statistical test to use
)

# And look at the results
# This is an alternative to s.get_results_dictionary that just returns the p-values of any tests
print(s.get_pvalues())
# We can show the expected and observed number of mutations on the interface
s.plot_binomial(show_legend=False)
```
>`{'binom_glob_k3_pvalue': 0.12040433821002662}`

![image](https://user-images.githubusercontent.com/22741246/197347115-a037915f-c74d-489a-87f6-7aa69ca71cb8.png)

Here we see that there is not a significant enrichment of mutations on the interface compared to the rest of the ligand-binding region. However, it is not so simple...


## Interpreting the test results
We must remember that this test is for *relative selection*. A non-significant result should not immediately be interpreted as evidence for neutral selection. 

There is not a significant enrichment of mutations on the interface *compared to the rest of the tested region*, but we know from the FoldX analysis above that the region also contains destabilising mutations that appear to be under strong positive selection. 

To further investigate selection on the interface mutations further, we can exclude the positively selected mutations from the FoldX analysis, and refine our question to ask:

*Are mutations on the ligand-binding interface under stronger selection than **non-destabilising** mutations in the region?*

## Excluding one subset of mutations to test selection in another subset 

```python
from darwinian_shift import MutationExclusionLookup

# Define a lookup to test the interface while excluding destabilising mutations. 
interface_lookup_excl_foldx = MutationExclusionLookup(
    lookup=interface_lookup,   # Use the interface lookup from earlier for the test
    exclusion_lookup=fold,   
    exclusion_threshold=2,  #  Exclude mutations with ∆∆G higher than 2kcal/mol.
    exclusion_direction=1   # Exclude mutations with a score above the exclusion_threhold from the exclusion_lookup.
)

# We now run the test again, with this lookup
s = d.run_section(
    notch1_lbr, 
    lookup=interface_lookup_excl_foldx,   # Change the lookup
    statistics=BinomTest() 
)

# Look at the new results
print(s.get_pvalues())
s.plot_binomial(show_legend=False)
```
> `{'binom_glob_k3_pvalue': 3.928060312616175e-09}`

![image](https://user-images.githubusercontent.com/22741246/197348204-7b0e756a-4fe9-41ea-81fe-7af13fea7954.png)

We can see that there is a highly significant enrichment of mutations on the ligand-binding interface *compared to the non-destabilising mutations in the region*. This suggests that mutations on the interface are under positive selection (just not significantly stronger selection than the destabilising mutations). 

Notice that the number of mutations has decreased from the last test. This is because the destabilising mutations have been removed.  

You can test or exclude mutations based on multiple criteria by [combining lookups](https://github.com/michaelhall28/darwinian_shift/wiki/Lookup-Classes#combining-lookups). For example, if we were to continue now and test selection of another mutation category, we could test for selection compared to *non-destabilising and non-interface* mutations in the region. 

# Further reading

This has gone through the basic workflow, but there is more you can do with this package.  

[More plots](https://github.com/michaelhall28/darwinian_shift/wiki/Plotting-results-from-a-single-analysis)

[Even more plots, this time visualising two or more scores](https://github.com/michaelhall28/darwinian_shift/wiki/Plotting-two-scores)

[Running the same analysis over multiple genes or regions](https://github.com/michaelhall28/darwinian_shift/wiki/Analysing-multiple-genes)

[Use different statistical tests](https://github.com/michaelhall28/darwinian_shift/wiki/Statistics)

You don't just have to test destabilising mutations and mutations on a protein interface, there are [other metrics ready to use](https://github.com/michaelhall28/darwinian_shift/tree/master/darwinian_shift/lookup_classes) and [you can add your own](https://github.com/michaelhall28/darwinian_shift/wiki/Lookup-Classes).














 