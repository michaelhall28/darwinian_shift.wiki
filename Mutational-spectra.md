The null hypothesis of all of the statistical tests assumes that the mutations appear in proportion to their expected mutation rates, with no positive or negative selection influencing the mutant clone survival.  

The expected mutation rates are based on a mutational spectrum, which defines the relatively likelihood of each mutation occurring compared to the other potential mutations in the gene. Following the methods of driver gene discovery tools like dndscv and Oncodrive, we assume that the mutation rates depend on the nucleotide change and the nucleotide context.  

The default option is a trinucleotide spectrum, where the mutation rate is determined by nucleotide triplets, e.g. AAA>ATA may have a different mutation rate to AAC>ATC even though they are both changes of an A to a T.  
This the default assumption in the driver discovery tools and is the basis for most mutational signature analysis.  

There are three options for defining the mutational spectrum:
- EvenMutationalSpectrum
  - Simplest option. By default, every nucleotide substitution has the same mutation rate.  
  - Set `even_aa=True` to give each amino acid substitution the same mutation rate.
- GlobalKmerSpectrum
  - The mutation rate depends on the nucleotide change and surrounding nucleotides. 
  - The mutation rates are calculated from all mutations in the dataset (or all mutations in the given `gene_list` or `transcript_list` if those are set). 
- TranscriptKmerSpectrum
  - The mutation rate depends on the nucleotide change and surrounding nucleotides. 
  - The mutational spectrum is assumed to be different for every transcript. Only the mutations in the same transcript are used to calculate that transcript's mutational spectrum.  


**TIP: If you are likely to repeatedly explore/analyse the same dataset, learning to save and reload the mutational spectra could save you a lot of time** 

# Setting options for the kmer spectra

For the `GlobalKmerSpectrum` and `TranscriptKmerSpectrum`, there are various options which mostly control how many categories the mutations are split into. For example, using `k=1` will mean no context bases are used to define the mutation categories and there will (depending on other options) be twelve different mutation rates (each of the 4 bases mutated to the three other bases). `k=3` leads to far more categories (196), with different mutation rates for AAA>ACA, AAC>ACC, AAG>ACG etc.  

There is also an option to combine mutation categories on opposite strands (so `k=1` would have 6 mutation rate categories instead of 12). And an option to deduplicate the mutations before calculating the spectrum - this can reduce the impact of positively selected recurrent hotpots on the spectrum. 

```python
from darwinian_shift import GlobalKmerSpectrum
GlobalKmerSpectrum?
```
> ```
> Init signature:
> GlobalKmerSpectrum(
>     deduplicate_spectrum=False,
>     k=3,
>     ignore_strand=False,
>     missing_value=0,
>     name=None,
>     run_init=True,
> )
> Docstring:     
> Kmer spectrum calculated from all exonic mutations in a dataset.
> For example, a trinucleotide spectrum.
> Init docstring:
> :param deduplicate_spectrum: Remove duplicate mutations (same position, reference and alternate base)
> before calculating the mutation rate.
> :param k: Size of kmer nucleotide context. Use 3 for trinucleotides.
> :param ignore_strand: If True, the equivalent mutations in the opposite strand will be combined into a single
> category. E.g. A>C will be the same as T>G.
> :param missing_value: Used to replace missing values (where no mutations of that type are observed).
> Useful to make non-zero in some cases.
> :param name: Name to give the spectrum. Will be added to some columns in the statistical results to
> differentiate the output from the different spectra used.
> :param run_init: This is set to false when using a file to input spectrum
> ```

# Setting the mutational spectra for a project

The spectra need to be defined when the project is setup. Multiple spectra can be used if you want to check the results are robust to different assumptions.  

```python
from darwinian_shift import DarwinianShift, EvenMutationalSpectrum, GlobalKmerSpectrum, TranscriptKmerSpectrum

d = DarwinianShift(
    data="tests/test_data/test_mutation_data.tsv",  
    source_genome='GRCh37', 

    spectra=GlobalKmerSpectrum()   # You can use a single spectrum
)


d = DarwinianShift(
    data="tests/test_data/test_mutation_data.tsv",  
    source_genome='GRCh37', 

    # Or you can use a list of spectra
    spectra=[GlobalKmerSpectrum(), TranscriptKmerSpectrum(k=1), EvenMutationalSpectrum()]
)
```

If you use multiple spectra, results for each will appear in the statistical results
```
from darwinian_shift import BigwigLookup

d = DarwinianShift(
    data="tests/test_data/test_mutation_data.tsv",  
    source_genome='GRCh37', 
    lookup=BigwigLookup("tests/lookup_tests/phylop_bw_section.bw"),

    spectra=[GlobalKmerSpectrum(), TranscriptKmerSpectrum(k=1), EvenMutationalSpectrum()]
)
n = d.run_gene('NOTCH3')
n.get_results_dictionary()
```
> ```
> {'gene': 'NOTCH3',
>  'transcript_id': 'ENST00000263388',
>  'chrom': '19',
>  'section_id': 'ENST00000263388',
>  'num_mutations': 294,
>  'observed_median': 5.512500047683716,
>  'observed_mean': 4.612350358798796,
>  'expected_median_glob_k3': 1.805999994277954,
>  'median_shift_glob_k3': 3.7065000534057617,
>  'expected_mean_glob_k3': 2.6408225760543673,
>  'mean_shift_glob_k3': 1.9715277827444289,
>  'CDF_MC_glob_k3_num_smaller_or_equal': 10001,
>  'CDF_MC_glob_k3_num_larger_or_equal': 1,
>  'CDF_MC_glob_k3_pvalue': 0.00019998000199980003,
>  'CDF_MC_glob_k3_cdf_mean': 0.660720474107507,
>  'expected_median_tran_k1': 1.7109999656677246,
>  'median_shift_tran_k1': 3.801500082015991,
>  'expected_mean_tran_k1': 2.5852795625223637,
>  'mean_shift_tran_k1': 2.0270707962764325,
>  'CDF_MC_tran_k1_num_smaller_or_equal': 10001,
>  'CDF_MC_tran_k1_num_larger_or_equal': 1,
>  'CDF_MC_tran_k1_pvalue': 0.00019998000199980003,
>  'CDF_MC_tran_k1_cdf_mean': 0.6679065179850509,
>  'expected_median_EvenMutationalSpectrum': 1.8140000104904175,
>  'median_shift_EvenMutationalSpectrum': 3.6985000371932983,
>  'expected_mean_EvenMutationalSpectrum': 2.672926645109011,
>  'mean_shift_EvenMutationalSpectrum': 1.9394237136897852,
>  'CDF_MC_EvenMutationalSpectrum_num_smaller_or_equal': 10001,
>  'CDF_MC_EvenMutationalSpectrum_num_larger_or_equal': 1,
>  'CDF_MC_EvenMutationalSpectrum_pvalue': 0.00019998000199980003,
>  'CDF_MC_EvenMutationalSpectrum_cdf_mean': 0.6562301636129608}
> ```

To distinguish the results from the tests using different spectra, the name of the spectrum is added to the dictionary key. This means that every spectrum used must have a different name. To keep the default names reasonably short, the k value is the only parameter included in the name. If using multiple spectra of the same type with the same k value, you will need to use the name parameter to distinguish them. 

```python
d = DarwinianShift(
    data="/Users/mh28/PycharmProjects/darwinian_shift/tests/test_data/test_mutation_data.tsv",  
    source_genome='GRCh37', 

    spectra=[GlobalKmerSpectrum(k=1), GlobalKmerSpectrum(k=1, ignore_strand=True, name='glob_k1_no_strand')]
)
``` 

# Setting the mutational spectra for a single analysis 

It might be that you want to run an analysis with only a subset of the spectra. 

```python
# Setup a project with three spectra
d = DarwinianShift(
    data="tests/test_data/test_mutation_data.tsv",  
    source_genome='GRCh37', 
    lookup=BigwigLookup("tests/lookup_tests/phylop_bw_section.bw"),

    spectra=[GlobalKmerSpectrum(), TranscriptKmerSpectrum(k=1), EvenMutationalSpectrum()]
)

# Run an analysis using only the global and the even spectra
n = d.run_gene(
    'NOTCH3', 
    # Define the spectra to use. The objects with the spectrum already calculated are stored in d.spectra
    spectra=[d.spectra[0], d.spectra[2]]  
)
n.get_pvalues()
```
> ```
> {'CDF_MC_glob_k3_pvalue': 0.00019998000199980003,
>  'CDF_MC_EvenMutationalSpectrum_pvalue': 0.00019998000199980003}
> ```


# Saving and loading mutational spectra

For large datasets, calculating the mutational spectra can take a while.   
Once calculated, they can be stored and reloaded without having to recalculate them from the data.  

```python
# Calculate the spectrum for this dataset. 
d = DarwinianShift(
    data="tests/test_data/test_mutation_data.tsv",  
    source_genome='GRCh37', 
    spectra=GlobalKmerSpectrum()
)
# The spectrum is stored in a list in the spectra attribute of the DarwinianShift object. 
# Use the write_to_file function to output the spectrum counts. 
d.spectra[0].write_to_file('global_spectrum_test_data.txt')
```

The project can be loaded again, but the spectrum can be read from the file instead of read from the data.
```python
d = DarwinianShift(
    data="tests/test_data/test_mutation_data.tsv",  
    source_genome='GRCh37',

    # Pass a file path instead of the spectrum class 
    spectra='global_spectrum_test_data.txt'
)
```

The type of spectrum (`GlobalKmerSpectrum` or `TranscriptKmerSpectrum`) and the various spectrum parameters are included in the file, so the correct type of spectrum is loaded.   


# Choosing the mutational spectrum to use

We have used a trinucleotide spectrum as the default option because it has been used before for a similar purpose. However, it is highly unlikely to capture all of the variation in the background mutation rate of all single nucleotide substitutions.   

For strong selection, the choice of spectrum may not make much difference to the statistical results. 

See the supplementary text of [this preprint](https://doi.org/10.1101/2020.03.31.018325) for a longer discussion. 


***
[Previous](https://github.com/michaelhall28/darwinian_shift/wiki/Statistics) | [Next](https://github.com/michaelhall28/darwinian_shift/wiki/Exploring-UniProt-data)