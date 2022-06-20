This is a quick guide to running analysis on a gene.  
Subsequent tutorials go into more detail about many of the options available.   

To run, you need as a minimum:
- an input file with data
- a bgzipped genome fasta file with index
- a file containing exon locations
- a function or class to score the mutations

The genome files and exon data can be downloaded from Ensembl, obtained from release 0.0.1 of this repository or using one of the helper functions (see [Reference data](https://github.com/michaelhall28/darwinian_shift/wiki/Reference-data)). 

## Setup

First, the required classes need to be imported.  
DarwinianShift is the core class needed for all analyses.  
BigwigLookup is the class we will use to score the mutations for this example.   

```python
from darwinian_shift import DarwinianShift, BigwigLookup
```

Now define a lookup to use. This gives a score to each mutation.  
The statistical tests will look for a difference between the null (model of neutral selection) and observed distributions of these scores.  
Here the scores come from a bigwig file of Phylop conservation scores
```python
bw = BigwigLookup("tests/lookup_tests/phylop_bw_section.bw")
```

Set up the project. This loads the mutation data and calculates the mutational spectrum.  
```python
d = DarwinianShift(
    # For the mutation data input, you can use a path to a TSV or VCF file of mutations, or pass a pandas dataframe of the mutations
    data="tests/test_data/test_mutation_data.tsv", 
   
    # This specifies the genome used.
    source_genome='GRCh37',  
    
    # This is the class the scores the mutations which we defined above.  
    lookup=bw
)
```

## Running analysis on a gene

Run for a gene. This applies the scores to each mutation and runs the statistical tests.   
The output is a Section object that stores the mutations and statistical results, and has various plot functions. 
```python
notch3 = d.run_gene('NOTCH3')
```

The mutations in the data which are in this gene/region can be seen in the observed_mutations dataframe. 
```python
notch3.observed_mutations[['chr', 'pos', 'ref', 'mut', 'aachange', 'score']].head()
```
>|    |   chr |      pos | ref   | mut   | aachange   |   score |
>|---:|------:|---------:|:------|:------|:-----------|--------:|
>|  0 |    19 | 15302358 | C     | T     | G305S      |   7.76  |
>|  1 |    19 | 15296298 | C     | A     | G715V      |   6.697 |
>|  2 |    19 | 15296398 | G     | T     | L682I      |   1.209 |
>|  3 |    19 | 15288563 | G     | C     | C1392W     |   1.555 |
>|  4 |    19 | 15299825 | G     | A     | G451G      |   0.208 |

And the null_mutations dataframe contains all possible mutations in the region. 
This is used to generate the null model for the statistical tests
```
notch3.null_mutations[['pos', 'ref', 'mut', 'aachange', 'score']].head()
```
>|    |      pos | ref   | mut   | aachange   |   score |
>|---:|---------:|:------|:------|:-----------|--------:|
>|  0 | 15311716 | T     | G     | M1L        |   1.712 |
>|  1 | 15311716 | T     | C     | M1V        |   1.712 |
>|  2 | 15311716 | T     | A     | M1L        |   1.712 |
>|  3 | 15311715 | A     | T     | M1K        |   1.397 |
>|  4 | 15311715 | A     | G     | M1T        |   1.397 |

# Results 

Get the p-values from any statistical tests using this function
```
notch3.get_pvalues()
```
> `{'CDF_MC_glob_k3_pvalue': 0.00019998000199980003}`

You can also get a dictionary containing more details of the statistics.  
In this case, the conservation scores of the observed mutations are higher than the null (observed mean=4.6 vs null mean=2.6)
and this difference is statistically significant (p<0.0002)
```
notch3.get_results_dictionary()
```
> `{'gene': 'NOTCH3',`  
>  `'transcript_id': 'ENST00000263388',`  
>  `'chrom': '19',`  
>  `'section_id': 'ENST00000263388',`  
>  `'num_mutations': 294,`  
>  `'observed_median': 5.512500047683716,`  
>  `'observed_mean': 4.612350358798796,`  
>  `'expected_median_glob_k3': 1.805999994277954,`  
>  `'median_shift_glob_k3': 3.7065000534057617,`  
>  `'expected_mean_glob_k3': 2.6408225760543673,`  
>  `'mean_shift_glob_k3': 1.9715277827444289,`  
>  `'CDF_MC_glob_k3_num_smaller_or_equal': 10001,`  
>  `'CDF_MC_glob_k3_num_larger_or_equal': 1,`  
>  `'CDF_MC_glob_k3_pvalue': 0.00019998000199980003,`  
>  `'CDF_MC_glob_k3_cdf_mean': 0.660720474107507}`

Each statistical result will contain the observed mean and median score, along with the expected mean and median based on the null model of neutral evolution. The differences between the expected and observed values are also recorded as the mean and median shift. Multiple null models can be used that assume different constructions of the mutational spectra, so a suffix of the name of the mutational spectrum is added. Here the default mutational spectrum has the name 'glob_k3' - a trinucleotide (kmer of 3) spectrum calculated from all mutations in the dataset (a global spectrum).  

The results specific to the statistical test have a prefix of the test name followed by the mutational spectrum name. Here CDF_MC is the test name. 


***

[Previous](https://github.com/michaelhall28/darwinian_shift/wiki) | [Next](https://github.com/michaelhall28/darwinian_shift/wiki/Mutation-data)