[PDBe-KB](https://www.ebi.ac.uk/pdbe/pdbe-kb/) collates structural and functional data on proteins. 

This darwinian_shift repository contains a function (`pdbe_kb_exploration`) for quickly exploring the data available for a protein and looking for enrichment or depletion of mutations with certain annotations. There is also a lookup class (`PDBeKBLookup`) for more detailed and more statistically rigorous analysis. **These are a bit experimental and have not been extensively tested. There is no guarantee they will work as you intend.** For example, the annotations on PDBe-KB are based on PDB structures - you will need to make sure the correct residues are included/excluded for your test and may want to exclude results from certain structures. Some annotations may not make sense when converted to boolean scores. Many scores also come with confidence score that you may want to consider. It is probably better to find the particular metric you want to test with on the PDBe-KB website, obtain the data you need and use a lookup class specific for that case.  

However, the functions (and this guide) are left in case `pdbe_kb_exploration` is useful as a quick exploration of the data available or it could be adapted into something better. 

There are two types of data - those with a score for every residue (e.g. surface accessible surface area) and those which list labelled residues (e.g. residues that directly interact with a ligand).  
Those with scores may have multiple values (calculated from different PDB structures of the protein). 
You need to specify the type of data and how to combine multiple values when available.  


## The PDBeKBLookup class

```python
from darwinian_shift import DarwinianShift, PDBeKBLookup, pdbe_kb_exploration

# Load the data. Use the PDBeKBLookup class as the lookup.  
d = DarwinianShift(
    data="tests/test_data/test_mutation_data.tsv",  
    source_genome='GRCh37',
    lookup=PDBeKBLookup()
)

# Test for enrichment of mutations around calcium ions
n = d.run_gene(
    'NOTCH3', 
    pdbekb_kwargs={
        'uniprot_subsection': 'ligand_sites', 
        'data_names': 'CALCIUM ION'
    }, 
    statistics=BinomTest()
)

n.get_results_dictionary()
```
> ```
> {'gene': 'NOTCH3',
>  'transcript_id': 'ENST00000263388',
>  'chrom': '19',
>  'section_id': 'ENST00000263388',
>  'num_mutations': 294,
>  'observed_median': 0.0,
>  'observed_mean': 0.04421768707482993,
>  'expected_median_glob_k3': 0.0,
>  'median_shift_glob_k3': 0.0,
>  'expected_mean_glob_k3': 0.014147920511219112,
>  'mean_shift_glob_k3': 0.030069766563610822,
>  'binom_glob_k3_pvalue': 0.0003471874846872887,
>  'binom_glob_k3_expected_proportion': 0.014147920511219112,
>  'binom_glob_k3_observed_proportion': 0.04421768707482993,
>  'binom_glob_k3_expected_count': 4.159488630298418,
>  'binom_glob_k3_observed_count': 13,
>  'binom_glob_k3_threshold': 0.5,
>  'binom_glob_k3_expected_CI_high': 9.0,
>  'binom_glob_k3_expected_CI_low': 1.0,
>  'binom_glob_k3_observed_CI_low': 7.0,
>  'binom_glob_k3_observed_CI_high': 20.0}
> ```

You can also use the data_accession instead of the data_name. This can often be much shorter e.g. "NAG" instead of "2-acetamido-2-deoxy-beta-D-glucopyranose". 


```python
# Run the calcium ion analysis using the data_accession instead
n = d.run_gene(
    'NOTCH3', 
    pdbekb_kwargs={
        'uniprot_subsection': 'ligand_sites', 
        'data_accessions': 'CA'
    }, 
    statistics=BinomTest()
)
n.get_results_dictionary()
```
> ```
> {'gene': 'NOTCH3',
>  'transcript_id': 'ENST00000263388',
>  'chrom': '19',
>  'section_id': 'ENST00000263388',
>  'num_mutations': 294,
>  'observed_median': 0.0,
>  'observed_mean': 0.04421768707482993,
>  'expected_median_glob_k3': 0.0,
>  'median_shift_glob_k3': 0.0,
>  'expected_mean_glob_k3': 0.014147920511219112,
>  'mean_shift_glob_k3': 0.030069766563610822,
>  'binom_glob_k3_pvalue': 0.0003471874846872887,
>  'binom_glob_k3_expected_proportion': 0.014147920511219112,
>  'binom_glob_k3_observed_proportion': 0.04421768707482993,
>  'binom_glob_k3_expected_count': 4.159488630298418,
>  'binom_glob_k3_observed_count': 13,
>  'binom_glob_k3_threshold': 0.5,
>  'binom_glob_k3_expected_CI_high': 9.0,
>  'binom_glob_k3_expected_CI_low': 1.0,
>  'binom_glob_k3_observed_CI_low': 7.0,
>  'binom_glob_k3_observed_CI_high': 20.0}
> ```

Note that the `uniprot_subsection` has to be defined in the `pdbekb_kwargs` dictionary. 
The options are 'annotations', 'ligand_sites' or 'interface_residues' (this may be out of date). These define the file to download - you must use the correct subsection for the score you want to use.  

Now we will look at a metric from the annotations subsection, this one has a score for each residue. 
In these cases, there may be multiple scores for each residue that come from different structures. You need to define the method to combine those scores (it can be 'mean', 'median', 'min', 'max' or a function that could be applied to a list of values).

```python
n = d.run_gene(
    'NOTCH3', 
    pdbekb_kwargs={
        'uniprot_subsection': 'annotations',   # Look in the annotations file
        'data_accessions': 'Hydrophilic SASA',   # For this score
        'score_method': 'mean'   # And combine multiple scores for the same residue by taking the mean
    }
)

n.get_results_dictionary()
```
> ```
> {'gene': 'NOTCH3',
>  'transcript_id': 'ENST00000263388',
>  'chrom': '19',
>  'section_id': 'ENST00000263388',
>  'num_mutations': 67,
>  'observed_median': 11.6029,
>  'observed_mean': 15.839326368159208,
>  'expected_median_glob_k3': 21.4297,
>  'median_shift_glob_k3': -9.8268,
>  'expected_mean_glob_k3': 31.734008192876924,
>  'mean_shift_glob_k3': -15.894681824717717,
>  'CDF_MC_glob_k3_num_smaller_or_equal': 1,
>  'CDF_MC_glob_k3_num_larger_or_equal': 10001,
>  'CDF_MC_glob_k3_pvalue': 0.00019998000199980003,
>  'CDF_MC_glob_k3_cdf_mean': 0.2931985040664525}
>  ```


## Quick exploration of PDBe-KB annotations

The function `pdbe_kb_exploration` essentially runs tests for a gene against all of the PDBe-KB data it finds and then multiple test corrects the p-values.   
It uses the `annotation_default_score_methods` of the `PDBeKBLookup` class to define the cases that have scores - these may not be correct in all cases. These can be overwritten using the `score_methods` argument. 

As an example, we will analyse the test mutations of _NOTCH3_.  

```python
from darwinian_shift import pdbe_kb_exploration

# Pass the DarwinianShift object we made earlier to the pdbe_kb_exploration function
# The DarwinianShift object must have a PDBeKBLookup as its lookup
res = pdbe_kb_exploration(d, gene='NOTCH3')

# res is a dataframe with the statistical results
res[['accession', 'expected_count', 'observed_count', 'cdf_mean', 'qvalue']].sort_values('qvalue')
```
>  ```
> | accession            |   expected_count |   observed_count |   cdf_mean |      qvalue |
> |:---------------------|-----------------:|-----------------:|-----------:|------------:|
> | Hydrophilic SASA     |       nan        |              nan |   0.293199 | 6.75278e-08 |
> | Total SASA           |       nan        |              nan |   0.296184 | 6.75278e-08 |
> | ASA alone            |       nan        |              nan |   0.320332 | 2.0966e-06  |
> | ASA in assembly      |       nan        |              nan |   0.322441 | 2.15201e-06 |
> | Hydrophobic SASA     |       nan        |              nan |   0.359839 | 0.000254095 |
> | CA                   |         4.15949  |               13 | nan        | 0.00104156  |
> | EDO                  |         1.04072  |                4 | nan        | 0.0549172   |
> | IG-heavy chain       |         2.39138  |                6 | nan        | 0.0776742   |
> | Q9UM47               |         1.27567  |                3 | nan        | 0.273928    |
> | canSAR               |         7.9907   |               11 | nan        | 0.499433    |
> | 3Dcomplex            |         8.77215  |               11 | nan        | 0.617992    |
> | P31266               |         1.4392   |                0 | nan        | 0.617992    |
> | IG-light kappa chain |         3.2804   |                4 | nan        | 0.796292    |
> | 14-3-3-pred          |       nan        |              nan |   0.516227 | 0.923547    |
> | NAG                  |         0.914632 |                0 | nan        | 1           |
> | GOL                  |         1.81015  |                1 | nan        | 1           |
> | ACT                  |         1.058    |                1 | nan        | 1           |
> | p2rank               |         0.359948 |                0 | nan        | 1           |
>  ```

Tests for true/false values are done using a binomial test and the expected and observed counts are provided.  
All cases with scores are tested using the normal approximation of the CDF test (this is much quicker, but may be less widely applicable than the Monte Carlo CDF test - see the [statistics](https://github.com/michaelhall28/darwinian_shift/wiki/Statistics) guide). The difference of the cdf_mean from 0.5 shows how far the results are from the expected value under neutrality. 

Be aware that these are not really independent tests so the multiple-test correction method may not be ideal. For example, all of the top results in this case are measurements of the accessible surface area. 


***
[Previous](https://github.com/michaelhall28/darwinian_shift/wiki/Exploring-UniProt-data) | [Next](https://github.com/michaelhall28/darwinian_shift/wiki/Plotting-UniProt-domains)