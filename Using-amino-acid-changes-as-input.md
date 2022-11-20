There is a [branch](https://github.com/michaelhall28/darwinian_shift/tree/aa_mutations) of this repository in which you can use amino acid changes as the input, instead of nucleotide mutations. This is still a work in progress. 

Many of the lookup classes will not work, as they assign scores based on the nucleotide change. 


## Mutation input
To use this, your input must have two columns: 
- 'aachange', containing the amino acid change as the ref_aa, residue and mut_aa joined with no spaces, e.g. "R20G" for an R->G change on the 20th residue of the gene. 
- either 'gene' with the gene name, or 'transcript_id' containing the Ensembl transcript id. 

## Mutational spectra
Currently, it is not set up to calculate a mutational spectrum from the amino acid changes. You can either use a spectrum calculated from nucleotide based data, or use the `EvenMutationalSpectrum`. The `EvenMutationalSpectrum` either sets each nucleotide change as having equal probability (default), or each amino acid change as having equal probability (with `even_aa=True`), in the null model.  


## Example usage 

The [FoldX lookup](https://github.com/michaelhall28/darwinian_shift/blob/master/darwinian_shift/lookup_classes/foldx_lookup.py) (also see [this guide](https://github.com/michaelhall28/darwinian_shift/wiki/Example-Analysis)) will work because it matches the ∆∆G to the mutations using the amino acid change. 

```python
from darwinian_shift import FoldXLookup
foldx = FoldXLookup(foldx_results_directory="./FoldX_results",
    sifts_directory='.',
    download_sifts=True)
```

Define the input data. Here I will just use a dataframe. You cannot use a VCF file as the input data if using amino acid changes. 

```python
input_data = pd.DataFrame({
    'gene': ['NOTCH3']*5,
    'aachange': ['G1551S', 'V1581I', 'A1394A', 'F1531V', 'A1506T']
})
input_data
```
> |    | gene   | aachange   |
> |---:|:-------|:-----------|
> |  0 | NOTCH3 | G1551S     |
> |  1 | NOTCH3 | V1581I     |
> |  2 | NOTCH3 | A1394A     |
> |  3 | NOTCH3 | F1531V     |
> |  4 | NOTCH3 | A1506T     |
>



Set up the project. You will need to define the spectra to use here. 

```python
from darwinian_shift import DarwinianShift, EvenMutationalSpectrum

d = DarwinianShift(
    data = input_data,
    source_genome='GRCh37',
    
    spectra=[EvenMutationalSpectrum(even_aa=False, name='even_nucs'),  # Each nucleotide mutation has equal probability
             EvenMutationalSpectrum(even_aa=True, name='even_aa')  # Each amino acid change has equal probability
    ], 
    
    aa_mut_input=True  # Must set this to true for the amino acid input data
)
```

And run analysis on the gene as usual:
```python 
sec = d.run_section(dict(gene='NOTCH3', pdb_id='4ZLP', pdb_chain='A'), lookup= foldx)
sec.get_results_dictionary()
```
```
> {'gene': 'NOTCH3',
>  'transcript_id': 'ENST00000263388',
>  'chrom': '19',
>  'section_id': '4ZLP:A',
>  'num_mutations': 5,
>  'observed_median': 0.737657,
>  'observed_mean': 1.6238252,
>  'expected_median_even_nucs': 0.662641,
>  'median_shift_even_nucs': 0.07501599999999997,
>  'expected_mean_even_nucs': 1.9313766757115567,
>  'mean_shift_even_nucs': -0.3075514757115567,
>  'CDF_MC_even_nucs_num_smaller_or_equal': 4940,
>  'CDF_MC_even_nucs_num_larger_or_equal': 5062,
>  'CDF_MC_even_nucs_pvalue': 0.9879012098790121,
>  'CDF_MC_even_nucs_cdf_mean': 0.49723018147086273,
>  'expected_median_even_aa': 1.00532,
>  'median_shift_even_aa': -0.267663,
>  'expected_mean_even_aa': 2.27440050435882,
>  'mean_shift_even_aa': -0.65057530435882,
>  'CDF_MC_even_aa_num_smaller_or_equal': 3876,
>  'CDF_MC_even_aa_num_larger_or_equal': 6131,
>  'CDF_MC_even_aa_pvalue': 0.7751224877512248,
>  'CDF_MC_even_aa_cdf_mean': 0.46279349789283175}
> ```




