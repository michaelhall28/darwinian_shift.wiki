To run an analysis you need to assign a score to every mutation (observed or not) in the region of interest. This is done using the __Lookup classes__.  

These are classes that lookup the given metric for every possible mutation in the given region.  
E.g. FoldXLookup assigns the ∆∆G value calculated from FoldX to each mutation in the pdb structure.  

The classes are passed a Section object when called and can use any attributes of the object to lookup/calculate the metric. (The Section class is used to represent a gene, or section of a gene to be analysed). 

A selection of lookup classes are available to use, but any function or class can be used as long as:
- it takes a Section object as an argument to `__call__`
- it returns an array of values for each of the mutations in the null_mutations dataframe of the Section. The values can be NaN, in which case those mutations are excluded from both the null model and the observed data. 

There are various lookup classes available in the `darwinian_shift/lookup_classes/` directory.   
Some guidance on how to use each lookup class can be seen in the docstrings.  
E.g.
```python
from darwinian_shift import FreeSASALookup
FreeSASALookup?
```
> ```
> Init signature:
> FreeSASALookup(
>     metric='total',
>     freesasa_parameters=None,
>     pdb_directory='.',
>     sifts_directory='.',
>     download_sifts=None,
>     download_pdb_file=False,
>     name='Solvent Accessibility',
> )
> Docstring:     
> Calculates the solvent accessible surface area for each residue.
>
> Can use any of the FreeSASA ResidueArea attributes to score each residue.
> These are:
>     "total": Total SASA of residue. Default
>     "polar": Polar SASA
>     "apolar": Apolar SASA
>     "mainChain": Main chain SASA
>     "sideChain": Side chain SASA
>     "relativeTotal": Relative total SASA
>     "relativePolar": Relative polar SASA
>     "relativeApolar": Relative Apolar SASA
>     "relativeMainChain": Relative main chain SASA
>     "relativeSideChain": Relative side chain SASA
> Init docstring:
> :param metric: SASA metric. Default='total'
> :param freesasa_parameters: Change the parameters FreeSASA uses to calculate the solvent accessibility.
> E.g. freesasa.Parameters({'algorithm' : freesasa.LeeRichards, 'n-slices' : 100})
> :param pdb_directory: File path to the directory where pdb files are stored.
> :param sifts_directory: File path to directory of SIFTS files for aligning PDB files with protein sequence positions
> :param download_sifts: If True, will attempt to download the SIFTS file if it is not found in the sifts_directory.
> :param name: Name of the lookup to appear on plot axes.
> ```


# Creating a Lookup class

Here is a toy example where the scores for mutations are just based on the residue number.  
The `__call__` function should return an array of scores, one for each row in the `Section.null_mutations` dataframe

The basic structure of lookup class is like this:
```python
class MyLookup:
    """
    Returns the remainder after the residue number is divided by 3. 
    """
    
    def __init__(self, name='MyLookup'):
        self.name = name  # self.name will be used to label plot axes if it is defined
        
    def __call__(self, section_object):
        return (section_object.null_mutations['residue'] % 3).astype(float)
```

We can use this lookup to analyse some mutations.  
```python
from darwinian_shift import DarwinianShift, hide_top_and_right_axes
d = DarwinianShift(
    data="tests/test_data/test_mutation_data.tsv",  
    source_genome='GRCh37',  
    lookup=MyLookup()  # Use an instance of the new lookup class
)
# Run the analysis on part of NOTCH3
sec = d.run_gene('NOTCH3', start=300, end=320)

# Plot the mutation scores to see that they have been defined by the new lookup
sec.plot_scatter(base_marker_size=50, unmutated_marker_size=30)
hide_top_and_right_axes()
```
![image](https://user-images.githubusercontent.com/22741246/169815180-459c9c7d-9582-4554-b953-fd25a2266271.png)


## Using Section attributes in the Lookup

This example uses an attribute of the Section instance to define the scores.  
This could be a PDB ID, a file path, or a definition of a target region in a protein structure.  
The attribute can have any name as long as it doesn't overwrite an existing attribute. 

Here, we expand the previous example by using a Section attribute to define the divisor:

```python
class MyLookup2:
    """
    Returns the remainder after the residue number is divided by a given number (name divisor). 
    """
    
    def __init__(self, name='MyLookup'):
        self.name = name
        
    def __call__(self, section_object):
        # Use the section_object.divisor attribute to divide the residue number and give a score
        return (section_object.null_mutations['residue'] % section_object.divisor).astype(float)

sec = d.run_gene(gene='NOTCH3', start=300, end=320,
                 lookup=MyLookup2(), 
                 divisor=4  # Define the new attribute using an argument to the run_gene function. See the 'more runnning options' tutorial
)  
# Now the scores repeat every 4 residues
sec.plot_scatter(base_marker_size=50, unmutated_marker_size=30)
hide_top_and_right_axes()
```
![image](https://user-images.githubusercontent.com/22741246/169816372-ba989d49-7d13-456d-a89f-64399180dcee.png)

We can now change the scoring rules by just passing a new value to the `divisor` argument instead of defining a whole new lookup class. 
```python
sec = d.run_gene(gene='NOTCH3', start=300, end=320,
                 lookup=MyLookup2(), 
                 divisor=7  # Change the divisor value
)  
# Now the scores repeat every 7 residues
sec.plot_scatter(base_marker_size=50, unmutated_marker_size=30)
hide_top_and_right_axes()
```
![image](https://user-images.githubusercontent.com/22741246/169816670-01c03980-e784-493e-bafd-88f748fc6d2f.png)

# Changing Lookup

The lookup to use for each analysis can be easily changed by passing the lookup as an argument to `d.run_gene`, `d.run_transcript` or `d.run_section` (see [Tutorial 6 (more running options)](https://github.com/michaelhall28/darwinian_shift/wiki/Tutorial-6-(more-running-options))).  

It is also possible to change the lookup for an entire project. This saves having to specify the lookup for every gene or having to reload and process the data. 
```python

# Create a new copy of the project with a different lookup 
d2 = d.change_lookup(MyLookup2(), inplace=False)

# Or change the lookup inplace
d.change_lookup(MyLookup2(), inplace=True)
```

# Combining Lookups

Mutations might only be selected if they have a certain combination of features, for example those that change the amino acid charge on a particular interface. It would be possible to write a new lookup class that scores the mutations based on these combined requirements. However, there are a couple of classes available to make it easier to combine existing lookups.  

First define the two lookups to combine (there can be any number, we using just two for this example)
```python
from darwinian_shift import ClinvarLookup, BigwigLookup, ANDLookup, ORLookup
# A lookup that matches mutations against those annotated as pathogenic/likely pathogenic in Clinvar
cl = ClinvarLookup(clinvar_variant_summary_file="tests/test_data/clinvar_sample.txt", 
                   assembly="GRCh37")

# A second lookup that applies phyloP2 evolutionary conservation scores
bw = BigwigLookup("tests/lookup_tests/phylop_bw_section.bw")
```

## AND Lookup

Now we can lookup for mutations that are both in Clinvar AND have a high conservation score
```python
from darwinian_shift import ANDLookup
# Test for enrichment of mutations with high conservation and that are pathogenic/likely pathogenic in Clinvar
# Any mutations with a conservation score over 2 and that are also in Clinvar will have a score of 1, 
# all other mutations will have a score of zero. 
AND = ANDLookup(lookups=[bw, cl],  # Use the two lookups defined earlier
                directions=[1, 1],  # Will include mutations above the thresholds. -1 would include mutations below the threshold. 
               thresholds=[2, 0.5]  # The threshold scores for the two lookups
               )
# Run on NOTCH3
notch3_and = d.run_gene('NOTCH3', lookup=AND)
notch3_and.get_results_dictionary()
```
>```
> {'gene': 'NOTCH3',
>  'transcript_id': 'ENST00000263388',
>  'chrom': '19',
>  'section_id': 'ENST00000263388',
>  'num_mutations': 294,
>  'observed_median': 0.0,
>  'observed_mean': 0.017006802721088437,
>  'expected_median_glob_k3': 0.0,
>  'median_shift_glob_k3': 0.0,
>  'expected_mean_glob_k3': 0.0129465540074567,
>  'mean_shift_glob_k3': 0.004060248713631738,
>  'CDF_MC_glob_k3_num_smaller_or_equal': 8165,
>  'CDF_MC_glob_k3_num_larger_or_equal': 3282,
>  'CDF_MC_glob_k3_pvalue': 0.6563343665633437,
>  'CDF_MC_glob_k3_cdf_mean': 0.502030124356816}
>```

## OR Lookup
You might instead be interested in mutations that are _either_ pathogenic/likely pathogenic _or_ have high conservation scores.  
For this case, we can use the ORLookup
```python
from darwinian_shift import ORLookup
OR = ORLookup(lookups=[bw, cl],  # Use the two lookups defined earlier
                directions=[1, 1],  # Will include mutations above the thresholds. -1 would include mutations below the threshold. 
               thresholds=[2, 0.5]  # The threshold scores for the two lookups
               )
notch3_or = d.run_gene('NOTCH3', lookup=OR) 
notch3_or.get_results_dictionary()
```
>```
> {'gene': 'NOTCH3',
>  'transcript_id': 'ENST00000263388',
>  'chrom': '19',
>  'section_id': 'ENST00000263388',
>  'num_mutations': 294,
>  'observed_median': 1.0,
>  'observed_mean': 0.7142857142857143,
>  'expected_median_glob_k3': 0.0,
>  'median_shift_glob_k3': 1.0,
>  'expected_mean_glob_k3': 0.4825788853371132,
>  'mean_shift_glob_k3': 0.23170682894860112,
>  'CDF_MC_glob_k3_num_smaller_or_equal': 10001,
>  'CDF_MC_glob_k3_num_larger_or_equal': 1,
>  'CDF_MC_glob_k3_pvalue': 0.00019998000199980003,
>  'CDF_MC_glob_k3_cdf_mean': 0.6158534144743005}
>```

## Mutation Exclusion

The tests are for relative selection of mutations. This means that selection of one type of mutation feature can be hidden by others that are more strongly selected or more widespread.   

It can therefore be very helpful to be able to exclude certain types of mutations while testing for others, for example looking for enrichment of destabilising mutations that are not on the active site.   

Here we will use the solvent accessible surface area (SASA) and change in hydrophobicity index as the two scores.  

First, SASA on its own. 
```python
from darwinian_shift import FreeSASALookup
# Set up the lookup
sasa = FreeSASALookup(
    pdb_directory="tests/test_data/", 
    sifts_directory="tests/test_data/"
)
# Run the analysis on the 4ZLP structure of NOTCH3
sasa_section = d.run_gene('NOTCH3', lookup=sasa, pdb_id='4zlp', pdb_chain='A', included_mutation_types='missense') 
sasa_section.plot_boxplot()
hide_top_and_right_axes()
sasa_section.get_results_dictionary()
```
>```
> {'gene': 'NOTCH3',
>  'transcript_id': 'ENST00000263388',
>  'chrom': '19',
>  'section_id': '4zlp:A',
>  'num_mutations': 47,
>  'observed_median': 6.194061109742121,
>  'observed_mean': 19.807766074908738,
>  'expected_median_glob_k3': 35.868332984311536,
>  'median_shift_glob_k3': -29.674271874569413,
>  'expected_mean_glob_k3': 50.263148744499006,
>  'mean_shift_glob_k3': -30.455382669590268,
>  'CDF_MC_glob_k3_num_smaller_or_equal': 1,
>  'CDF_MC_glob_k3_num_larger_or_equal': 10001,
>  'CDF_MC_glob_k3_pvalue': 0.00019998000199980003,
>  'CDF_MC_glob_k3_cdf_mean': 0.28644283763593964}
>```
![image](https://user-images.githubusercontent.com/22741246/169834035-d231d1c5-ba90-49a4-ba03-ae17d5d13193.png)

The missense mutations are significantly enriched in the core of the protein (low SASA values). 

Now look at the changes of hydrophobicity. 

```python
# Define the lookup. This uses the AAindex resource which contains amino acid properties from various studies. 
aa = AAindexLookup(
    aaindex_file="tests/lookup_tests/aaindex_sample.txt", 
    table_description='Hydrophobicity index (Argos et al., 1982)', 
    abs_value=False
)

# Run over the same region as the 4ZLP structure covers by defining the start and end
aa_section = d.run_gene('NOTCH3', lookup=aa, start=1385, end=1637, included_mutation_types='missense') 
aa_section.plot_boxplot()
hide_top_and_right_axes()
aa_section.get_results_dictionary()
```
>```
> {'gene': 'NOTCH3',
>  'transcript_id': 'ENST00000263388',
>  'chrom': '19',
>  'section_id': 'ENST00000263388:1385-1637',
>  'num_mutations': 48,
>  'observed_median': 0.7100000000000001,
>  'observed_mean': 0.4052083333333334,
>  'expected_median_glob_k3': 0.4700000000000001,
>  'median_shift_glob_k3': 0.24,
>  'expected_mean_glob_k3': 0.33615794935799514,
>  'mean_shift_glob_k3': 0.06905038397533825,
>  'CDF_MC_glob_k3_num_smaller_or_equal': 6535,
>  'CDF_MC_glob_k3_num_larger_or_equal': 3467,
>  'CDF_MC_glob_k3_pvalue': 0.6933306669333067,
>  'CDF_MC_glob_k3_cdf_mean': 0.516282456471774}
>```
![image](https://user-images.githubusercontent.com/22741246/169835052-8495d683-8de7-4941-80f6-522eaa454dcb.png)

There isn't a significant difference between the expected and observed distribution of hydrophobicity changes caused by mutations in that region. 

But what if the selection of hydrophobicity changes depends on how buried the residue is? We can use the `MutationExclusionLookup` to test for selection of change to hydrophobicity in the non-buried residues. 

```python
from darwinian_shift import MutationExclusionLookup
# Define the lookup
mut_excl = MutationExclusionLookup(
    lookup=aa,  # Use the hydrophobicity lookup for the scores. 
    exclusion_lookup=sasa,  # Exclude mutations based on the solvent accessible surface area. 
    exclusion_direction=-1,   # Exclude mutations with SASA values below the threshold
    exclusion_threshold=25,   # And set the threshold value
    name='Hydrophobicity index change'
)

surface_hydro_section = d.run_gene('NOTCH3', lookup= mut_excl, pdb_id='4zlp', pdb_chain='A', 
                start=1385, end=1637,
                included_mutation_types='missense') 
surface_hydro_section.plot_boxplot()
hide_top_and_right_axes()
surface_hydro_section.get_results_dictionary()
```
>```
> {'gene': 'NOTCH3',
>  'transcript_id': 'ENST00000263388',
>  'chrom': '19',
>  'section_id': '4zlp:A',
>  'num_mutations': 15,
>  'observed_median': 1.35,
>  'observed_mean': 0.998,
>  'expected_median_glob_k3': 0.4700000000000001,
>  'median_shift_glob_k3': 0.88,
>  'expected_mean_glob_k3': 0.3354128403600911,
>  'mean_shift_glob_k3': 0.6625871596399089,
>  'CDF_MC_glob_k3_num_smaller_or_equal': 9953,
>  'CDF_MC_glob_k3_num_larger_or_equal': 49,
>  'CDF_MC_glob_k3_pvalue': 0.009799020097990201,
>  'CDF_MC_glob_k3_cdf_mean': 0.6909529598164946}  
>```
![image](https://user-images.githubusercontent.com/22741246/169836185-ef7e4aba-d63b-4f29-8a70-4e6dd369a398.png)  

The results now show that, of the (small number of) mutations on the protein surface, there is significant enrichment of mutations which increase the hydrophobicity of the residue.  

Note that 'num_mutations' is now much lower, because some mutations (those with a low SASA) have been excluded from the test.

***
[Previous](https://github.com/michaelhall28/darwinian_shift/wiki/More-running-options) | [Next](https://github.com/michaelhall28/darwinian_shift/wiki/Statistics)