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

