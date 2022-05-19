There are several functions available for quick plotting of the data and comparing the observed data to the null model.  

For the example, we'll use phyloP scores of evolutionary conservation to analyse mutations in a section of _NOTCH3_.  
First, setup the project and run the analysis.  

```python
from darwinian_shift import DarwinianShift, BigwigLookup
d = DarwinianShift(
    data="tests/test_data/test_mutation_data.tsv",   # Load the test mutation data
    source_genome='GRCh37',   # Use the GRCh37 reference genome and exon locations. 

    lookup=BigwigLookup("tests/lookup_tests/phylop_bw_section.bw")   
)
# Run analysis on NOTCH3. Only run the section from residue 300 to 500
notch3 = d.run_gene('NOTCH3', start=300, end=500)
```

Now that the analysis has been run, we can use the `notch3` object to plot the results.   

We can plot the scores for every mutation (observed and not observed) in the analysed region. 
```python
# Importing a handy function to remove top and right axes from plot. Alternatively use seaborn.despine.
from darwinian_shift import hide_top_and_right_axes  
notch3_section.plot_scatter(base_marker_size=40, unmutated_marker_size=10)
hide_top_and_right_axes()
```
