It can often be useful to compare multiple scores for the same sets of mutations.  
For example, to see both the ∆∆G of mutations and their distance from a protein interface.  

This page will demonstrate a function to help make scatter plots of these scores and label/highlight certain mutations. We show a few of the options, see the function docstring for the full list of options available. If you need to make other visualisations, the raw data used for the plots are in the observed_mutations and null_mutations attributes of the Section objects (e.g. `bw_section.observed_mutations` and `bw_section.null_mutations` in the examples below).

First, we need to set up the project. 
```python
from darwinian_shift import DarwinianShift
d = DarwinianShift(
    data="tests/test_data/test_mutation_data.tsv",   # Load the test mutation data
    source_genome='GRCh37',   # Use the GRCh37 reference genome and exon locations. 
    # We will define the lookups later.   
)
```

Then define our two scores to plot. We'll use phyloP conservation scores and squared fluctuations of residues from an ANM analysis using the ProDy package. For a more detailed explanation of the arguments used here see the tutorials on [Lookup classes](https://github.com/michaelhall28/darwinian_shift/wiki/Lookup-Classes) and [More options for running](https://github.com/michaelhall28/darwinian_shift/wiki/More-running-options). 
```python 
from darwinian_shift import BigwigLookup, ProDyLookup

# Conservation scores from the phyloP2 bigwig file
bw_section = d.run_section({'gene': 'NOTCH3', 'start': 1378, 'end': 1640, 
                            'included_mutation_types': 'missense', 
                            'lookup': BigwigLookup("tests/lookup_tests/phylop_bw_section.bw", name='phyloP'), 
                            })

# Squared fluctuations of residues in the 4ZLP structure calculated using ProDy
anm_section = d.run_section({'gene': 'NOTCH3', 'start': 1378, 'end': 1640, 'pdb_id':'4ZLP', 'pdb_chain':'A',
                             'included_mutation_types': 'missense',
                             'lookup': ProDyLookup(
                                 metric='sq_flucts_ANM',
                                 pdb_directory="tests/test_data/",
                                 sifts_directory="tests/test_data/"
                             )})
```

We can now make a scatter plot of the two scores by passing the two Section objects to the `plot_scatter_two_scores` function. 
```python
from darwinian_shift import plot_scatter_two_scores, hide_top_and_right_axes
plot_scatter_two_scores(bw_section, anm_section, figsize=(5, 5), show_legend=False, 
                        base_marker_size=30, unmutated_marker_size=2)
hide_top_and_right_axes()
```
![image](https://user-images.githubusercontent.com/22741246/169460067-65b45f60-bf2f-4216-b4fc-8243f3ed097d.png)  

The size of the markers is proportional to the number of times that mutation is seen in the data. Single nucleotide mutations in the region that do not occur in the data are shown in grey.

We can change the scale of the y-axis to make the spread of data easier to see
```python
plot_scatter_two_scores(bw_section, anm_section, figsize=(5, 5), show_legend=False, plot_yscale='log', 
                       base_marker_size=30, unmutated_marker_size=2)
hide_top_and_right_axes()
```
![image](https://user-images.githubusercontent.com/22741246/169460973-e784e184-9fdd-4475-b57a-c10ec8e5ba5c.png)  

## Adding annotations
Want to know the mutation that has a phyloP score of between 7 and 8, a squared fluctuations score below 0.01 and is 
observed at least 3 times? To do this, mutations in selected regions of the plot can be annotated.  
```python
plot_scatter_two_scores(bw_section, anm_section, figsize=(5, 5), show_legend=False, plot_yscale='log', 
                        base_marker_size=30, unmutated_marker_size=2,
                        
                        # Add the arguments for the annotation
                        annotate_mutations=True, 
                        annotate_min_count=3,  # Only label mutations see at least 3 times
                        # Define the regions on the x and y axes to label. 
                        annotate_xregion=(7, 8), 
                        annotate_yregion=(0, 0.01), 
                        # Add a small offset to make the text in a readable location
                        annotation_offset=(-2, -0.003)  
                        )
hide_top_and_right_axes()
```
![image](https://user-images.githubusercontent.com/22741246/169463110-fce6661f-0ec2-439d-85a2-21a429f74df1.png)  


## Highlighting with colours

You can plot lists of mutations in different colours. Any column in the mutations dataframes can be used to select the mutations. 
Here want to see where S1448W and G1414C are, and where the G>A mutation at position 15281535 is. 
Plot those in blue and red. 
```python
plot_scatter_two_scores(bw_section, anm_section, figsize=(5, 5), show_legend=False, plot_yscale='log', 
                       base_marker_size=30, unmutated_marker_size=2, 
                        # Add the arguments for the mutations to colour
                        mut_lists_to_colour=[['S1448W', 'G1414C'], ['15281535:G>A']], 
                        mut_list_colours=['b', 'r'], mut_list_columns=['aachange', 'ds_mut_id'])
hide_top_and_right_axes()
```
![image](https://user-images.githubusercontent.com/22741246/169465614-7217bb54-3a89-4119-8a4b-2ddc86a221cc.png)  


You can also colour the mutations based on additional scores.  

```python
# Analyse the same region using a new score. Here we use the ProDy package to read the beta scores from the PDB file
beta_section = d.run_section({'gene': 'NOTCH3', 'start': 1378, 'end': 1640, 'pdb_id':'4ZLP', 'pdb_chain':'A',
                             'included_mutation_types': 'missense',
                             'lookup': ProDyLookup(
                                 metric='beta_factors',
                                 pdb_directory="tests/test_data/",
                                 sifts_directory="tests/test_data/"
                             )})

# We can now use the beta scores to select mutations on the phyloP-ANM plot.
# The observed mutations with a beta factor of between 25 and 30 are now coloured red. 
plot_scatter_two_scores(bw_section, anm_section, 
                        sections_for_colours=[beta_section], score_regions_for_colours=[(25, 30)], 
                        score_region_colours=['r'],
                        figsize=(5, 5), 
                        show_legend=False, plot_yscale='log', 
                       base_marker_size=30, unmutated_marker_size=2)
hide_top_and_right_axes()
```
![image](https://user-images.githubusercontent.com/22741246/169464471-287061c8-cac4-4828-982e-51411a57a471.png)   

Here we only used one extra score. To use more, extend the `sections_for_colours`, `score_regions_for_colours` and `score_region_colours` lists.   

By default, only the mutations that are observed in the data are coloured and all unobserved mutations are plotted in grey.  
To also colour the unobserved mutations, set `colour_unmutated_by_scores=True`. 
```python
plot_scatter_two_scores(bw_section, anm_section, 
                        sections_for_colours=[beta_section], score_regions_for_colours=[(25, 30)], 
                        score_region_colours=['r'], 
                        # Set the unobserved markers to be coloured by the beta scores
                        colour_unmutated_by_scores=True,
                        # We can also change the unobserved marker shape
                        unobserved_marker='^',
                        figsize=(5, 5), 
                        show_legend=False, plot_yscale='log', 
                       base_marker_size=30, unmutated_marker_size=15)
hide_top_and_right_axes()
```
![image](https://user-images.githubusercontent.com/22741246/169465506-14c9ab83-df8e-4368-a0b0-b12010000720.png)  


***
[Previous](https://github.com/michaelhall28/darwinian_shift/wiki/Plotting-results-from-a-single-analysis) | [Next](https://github.com/michaelhall28/darwinian_shift/wiki/Analysing-multiple-genes)