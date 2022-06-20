There are several functions available for quick plotting of the data and comparing the observed data to the null model.  

There are many options to alter the appearance of these plots which are described in the function docstrings. 
If you want to make some other visualisation, the raw data used to create these graphs is in the `observed_mutations` and `null_mutations` attributes of the Section object (e.g. `notch3.observed_mutations` and `notch3.null_mutations`for the examples below). 

There are also some plots specific to certain statistical tests. These will be described in the [wiki page for the statistics](https://github.com/michaelhall28/darwinian_shift/wiki/Statistics).  

For the example, we'll use phyloP scores of evolutionary conservation to analyse mutations in a section of _NOTCH3_.  
First, setup the project and run the analysis.  

```python
from darwinian_shift import DarwinianShift, BigwigLookup
d = DarwinianShift(
    data="tests/test_data/test_mutation_data.tsv",   # Load the test mutation data
    source_genome='GRCh37',   # Use the GRCh37 reference genome and exon locations. 

    # Use the Bigwig file of phyloP scores for the lookup. 
    # Give it a name to label plot axes
    lookup=BigwigLookup("tests/lookup_tests/phylop_bw_section.bw", name='phyloP score')   
)
# Run analysis on NOTCH3. Only run the section from residue 300 to 500
notch3 = d.run_gene('NOTCH3', start=300, end=500)
```

Now that the analysis has been run, we can use the `notch3` object to plot the results.   

## Plotting mutation locations

There are a few functions that visualise the location of the mutations.  
A function for a lollipop (or stem) plot showing the counts of mutations on each residue:
```python
# Importing a handy function to remove top and right axes from plot. Alternatively use seaborn.despine()
from darwinian_shift import hide_top_and_right_axes  
notch3.plot_lollipop()
hide_top_and_right_axes()
```
![image](https://user-images.githubusercontent.com/22741246/169314035-0dc89b48-7718-47fe-bcc1-031d35bc75eb.png)  


A sliding window plot showing the observed and neutral expected density of mutations across the region:
```python
notch3.plot_sliding_window()
hide_top_and_right_axes()
```
![image](https://user-images.githubusercontent.com/22741246/169320154-29eb7450-194a-49f2-afe2-4845692b7ab5.png)  
glob_k3 in the legend refers to the mutational spectrum used to create the null model.   
The null models calculate the expected spread of mutations across the gene or region based on the mutational spectrum. They do not consider what the overall mutation rate would be under neutrality, i.e. the total number of mutations in the gene or region is assumed to be the same as was actually observed. Therefore, it is the variation across the gene rather than the absolute value of the density that should be used for analysis. If the observed density is above or below the expected density, it does not mean positive or negative selection.    

The sliding window plot can also be used to show the observed mutation density relative to the expected density
```python
notch3.plot_sliding_window(divide_by_expected_rate=True)
hide_top_and_right_axes()
```
![image](https://user-images.githubusercontent.com/22741246/169321269-b29ca93c-f58c-4c9a-b036-90559e27fc69.png)  
Again, because the null model does not consider the overall mutation rate, this should only be used to identify regions under higher or lower selection. Values above and below 1 do not equate to positive and negative selection.  

The sliding window plot can also be overlaid on the lollipop plot

```python
import matplotlib.pyplot as plt
notch3.plot_lollipop()
plt.gca().spines['top'].set_visible(False)  # Remove the top axis
notch3.plot_sliding_window(
    ax=plt.gca(),   # plot on the current figure instead of making a new one.
    yaxis_right=True   # Put a new y-axis on the right
    # hide the legend and the expected density
    show_expected=False, show_legend=False
)
plt.gca().spines['top'].set_visible(False)  # The new y-axis on the right creates a new frame. Remove the top axis again.  
```
![image](https://user-images.githubusercontent.com/22741246/169331197-fd2fad7b-51c1-4e01-b41d-a4c272ec48d3.png)

A bar plot of mutation counts per residue in a set of bins. This can be useful for plotting mutation density across domains for example. 
```python
import numpy as np
notch3.plot_bar_observations(binning_regions=np.arange(300, 500, 10), linewidth=1, edgecolour='k', facecolour='C0')
hide_top_and_right_axes()
```
![image](https://user-images.githubusercontent.com/22741246/169346178-1430a578-f306-4e2b-b41c-dc06a3d6e58a.png)



### Plotting mutation density in 3D structures

If there is a PDB file of the protein structure available, you can plot a sliding window of mutation density.  
At each residue, it plots the density of mutations within a sphere around that residue in the structure.  

```python

# First set the directories for the location of the PDB files and the SIFTS files (see other tutorials)
# These can be set when setting up the project, or assigned to the project attributes later 
d.pdb_directory = 'tests/test_data/'
d.sifts_directory = 'tests/test_data/'

# Now run the analysis on a gene passing the PDB structure ID and chain as arguments
notch3_pdb  = d.run_gene('NOTCH3', pdb_id='4zlp', pdb_chain='A')

# And plot the sliding window calculated from the PDB structure
notch3_pdb.plot_sliding_3D_window(show_expected=False, show_legend=False)
hide_top_and_right_axes()
```
![image](https://user-images.githubusercontent.com/22741246/169326796-ed366c9e-a501-4467-9373-d855c05060b9.png)


To see which parts of the structure are close to each other, you can show arcs below the x-axis that join residues that are distant in the sequence but close in the structure. 
I'm not sure how useful this is, but the feature is there for anyone who wants it!
```python
notch3_pdb.plot_sliding_3D_window(show_expected=False, show_legend=False, show_arcs=True, min_arc_residue_gap=50)
hide_top_and_right_axes()
```
![image](https://user-images.githubusercontent.com/22741246/169328011-7eb670eb-526d-4a9c-a712-fdb94791dd2e.png)
 



## Plotting mutation scores

We can plot the scores for every mutation (observed and not observed) in the analysed region. 
```python
notch3.plot_scatter(base_marker_size=40, unmutated_marker_size=10)
hide_top_and_right_axes()
```
![image](https://user-images.githubusercontent.com/22741246/169312289-a8ffdcb6-6c16-48bb-babb-ef757009126e.png)  
The size of the markers is proportional to the number of times that mutation is seen in the data. Single nucleotide mutations in the region that do not occur in the data are shown in grey.  


You can also plot the mutation scores against the relative mutation rates
```python
notch3.plot_mutation_rate_scatter(base_marker_size=25)
plt.title("")
hide_top_and_right_axes()
```
![image](https://user-images.githubusercontent.com/22741246/169333480-1e56bf15-e5ed-4767-aff9-bc6194f6268c.png)


## Comparing to the neutral null model

### Distributions of scores
The statistical analyses compare the scores for the observed mutations to the scores expected under the assumption of neutrality.  
There are few plots to help visualise the two distributions.   


A boxplot or a violinplot. 

```python
notch3.plot_boxplot()
hide_top_and_right_axes()
```
![image](https://user-images.githubusercontent.com/22741246/169334504-42d0fcdd-b540-4cc4-974f-a59fe25cb5d5.png)

```python
notch3.plot_violinplot()
hide_top_and_right_axes()
```
![image](https://user-images.githubusercontent.com/22741246/169334745-5960d41c-f4f9-44a8-b535-be54ba06a1a6.png)


The cumulative distributions of scores can also be shown. 
```python
notch3.plot_cdfs()
hide_top_and_right_axes()
```
![image](https://user-images.githubusercontent.com/22741246/169335082-77fb7cfb-cc23-45d5-9730-d5b4f8ae1f97.png)

Confidence intervals can be added for both the expected and observed mutations for this plot. 
```python
notch3.plot_cdfs(show_CI=True)
hide_top_and_right_axes()
```
![image](https://user-images.githubusercontent.com/22741246/169335632-517d1de3-5452-4ac8-97fe-bbb9771de4d1.png)

### Amino acid changes
There are also a few plots for viewing the expected and observed number of each type of amino acid substitution.  

This function plots the expected and observed counts of each amino acid change (including synonymous and nonsense mutations if included).  
These are tested using fisher exact tests and multiple test corrected. Points which are more significant than the threshold are labelled. 
```python
notch3_full = d.run_gene('NOTCH3')  # Run on the whole gene to get more mutations
notch3_full.plot_aa_abundance(sig_threshold=0.2)
plt.title("")
hide_top_and_right_axes()
```
![image](https://user-images.githubusercontent.com/22741246/169338484-78dd536b-a113-402e-8925-ce9991142b23.png)  
Here we see that two nonsense changes are significantly more frequent than expected, and two silent changes are less frequent than expected. Remember this is based on the relative selection of mutations, so this does not mean there is negative selection on the silent mutations.   


To see in more detail the expected mutation rates of amino acid substitutions on a set of residues
```python
notch3.plot_expected_mutation_rates_for_residues_bar(residues=[400, 401, 402])
hide_top_and_right_axes()
```
![image](https://user-images.githubusercontent.com/22741246/169340382-6ffeaa34-769f-4bb0-ab40-2285afedd54c.png)   

And to compare the expected mutation rates and observed counts of amino acid substitutions on a set of residues
```python
notch3.plot_expected_mutation_rates_vs_observed_for_residues(residues=(421, 422, 423), 
                                                             annotation_obs_count_threshold=1, 
                                                             annotation_offset=(0.001, 0.02))
hide_top_and_right_axes()
```
![image](https://user-images.githubusercontent.com/22741246/169341818-71db56b9-39c6-4867-b64b-471cd7c3f0bb.png)

***
[Previous](https://github.com/michaelhall28/darwinian_shift/wiki/Mutation-data) | [Next](https://github.com/michaelhall28/darwinian_shift/wiki/Plotting-two-scores)