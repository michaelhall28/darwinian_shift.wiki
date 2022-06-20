# Plotting domain locations

This is a short guide to showing the locations of protein domains under plots showing mutation locations (e.g. lollipop plots, sliding window plots, or bar plots of mutation density).   

This uses UniProt data to define the domain boundaries, but the plot can be made with any set of boundaries.  

We will use _NOTCH3_ as an example.  

```python
# Load the mutation data into a DarwinianShift object
d = DarwinianShift(
    data="tests/test_data/test_mutation_data.tsv",  
    source_genome='GRCh37',
)

# Make a Section object for NOTCH3 (this could be from d.run_gene if there was a lookup defined)
notch3_section = d.make_section(gene='NOTCH3')

# Get the last residue in the protein. We will use this later. 
max_residue = notch3_section.null_mutations['residue'].max()

# Now we use the UniProt data to find the start and end positions of the NOTCH3 domains
from darwinian_shift import get_bins_for_uniprot_features, UniprotLookup, plot_domain_structure

# Create a UniProtLookup object
u = UniprotLookup()

# Use it to get a dataframe of UniProt data for NOTCH3
notch3_uniprot_data = u.get_uniprot_data(d.get_transcript_id('NOTCH3'))
notch3_uniprot_data.head()
```
> | type               | evidence   |   begin_position | begin_status   |   end_position | end_status   | id             | description                              |   position |   position_status |   original |   variation |
> |:-------------------|:-----------|-----------------:|:---------------|---------------:|:-------------|:---------------|:-----------------------------------------|-----------:|------------------:|-----------:|------------:|
> | signal peptide     | [3]        |                1 | certain        |             39 | certain      | nan            | nan                                      |        nan |               nan |        nan |         nan |
> | chain              | nan        |               40 | certain        |           2321 | certain      | PRO_0000007692 | Neurogenic locus notch homolog protein 3 |        nan |               nan |        nan |         nan |
> | chain              | [1]        |             1629 | certain        |           2321 | certain      | PRO_0000007693 | Notch 3 extracellular truncation         |        nan |               nan |        nan |         nan |
> | chain              | [1]        |             1662 | certain        |           2321 | certain      | PRO_0000007694 | Notch 3 intracellular domain             |        nan |               nan |        nan |         nan |
> | topological domain | [3]        |               40 | certain        |           1643 | certain      | nan            | Extracellular                            |        nan |               nan |        nan |         nan |

```python
# Pass that dataframe to the get_bins_for_uniprot_features to convert to a set of bins for plotting
# *This will only work if the features do not overlap* 
# So we select only the type of features we want to show
bins, types, descriptions = get_bins_for_uniprot_features(
    notch3_uniprot_data,   # The dataframe we just made
    feature_types=('transmembrane region', 'domain', 'repeat'),   # Only use these types of features. 
    last_residue=max_residue  # And make sure the last bin ends at the end of the protein. 
)
# This function returns lists of 
#    the bin boundaries (the starts and ends of the domains)
#    each feature type (this will be blank for regions between domains)
#    a description of each feature type (this may be blank even for a domain) 
bins[:4], types[:4], descriptions[:4]
```
> ```
> ([0, 39.0, 77.0, 118.0],
>  [None, 'domain', 'domain', 'domain'],
>  [None, 'EGF-like 1', 'EGF-like 2', 'EGF-like 3'])
> ```


```python
# We now define the colours to use for each domain
# We will also record a height for each domain box. 
colours = []
heights = []
for type_, description in zip(types, descriptions):
    if description is not None and description.startswith('EGF-like'):
        colours.append('C0')
        heights.append(1)
    elif type_ == 'transmembrane region':
        colours.append('C1')
        heights.append(1)
    elif description is not None and description.startswith('LNR'):
        colours.append('C2')
        heights.append(1)
    elif description is not None and description.startswith('ANK'):
        colours.append('C3')
        heights.append(1)
    else:
        colours.append('#bbbbbb')
        heights.append(0)
```

Finally we have everything we need to plot the domains.  
First we will plot everything as height 1.

```python
plot_domain_structure(bins, colours=colours, height=1)
```
![image](https://user-images.githubusercontent.com/22741246/171206677-c228d47c-93c3-46b1-87a0-309bd32b1979.png)


It can be clearer to only show the domains as boxes, and not show the regions in between. We can use the `heights` list we made earlier, which had a height of 1 for each domain and a height of 0 for each region in between. 

```python
plot_domain_structure(bins, colours=colours, height=heights)
```
![image](https://user-images.githubusercontent.com/22741246/171207086-dd81caa2-63c0-4e27-86f5-3b6a7354adc9.png)

This can also be done by setting the colour to `None`. This looks marginally better because the outline of boxes is still left if the height is set to 0. 

```python
colours_none = [c if c !='#bbbbbb' else None for c in colours]
plot_domain_structure(bins, colours= colours_none, height=1)
```
![image](https://user-images.githubusercontent.com/22741246/171207248-11a8c960-ca10-42a8-8c2f-23d86ec08cf9.png)

However, it can be useful to define a colour for every region, including regions between domains, if combining with other plots. For example, here we will show the domains under a bar plot of mutation density per domain.  
```python
# Create two subplots that share the same x-axis. 
fig, axes = plt.subplots(2, 1, sharex=True, gridspec_kw={'height_ratios': [5, 1]}, figsize=(12, 5))
notch3_section.plot_bar_observations(binning_regions=bins,   # Use the same bins as for the domain plot
                                     facecolour=colours,  # Use the colour list including the grey in between
                                     edgecolour='k', linewidth=1, 
                                    ax=axes[0])
plot_domain_structure(bins, colours=colours_none, height=1, ax=axes[1])  # Use the colour list with None for a slightly nicer domain plot
hide_top_and_right_axes(axes[0])
hide_top_and_right_axes(axes[1])
```
![image](https://user-images.githubusercontent.com/22741246/171212522-2437faa0-993f-49b7-b89d-ed8fc39efb8c.png)

Note the very high mutation density in the short gap between domains around residue 300. This is just caused by a single mutation in a single residue gap, and is not very helpful for representing the overall distribution of mutation density. There is a similar, but smaller, peak around residue 2000.  
We can close gaps between domains (absorb those gaps into the subsequent domain) by using the `min_gap` argument when defining the bins. If doing this, remember to mention it in your figure legend!

```python
bins, types, descriptions = get_bins_for_uniprot_features(
    notch3_uniprot_data,  
    feature_types=('transmembrane region', 'domain', 'repeat'),   
    last_residue=max_residue,  
    min_gap=3   # Now we have a minimum gap of 3. 
) 

# Define the colours and heights again for the new bins. 
colours = []  # The colour list including grey for the bar plot
heights = []
for type_, description in zip(types, descriptions):
    if description is not None and description.startswith('EGF-like'):
        colours.append('C0')
        heights.append(1)
    elif type_ == 'transmembrane region':
        colours.append('C1')
        heights.append(1)
    elif description is not None and description.startswith('LNR'):
        colours.append('C2')
        heights.append(1)
    elif description is not None and description.startswith('ANK'):
        colours.append('C3')
        heights.append(1)
    else:
        colours.append('#bbbbbb')
        heights.append(0)

# Make the colour list with None for the regions we don't want to show
colours_none = [c if c !='#bbbbbb' else None for c in colours]

# And now we can plot again
fig, axes = plt.subplots(2, 1, sharex=True, gridspec_kw={'height_ratios': [5, 1]}, figsize=(12, 5))
notch3_section.plot_bar_observations(binning_regions=bins, 
                                     facecolour=colours, edgecolour='k', linewidth=1, 
                                    ax=axes[0])
plot_domain_structure(bins, colours=colours_none, height=1, ax=axes[1])
hide_top_and_right_axes(axes[0])
hide_top_and_right_axes(axes[1])
```
![image](https://user-images.githubusercontent.com/22741246/171212621-3661d27a-ae55-4ecf-892b-0808f583aa13.png)


The domains can also be used under sliding window plots and lollipop plots. Use subplots that share the x-axis to ensure that the domains are correctly aligned. 

```python
fig, axes = plt.subplots(2, 1, sharex=True, gridspec_kw={'height_ratios': [5, 1]}, figsize=(12, 5))
notch3_section.plot_sliding_window(ax=axes[0])
plot_domain_structure(bins, colours=colours_none, height=1, ax=axes[1])
hide_top_and_right_axes(axes[0])
hide_top_and_right_axes(axes[1])
```
![image](https://user-images.githubusercontent.com/22741246/171212956-2d932425-f9c1-4453-96f7-97bfb5d77ad6.png)


```python
fig, axes = plt.subplots(2, 1, sharex=True, gridspec_kw={'height_ratios': [5, 1]}, figsize=(12, 5))
notch3_section.plot_lollipop(ax=axes[0])
plot_domain_structure(bins, colours=colours_none, height=1, ax=axes[1])
hide_top_and_right_axes(axes[0])
hide_top_and_right_axes(axes[1])
```
![image](https://user-images.githubusercontent.com/22741246/171213005-63bbef85-6426-49c2-908b-5beb43ad6c97.png)

# Plotting mutation density per domain

Instead of showing the domains under the bar plots, you can label the bars instead. There is a function to make this slightly quicker than doing it all manually. 

```python
from darwinian_shift import plot_mutation_counts_in_uniprot_features
bins, types, descriptions = plot_mutation_counts_in_uniprot_features(notch3_section, notch3_uniprot_data, 
                                         feature_types=('transmembrane region', 'domain', 'repeat'), min_gap=1,
                                         return_bins=True)
```
![image](https://user-images.githubusercontent.com/22741246/171215369-5242e783-100a-49b1-a116-03ffca15bdfb.png)

The colours just rotate round the default Matplotlib colours. You can run once to get the bins, domain types and descriptions (or run `get_bins_for_uniprot_features`), and then run again with your colours defined. 


```python
colours = []
heights = []
for type_, description in zip(types, descriptions):
    if description is not None and description.startswith('EGF-like'):
        colours.append('C0')
        heights.append(1)
    elif type_ == 'transmembrane region':
        colours.append('C1')
        heights.append(1)
    elif description is not None and description.startswith('LNR'):
        colours.append('C2')
        heights.append(1)
    elif description is not None and description.startswith('ANK'):
        colours.append('C3')
        heights.append(1)
    else:
        colours.append('#bbbbbb')
        heights.append(0)


plot_mutation_counts_in_uniprot_features(notch3_section, notch3_uniprot_data, 
                                         feature_types=('transmembrane region', 'domain', 'repeat'), min_gap=1,
                                         return_bins=False, colours=colours)
```
![image](https://user-images.githubusercontent.com/22741246/171215912-bc8aa8d0-e674-4e3e-a9d1-017b7cf9a74d.png)


You can also set the labels, minimum gap between domains and other options. See the function docstring.  


***
[Previous](https://github.com/michaelhall28/darwinian_shift/wiki/Exploring-PDBe-KB-data) | [Next](https://github.com/michaelhall28/darwinian_shift/wiki/Find-PDB-structures-for-transcript)
