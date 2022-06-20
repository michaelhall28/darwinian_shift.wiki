The residue numbers in PDB files may not match up with the residue numbers in the protein sequence.  
The functions and classes that use PDB files use [SIFTS](https://www.ebi.ac.uk/pdbe/docs/sifts/) to ensure that mutations are matched to the correct residue in the structure.  

For many of these classes and functions there are options to control the use of SIFTS - the directory to store any SIFTS files downloaded, and whether to download new files or only use files already downloaded.  

The SIFTS functions can also be called directly if you want to see the alignment of a PDB file to the UniProt protein sequence.  

An xml file is downloaded from SIFTS, which is parsed to create a more human-readable tab-separated file.


```python
from darwinian_shift import get_sifts_alignment, get_sifts_alignment_for_chain

# Look at the alignment for the structure 3CU1. Download the files into the current directory ('.')
get_sifts_alignment('3cu1', '.')
```
```Downloading SIFTS xml for 3cu1```

> | pdb id   | pdb chain   | pdb residue   |   pdb position | uniprot id   | uniprot residue   |   uniprot position |
> |:---------|:------------|:--------------|---------------:|:-------------|:------------------|-------------------:|
> | 3cu1     | A           | N             |            150 | P21802       | N                 |                150 |
> | 3cu1     | A           | K             |            151 | P21802       | K                 |                151 |
> | 3cu1     | A           | R             |            152 | P21802       | R                 |                152 |
> | 3cu1     | A           | A             |            153 | P21802       | A                 |                153 |
> | 3cu1     | A           | P             |            154 | P21802       | P                 |                154 |
> | ...      | ...         | ...           |            ... | ...          | ...               |                ... |
> | 3cu1     | A           | W             |            156 | P21802       | W                 |                156 |
> | 3cu1     | D           | L             |            133 | P05230       | L                 |                148 |
> | 3cu1     | D           | P             |            134 | P05230       | P                 |                149 |
> | 3cu1     | D           | L             |            135 | P05230       | L                 |                150 |
> | 3cu1     | D           | P             |            136 | P05230       | P                 |                151 |
> | 3cu1     | D           | V             |            137 | P05230       | V                 |                152 |

The `get_sifts_alignment` function returns the alignment for all chains in the PDB file. In many cases, you just want the alignment for a single chain - you can use `get_sifts_alignment_for_chain` instead. 

```python
# Get the alignment for chain B of 3CU1. Again use the current directory for the SIFTS files. 
get_sifts_alignment_for_chain('3cu1', 'B', '.')
```
| pdb id   | pdb chain   | pdb residue   |   pdb position | uniprot id   | uniprot residue   |   uniprot position |
|:---------|:------------|:--------------|---------------:|:-------------|:------------------|-------------------:|
| 3cu1     | B           | N             |            nan | P05230       | N                 |                 22 |
| 3cu1     | B           | Y             |            nan | P05230       | Y                 |                 23 |
| 3cu1     | B           | K             |            nan | P05230       | K                 |                 24 |
| 3cu1     | B           | K             |             10 | P05230       | K                 |                 25 |
| 3cu1     | B           | P             |             11 | P05230       | P                 |                 26 |
| ...      | ...         | ...           |            ... | ...          | ...               |                ... |
| 3cu1     | B           | L             |            133 | P05230       | L                 |                148 |
| 3cu1     | B           | P             |            134 | P05230       | P                 |                149 |
| 3cu1     | B           | L             |            135 | P05230       | L                 |                150 |
| 3cu1     | B           | P             |            136 | P05230       | P                 |                151 |
| 3cu1     | B           | V             |            137 | P05230       | V                 |                152 |

The files did not have to be downloaded again, the alignment was read from the previous downloaded files. 

***
[Previous](https://github.com/michaelhall28/darwinian_shift/wiki/Find-PDB-structures-for-transcript) | [Next](https://github.com/michaelhall28/darwinian_shift/wiki/Annotating-mutations-(UniProt,-PDBeKB,-ClinVar))