The function `get_pdb_details` lists the available PDB structures associated with an Ensembl transcript id.   

```python
from darwinian_shift import get_pdb_details

pdbs = get_pdb_details('ENST00000263388')
pdbs
```
| pdb_chain   | mutation_flag   | title                                                                | pdb_id   | method   |   resolution | chains   | transcript_id   |
|:------------|:----------------|:---------------------------------------------------------------------|:---------|:---------|-------------:|:---------|:----------------|
| A           |                 | Crystal Structure of Notch3 Negative Regulatory Region               | 4ZLP     | X-ray    |         2.48 | A/B      | ENST00000263388 |
| B           |                 | Crystal Structure of Notch3 Negative Regulatory Region               | 4ZLP     | X-ray    |         2.48 | A/B      | ENST00000263388 |
| A           |                 | Crystal structure of Notch3 NRR in complex with 20350 Fab            | 5CZV     | X-ray    |         3.19 | A        | ENST00000263388 |
| A           |                 | Crystal structure of Notch3 NRR in complex with 20358 Fab            | 5CZX     | X-ray    |         2.1  | A/B      | ENST00000263388 |
| B           |                 | Crystal structure of Notch3 NRR in complex with 20358 Fab            | 5CZX     | X-ray    |         2.1  | A/B      | ENST00000263388 |
| D           |                 | CSL (RBPJ) bound to Notch3 RAM and DNA                               | 6WQU     | X-ray    |         2.41 | D        | ENST00000263388 |
| C           |                 | Structure of the Notch3 NRR in complex with an antibody Fab Fragment | 6XSW     | X-ray    |         2.98 | C/F/J/X  | ENST00000263388 |
| F           |                 | Structure of the Notch3 NRR in complex with an antibody Fab Fragment | 6XSW     | X-ray    |         2.98 | C/F/J/X  | ENST00000263388 |
| J           |                 | Structure of the Notch3 NRR in complex with an antibody Fab Fragment | 6XSW     | X-ray    |         2.98 | C/F/J/X  | ENST00000263388 |
| X           |                 | Structure of the Notch3 NRR in complex with an antibody Fab Fragment | 6XSW     | X-ray    |         2.98 | C/F/J/X  | ENST00000263388 |

Where there are multiple chains of the same protein in the same structure, they are split onto separate lines. This is for ease of use with FoldX and other tools where you might want to specify the PDB structure and the chain to analyse. 

There are options to specify the method (e.g. X-ray), the minimum resolution, and to filter out structures with a mutation flag.  

An alternative method would be to map the transcript id to the UniProt accession (which can be done on the UniProt website or using the `get_uniprot_acc_from_transcript_id` function) and then use the PDBe API (https://www.ebi.ac.uk/pdbe/graph-api/pdbe_doc/#api-UniProt-GetUNPUniPDB). 


***
[Previous](https://github.com/michaelhall28/darwinian_shift/wiki/Plotting-UniProt-domains) | [Next](https://github.com/michaelhall28/darwinian_shift/wiki/Aligning-PDB-structures-to-protein-sequence-(with-SIFTS))