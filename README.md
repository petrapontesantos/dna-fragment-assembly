# DNA fragment assembly

Python program that rebuilds a DNA sequence from overlapping fragments.

Group project for Computation and Programming, BSc in Biomedical Engineering, Instituto Superior Técnico (2023).

## How it works

1. Read the fragments and remove any that are repeated or contained in another one (`fraglist_module.py`)
2. Build a graph where each fragment is a node and each edge is the length of the overlap between two fragments (`dna_module1.py`, `graph_module.py`)
3. Find the path through all the fragments with the largest total overlap, using dynamic programming over subsets (`main.py`, `subset_index.py`)
4. Join the fragments along that path

The four bases are written as 0, 1, 2 and 3.

```
python main.py example_fragments.txt
```

No extra packages are needed.

## Limitations

The dynamic programming table grows exponentially with the number of fragments, so this works for small examples and not for real sequencing data. It also assumes that the fragments have no reading errors.
