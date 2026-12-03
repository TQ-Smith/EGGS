
# EGGS v1.1

## How Do You Like Your Genotypes?

The manual can be found at [https://github.com/TQ-Smith/EGGS/wiki]

## TL;DR

```
conda install bioconda::eggs
eggs -h
```

## Change Log

03DEC2026 - v1.1.0. Added `--seed` to set the seed of the random number generator. Without `--seed`, the seed is drawn from the clock and process ID, so runs started at the same time get different seeds. The seed used is written to the VCF header as `##eggsSeed`. All random draws now come from one mt19937 generator, so a seeded run gives the same output on any platform. Fixed `-u 1`, which sorted the alleles whenever the 0.5 swap was not taken, so only about 27% of heterozygotes were printed as `1/0`. Output from `-u 1` in v1.0 overrepresents `0/1`. Fixed `--deamin`, which ran beta missingness (`-b`) instead of deamination. Fixed `--unphase`, which crashed when given a value. Corrected the flags named in the `-p` and `-b` error messages.

## License 

This project is licensed under the [MIT License](./LICENSE).

## Please Cite

```
@article{10.1093/bioadv/vbag125,
    author = {Smith, T Quinn and Rahman, Amatur and Szpiech, Zachary A},
    title = {EGGS: Empirical Genotype Generalizer for Samples},
    journal = {Bioinformatics Advances},
    pages = {vbag125},
    year = {2026},
    month = {05},
    issn = {2635-0041},
    doi = {10.1093/bioadv/vbag125},
    url = {https://doi.org/10.1093/bioadv/vbag125},
}
```