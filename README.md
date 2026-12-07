# BFWalk-reporting

Generate an interactive HTML report from a network (SIF) and node scores: each page shows a node of interest and its direct neighbours, coloured by score.

![example_report.png](example_report.png)
*Figure 1: Example report from a protein-protein interaction network and protein scores from [BFWalk](https://github.com/jedrzejkubica/BFWalk).*

## Usage

`generate_report.py` takes a network (`--sif`) and node scores (`--scores`) and writes a self-contained HTML report. Choose what to show: the top-N scored nodes (default), a single node (`--node`), or one page per node in a ranks file (`--ranks`). If used for a protein-protein interaction network, label nodes (proteins) with gene names using a file (`--uniprot`) with four columns (PrimaryAC<tab>SecondaryACs<tab>TaxID<tab>GeneNames), it can be produced with code available [here](https://github.com/jedrzejkubica/BFWalk/tree/main/Interactome).

Requires Python 3 (standard library only).

Run `python generate_report.py -h` for all options.

```bash
# top-N scored nodes (default N=20)
python generate_report.py --sif test-data/interactome_human.sif --scores test-data/scores.tsv

# single node
python generate_report.py --sif test-data/interactome_human.sif --scores test-data/scores.tsv --node P45985

# one page per ranked node, with protein-gene mapping
python generate_report.py --sif test-data/interactome_human.sif --scores test-data/scores.tsv \
    --ranks test-data/ranks_LOO.tsv --uniprot test-data/uniprot_parsed.tsv --output report.html
```

## Input formats

| File | Columns |
|------|---------|
| `--sif` | `node1<tab>interaction<tab>node2` |
| `--scores` | `node<tab>score` (with header) |
| `--ranks` | `node<tab>rank` (with header) |
| `--uniprot` | UniProt TSV: primary AC, secondary ACs, TaxID, gene names |
