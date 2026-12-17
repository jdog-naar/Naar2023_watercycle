# Naar2023_watercycle

Data and scripts used to produce the figures of Naar et al., "Global climate modeling of the Martian water cycle. I) Improved parameterizations of physical processes".

These are the analyses I carried out for this paper. Claude (Anthropic) helped me gather and organize the figures and the data in this repository.

## Contents

- `data/`: reduced model outputs and observations used by the figures
- `scripts/`: one Python script per figure (`figNN_name.py` writes `figures/figNN_name.pdf`); `scripts/extraction/` holds the scripts that built `data/` from the full model outputs
- `figures/`: the figures of the paper
- `farm_1d_slopes_final/`: outputs of the 1D experiments (Figure 7)

## Usage

```
cd scripts
for f in fig*.py; do python $f; done
```
