# Kaggle submission text / checklist

## Abstract

Use the text in `ABSTRACT.md`.

## Training data / external resources

- Public HydrAMP training-data release; direct Markov training uses `data/training/unlabelled_positive.csv`.
- Published HydrAMP pretrained weights and PCA decomposer.
- Challenge `data/antibacterial.fasta` used only for overlap/novelty compliance.
- No proprietary or non-public data.
- No manual peptide curation.

## Ranking procedure

All 50,000 candidates receive HydrAMP AMP and MIC-head scores. Ranking starts from
`0.40 * AMP + 0.60 * MIC`, then applies published HydrAMP deterministic sequence filters,
a `<=0.78` challenge-reference similarity margin, and greedy pairwise diversity selection.

## Before clicking Submit

- [ ] Public GitHub repository
- [ ] `uv.lock` committed
- [ ] `.python-version` committed
- [ ] model weights / decomposer present
- [ ] training-data disclosure present
- [ ] permissive license present
- [ ] `uv run generate` produces exactly 50,000 + 100
- [ ] official organizer validator prints `All checks passed. Submission is valid!`
- [ ] GitHub URL and repository access are correct
