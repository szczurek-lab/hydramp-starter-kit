# Method

## Summary

HydrAMP-Hybrid combines a published neural peptide generator with a lightweight probabilistic sequence model so that the challenge library is not simply a copy of the organizer's HydrAMP baseline.

### Component A — conditional VAE

70% of the library is sampled from the published HydrAMP conditional variational autoencoder in AMP mode with deterministic softmax decoding and a fixed seed.

### Component B — order-2 Markov model

30% is sampled from an order-2 categorical Markov model trained at runtime on `data/training/unlabelled_positive.csv`, the public AMP-positive dataset distributed with the HydrAMP release. The model estimates amino-acid transition probabilities from the preceding two residues, with smoothed unigram backoff. Lengths are sampled from the empirical 8–25-residue training distribution.

Exact training examples, exact challenge-reference sequences, invalid sequences, and duplicates are rejected.

## Ranking

Every member of the merged library is scored by HydrAMP's published AMP-classification and MIC heads.

`score = 0.40 * AMP_probability + 0.60 * MIC_probability`

Candidates are considered in descending score order.

The top-100 procedure additionally applies the published HydrAMP computational sequence filters, enforces a `0.78` maximum Levenshtein ratio against the challenge antibacterial reference, and performs greedy pairwise diversity selection. Pairwise diversity starts strictly and is relaxed only when necessary to fill the 100-candidate list.

## Manual intervention

None. The default run is deterministic and all selection is programmatic.

## Reproducibility

Default seed: `42`.

The challenge entry point is:

```bash
uv run generate
```

The organizer's validator reruns this command and compares output bytes.
