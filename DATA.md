# Data disclosure

No proprietary or non-public data is used.

## Training source used directly by this submission

`data/training/unlabelled_positive.csv`

This is the public AMP-positive sequence collection distributed with the HydrAMP release and with the official HydrAMP challenge starter. The upstream starter documents its sources as dbAMP, DRAMP, and AMP Scanner.

The Markov component is fitted to this file at generation time. Exact training sequences are excluded from generated output.

## Pretrained model

HydrAMP model weights and PCA decomposer are the public weights distributed with the official HydrAMP starter kit. HydrAMP's full original training-data disclosure is retained in `data/README.md` and `data/training/`.

## Challenge reference

`data/antibacterial.fasta` is **not training data**. It is used only for compliance filtering:
- zero exact overlap in the full library;
- stricter-than-required similarity guard for the top 100.

Upstream database terms should be checked before final public submission; the official starter itself notes this requirement.
