"""AMP Challenge 2027 submission generator: HydrAMP-Hybrid.

Deterministic hybrid method:
1) HydrAMP conditional VAE supplies 70% of the 50k library.
2) A second-order Markov model trained at runtime on the disclosed public AMP-positive
   training set supplies 30%, increasing method/library diversity.
3) Every candidate is rescored by HydrAMP's AMP and MIC prediction heads.
4) Top-100 selection applies the published HydrAMP computational filters, a stricter
   challenge-reference novelty margin, and greedy sequence-diversity selection.

No manual peptide curation is used.
"""

from __future__ import print_function

import argparse
import csv
import math
import os

os.environ.setdefault("MPLBACKEND", "Agg")
os.environ.setdefault("TF_CPP_MIN_LOG_LEVEL", "3")
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import Levenshtein

CATEGORY = "generate"
MODEL_PATH = "checkpoint/model"
DECOMPOSER_PATH = "checkpoint/pca_decomposer.joblib"
ANTIBACTERIAL_FASTA = "data/antibacterial.fasta"
TRAINING_CSV = "data/training/unlabelled_positive.csv"

ALPHABET = "ACDEFGHIKLMNPQRSTVWY"
AA_SET = set(ALPHABET)
MIN_LENGTH = 8
MAX_LENGTH = 25  # HydrAMP scoring model was trained on peptides <=25 aa.
REFERENCE_MARGIN = 0.78  # Challenge invalidates only >0.80; keep a margin.
HYDRAMP_FRACTION = 0.70


def read_fasta(path):
    sequences, parts = [], []
    with open(str(path), "r") as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if parts:
                    sequences.append("".join(parts).upper())
                    parts = []
            else:
                parts.append(line)
    if parts:
        sequences.append("".join(parts).upper())
    return sequences


def write_fasta(sequences, path):
    with open(str(path), "w") as handle:
        for i, seq in enumerate(sequences, 1):
            handle.write(">seq%d\n%s\n" % (i, seq))


def valid(seq):
    return MIN_LENGTH <= len(seq) <= MAX_LENGTH and not (set(seq) - AA_SET)


def load_public_training(path):
    seqs = []
    with open(str(path), newline="") as handle:
        reader = csv.DictReader(handle)
        if "Sequence" not in (reader.fieldnames or []):
            raise RuntimeError("Training CSV must contain a Sequence column.")
        for row in reader:
            seq = (row.get("Sequence") or "").strip().upper()
            if valid(seq):
                seqs.append(seq)
    if not seqs:
        raise RuntimeError("No valid public AMP training sequences found.")
    return seqs


class MarkovAMP(object):
    """Order-2 categorical sequence model with unigram backoff."""

    def __init__(self, sequences, alpha=0.20):
        self.alpha = float(alpha)
        self.aa_index = {aa: i for i, aa in enumerate(ALPHABET)}
        self.counts = defaultdict(lambda: np.zeros(len(ALPHABET), dtype=np.float64))
        self.unigram = np.ones(len(ALPHABET), dtype=np.float64) * self.alpha
        self.length_counts = Counter()

        for seq in sequences:
            self.length_counts[len(seq)] += 1
            ctx = "^^"
            for aa in seq:
                idx = self.aa_index[aa]
                self.counts[ctx][idx] += 1.0
                self.unigram[idx] += 1.0
                ctx = ctx[-1] + aa

        self.unigram /= self.unigram.sum()
        self.lengths = np.array(sorted(self.length_counts), dtype=np.int64)
        length_weights = np.array([self.length_counts[int(x)] for x in self.lengths], dtype=np.float64)
        self.length_probs = length_weights / length_weights.sum()

    def _probabilities(self, ctx):
        observed = self.counts.get(ctx)
        if observed is None or observed.sum() == 0:
            return self.unigram
        local = (observed + self.alpha) / (observed.sum() + self.alpha * len(ALPHABET))
        # Mostly local sequence statistics, with a small stable backoff component.
        p = 0.92 * local + 0.08 * self.unigram
        return p / p.sum()

    def sample(self, rng):
        length = int(rng.choice(self.lengths, p=self.length_probs))
        ctx = "^^"
        chars = []
        for _ in range(length):
            aa = str(rng.choice(list(ALPHABET), p=self._probabilities(ctx)))
            chars.append(aa)
            ctx = ctx[-1] + aa
        return "".join(chars)


def hydram_generation(generator, target, seed, references, forbidden):
    collected = {}
    round_seed = int(seed)
    while len(collected) < target:
        need = target - len(collected)
        # Ask for a modest surplus because duplicates/reference matches are removed.
        request = max(need, min(2000, need + max(100, need // 10)))
        batch = generator.unconstrained_generation(
            mode="amp",
            n_target=request,
            seed=round_seed,
            filter_out=True,
            properties=True,
            n_attempts=1,
        )
        for item in batch:
            seq = str(item["sequence"]).strip().upper()
            if (not valid(seq) or seq in references or seq in forbidden or seq in collected):
                continue
            collected[seq] = True
            if len(collected) == target:
                break
        print("HydrAMP seed %d: %d/%d" % (round_seed, len(collected), target))
        round_seed += 1
    return list(collected.keys())


def ngram_generation(model, target, seed, references, forbidden):
    rng = np.random.default_rng(int(seed))
    result = []
    seen = set()
    attempts = 0
    max_attempts = max(500000, target * 200)
    while len(result) < target and attempts < max_attempts:
        attempts += 1
        seq = model.sample(rng)
        if (not valid(seq) or seq in seen or seq in references or seq in forbidden):
            continue
        seen.add(seq)
        result.append(seq)
    if len(result) < target:
        raise RuntimeError("Markov generator produced only %d/%d unique candidates." % (len(result), target))
    print("Markov model: %d/%d collected" % (len(result), target))
    return result


def score_with_hydramp(generator, sequences, batch_size=4096):
    """Return AMP and MIC-head scores for arbitrary <=25-aa sequences."""
    from amp.data_utils import sequence as du_sequence

    all_amp, all_mic = [], []
    for start in range(0, len(sequences), batch_size):
        batch = sequences[start:start + batch_size]
        encoded = du_sequence.pad(du_sequence.to_one_hot(batch))
        amp = generator._amp_classifier.predict(encoded, verbose=0, batch_size=batch_size).reshape(-1)
        mic = generator._mic_classifier.predict(encoded, verbose=0, batch_size=batch_size).reshape(-1)
        all_amp.extend(float(x) for x in amp)
        all_mic.extend(float(x) for x in mic)
        print("Scored %d/%d" % (min(start + len(batch), len(sequences)), len(sequences)))
    return np.asarray(all_amp, dtype=np.float64), np.asarray(all_mic, dtype=np.float64)


def published_filter(seq):
    # These are the same deterministic sequence filters exposed by the published HydrAMP code.
    from amp.inference.filtering import (
        check_for_cysteins,
        check_sequence_for_hydrophobic_clusters,
        check_sequence_for_positive_clusters,
        check_sequence_for_repetitive_clusters,
    )
    return (
        check_for_cysteins(seq)
        and check_sequence_for_positive_clusters(seq)
        and check_sequence_for_repetitive_clusters(seq)
        and check_sequence_for_hydrophobic_clusters(seq)
    )


def build_reference_index(references):
    by_len = defaultdict(list)
    for ref in references:
        by_len[len(ref)].append(ref)
    return by_len


def max_possible_ratio(n, m):
    # Safe upper bound for Levenshtein.ratio based only on sequence lengths.
    return 2.0 * min(n, m) / float(n + m)


def reference_ok(seq, refs_by_len, threshold=REFERENCE_MARGIN):
    n = len(seq)
    for m, refs in refs_by_len.items():
        if max_possible_ratio(n, m) <= threshold:
            continue
        for ref in refs:
            if Levenshtein.ratio(seq, ref) > threshold:
                return False
    return True


def select_top(sequences, amp_scores, mic_scores, references, top_k):
    # Both heads are probabilities where higher is better. MIC is weighted slightly more
    # because the official HydrAMP baseline ranks by its MIC head.
    composite = 0.40 * amp_scores + 0.60 * mic_scores
    order = np.argsort(-composite, kind="mergesort")
    refs_by_len = build_reference_index(references)
    ref_cache = {}

    selected = []
    selected_set = set()

    # Start with aggressive diversity and relax only if needed. Challenge reference
    # similarity always stays below our fixed 0.78 margin.
    diversity_schedule = [0.60, 0.65, 0.70, 0.75, 0.80, 0.90, 1.00]

    for diversity_limit in diversity_schedule:
        for idx in order:
            seq = sequences[int(idx)]
            if seq in selected_set:
                continue
            if not published_filter(seq):
                continue
            if seq not in ref_cache:
                ref_cache[seq] = reference_ok(seq, refs_by_len, REFERENCE_MARGIN)
            if not ref_cache[seq]:
                continue
            if selected and any(Levenshtein.ratio(seq, prev) > diversity_limit for prev in selected):
                continue
            selected.append(seq)
            selected_set.add(seq)
            if len(selected) == top_k:
                metadata = {}
                for s in selected:
                    j = sequences.index(s)
                    metadata[s] = (float(amp_scores[j]), float(mic_scores[j]), float(composite[j]))
                return selected, metadata
        print("Diversity threshold %.2f -> %d/%d selected" % (
            diversity_limit, len(selected), top_k
        ))

    raise RuntimeError("Could select only %d/%d top candidates." % (len(selected), top_k))


def write_score_table(top, metadata, path):
    with open(str(path), "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["rank", "sequence", "hydramp_amp_score", "hydramp_mic_score", "composite_score"])
        for rank, seq in enumerate(top, 1):
            amp, mic, score = metadata[seq]
            writer.writerow([rank, seq, "%.8f" % amp, "%.8f" % mic, "%.8f" % score])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n-sequences", type=int, default=50000)
    parser.add_argument("--top-k", type=int, default=100)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--hydramp-fraction", type=float, default=HYDRAMP_FRACTION)
    parser.add_argument("--model-path", default=MODEL_PATH)
    parser.add_argument("--decomposer-path", default=DECOMPOSER_PATH)
    parser.add_argument("--antibacterial-fasta", default=ANTIBACTERIAL_FASTA)
    parser.add_argument("--training-csv", default=TRAINING_CSV)
    args = parser.parse_args()

    if not (0.0 <= args.hydramp_fraction <= 1.0):
        sys.exit("ERROR: --hydramp-fraction must be between 0 and 1.")

    required = [
        args.model_path,
        args.decomposer_path,
        args.antibacterial_fasta,
        args.training_csv,
    ]
    for path in required:
        if not Path(path).exists():
            sys.exit("ERROR: required path missing (cwd=%s): %s" % (os.getcwd(), path))

    references = set(read_fasta(Path(args.antibacterial_fasta)))
    training = load_public_training(Path(args.training_csv))
    forbidden = set(training)

    from amp.inference.inference import HydrAMPGenerator

    generator = HydrAMPGenerator(
        model_path=args.model_path,
        decomposer_path=args.decomposer_path,
        softmax=True,
    )

    hydra_target = int(round(args.n_sequences * args.hydramp_fraction))
    markov_target = args.n_sequences - hydra_target

    print("Building hybrid library: %d HydrAMP + %d Markov" % (hydra_target, markov_target))
    hydra = hydram_generation(generator, hydra_target, args.seed, references, forbidden)

    model = MarkovAMP(training)
    # Different deterministic stream from the VAE seed sequence.
    markov = ngram_generation(
        model,
        markov_target,
        args.seed + 1000003,
        references,
        forbidden.union(hydra),
    )

    sequences = hydra + markov
    if len(sequences) != args.n_sequences or len(set(sequences)) != args.n_sequences:
        raise RuntimeError("Internal error: final library does not contain exactly %d unique sequences." %
                           args.n_sequences)

    out_dir = Path(CATEGORY)
    out_dir.mkdir(parents=True, exist_ok=True)
    write_fasta(sequences, out_dir / "library.fasta")
    print("Wrote %d sequences -> %s" % (len(sequences), out_dir / "library.fasta"))

    amp_scores, mic_scores = score_with_hydramp(generator, sequences)
    top, metadata = select_top(sequences, amp_scores, mic_scores, references, args.top_k)
    write_fasta(top, out_dir / "top.fasta")
    write_score_table(top, metadata, out_dir / "top_scores.csv")
    print("Wrote top %d -> %s" % (len(top), out_dir / "top.fasta"))


if __name__ == "__main__":
    main()
