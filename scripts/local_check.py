from pathlib import Path
import hashlib
import Levenshtein

AA = set("ACDEFGHIKLMNPQRSTVWY")
MIN_LEN, MAX_LEN = 8, 50

def read_fasta(path):
    seqs, parts = [], []
    for raw in Path(path).read_text().splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if parts:
                seqs.append("".join(parts).upper())
                parts = []
        else:
            parts.append(line)
    if parts:
        seqs.append("".join(parts).upper())
    return seqs

def main():
    lib = read_fasta("generate/library.fasta")
    top = read_fasta("generate/top.fasta")
    refs = set(read_fasta("data/antibacterial.fasta"))
    assert len(lib) == 50000, len(lib)
    assert len(set(lib)) == 50000
    assert len(top) == 100
    assert len(set(top)) == 100
    assert set(top) <= set(lib)
    assert all(MIN_LEN <= len(s) <= MAX_LEN and not (set(s)-AA) for s in lib)
    assert not (set(lib) & refs)
    for i, seq in enumerate(top, 1):
        for ref in refs:
            if Levenshtein.ratio(seq, ref) > 0.8:
                raise AssertionError("top sequence %d exceeds reference threshold" % i)
    for p in ["generate/library.fasta", "generate/top.fasta"]:
        print(p, hashlib.sha256(Path(p).read_bytes()).hexdigest())
    print("PASS: structural + reference checks")

if __name__ == "__main__":
    main()
